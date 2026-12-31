// Author: David Lawrence  Sat Jan 29 09:37:37 EST 2011
//
//
// MyProcessor.cc
//

#include <iostream>
#include <cmath>
#include <vector>
#include <map>
#include <memory>
#include <atomic>
#include <mutex>
#include <JANA/Geometry/JGeometryManager.h>


using namespace std;

#include <strings.h>

#include "MyProcessor.h"
#include "hddm_s_merger.h"
#include "FDCSplitAssign.h"
#include "DANA/DEvent.h"

#include <JANA/JEvent.h>

#include <HDDM/DEventSourceHDDM.h>
#include <JANA/Geometry/JGeometryXML.h>
#include <TRACKING/DMCThrown.h>
#include <DRandom2.h>
#include <FDCSmearer.h>
#include <CDCSmearer.h>

extern char *OUTFILENAME;
extern std::map<hddm_s::istream*,double> files2merge;
extern std::map<hddm_s::istream*,hddm_s::streamposition> start2merge;
extern std::map<hddm_s::istream*,int> skip2merge;
extern std::map<hddm_s::istream*,std::string> names2merge;

static pthread_mutex_t output_file_mutex;
static pthread_t output_file_mutex_last_owner;
static pthread_mutex_t input_file_mutex;
static pthread_t input_file_mutex_last_owner;

// Random-trigger merge: events with fewer tagger hits than this were
// recorded with the beam off and are skipped, never merged (0 = merge all)
static int MERGE_MIN_TAGGER_HITS(5);
static bool MERGE_TAG_KEEP_TRUE(false);
static std::atomic<long> Nmerge_read(0);
static std::atomic<long> Nmerge_skipped(0);

// Split FDC cathode strips (85-108): random-trigger files written before the split-strip numbering carry both halves of a strip
// under one number. With MERGE:FDC_SPLIT_ASSIGN=1 (default) each such hit is put on its half (FDCSplitAssign.h) before the merge.
// The assignment switches itself off for a random-trigger file at the first event of that file that carries a strip number above
// 1000 (file already written with the split numbering); MERGE:FDC_SPLIT_ASSIGN=0 switches it off for all files.
static int MERGE_FDC_SPLIT_ASSIGN(1);
// FDC strips: random-trigger and simulated pulses on one channel merged at the waveform level (measured fADC125 pulse shape:
// time of the earlier pulse, amplitude = peak reported by the firmware peak search on the summed waveform). 1 = with the measured
// probability that noise and pulse-shape fluctuations stop the search at the earlier pulse's peak (default); 2 = first peak of the
// smooth sum; 0 = the earlier one-sample rule
static int MERGE_FDC_STRIP_SHAPE(1);
static std::mutex fdc_split_mutex;
static std::map<hddm_s::istream*, bool> fdc_split_labeled;   // file seen with the split numbering
static fdc_split_assign_counts fdc_split_counts;
static long fdc_split_events(0);

// Run whose start the shared merge input streams were last positioned for.
// BeginRun runs once in every thread (the merger configuration is
// thread_local), but the merge input streams are shared by all threads.
static int merge_positioned_run(-1);

static int CountTaggerHits(hddm_s::HDDM &rec)
{
   int n = 0;
   hddm_s::HodoChannelList hodo = rec.getHodoChannels();
   for (auto it = hodo.begin(); it != hodo.end(); ++it)
      n += it->getTaggerHits().size();
   hddm_s::MicroChannelList micro = rec.getMicroChannels();
   for (auto it = micro.begin(); it != micro.end(); ++it)
      n += it->getTaggerHits().size();
   return n;
}

#include <JANA/Calibrations/JCalibration.h>
//static JCalibration *jcalib=NULL;
static bool locCheckCCDBContext = true;

static thread_local Smear *smearer(0);
static pthread_mutex_t smearer_mutex;
static pthread_t smearer_mutex_last_owner;

//-----------
// PrintCCDBWarning
//-----------
static void PrintCCDBWarning(string context)
{
	jout << endl;
	jout << "===============================================================================" << endl;
	jout << "                            !!!!! WARNING !!!!!" << endl;
	jout << "You have either not specified a CCDB variation, or specified a variation" << endl;
	jout << "that appears inconsistent with processing simulated data." << endl;
	jout << "Be sure that this is what you want to do!" << endl;
	jout << endl;
	jout << "  JANA_CALIB_CONTEXT = " << context << endl;
	jout << endl;
	jout << "For a more detailed list of CCDB variations used for simulations" << endl;
	jout << "see the following wiki page:" << endl;
	jout << endl;
	jout << "   https://halldweb.jlab.org/wiki/index.php/Simulations#Simulation_Conditions" << endl;
	jout << "===============================================================================" << endl;
	jout << endl;
}



void mcsmear_thread_HUP_sighandler(int sig)
{
   jerr<<" Caught HUP signal for thread 0x"<<hex<<pthread_self()<<dec<<" thread exiting..."<<endl;

   // We use output_file_mutex_owner to keep track (sort of)
   // of which thread has the mutex locked. This mutex is only
   // locked at the end of the evnt method. Once the lock is
   // obtained, this value is set to hold the id of the thread
   // that locked it. It may help in debugging to know the last
   // known thread to have locked the mutex when the signal
   // handler was called
   jerr<<endl;
   jerr<<" Last thread to lock output file mutex: 0x"<<hex<<pthread_self()<<dec<<endl;
   jerr<<" Attempting to unlock mutex to avoid deadlock." <<endl;
   jerr<<" However, the output file is likely corrupt at" <<endl;
   jerr<<" this point and the process should be restarted ..." <<endl;
   jerr<<endl;
   pthread_mutex_unlock(&output_file_mutex);
   pthread_exit(NULL);
}


//------------------------------------------------------------------
// Init   -Open output file 
//------------------------------------------------------------------
void MyProcessor::Init(void)
{
   // open HDDM file
   ofs = new ofstream(OUTFILENAME);
   if (!ofs->is_open()){
      cout<<" Error opening output file \""<<OUTFILENAME<<"\"!"<<endl;
      exit(-1);
   }
   fout = new hddm_s::ostream(*ofs);
   Nevents_written = 0;

   HDDM_USE_COMPRESSION = 2;
   auto app = GetApplication();
   app->SetDefaultParameter("HDDM:USE_COMPRESSION", HDDM_USE_COMPRESSION,
                          "Turn on/off compression of the output HDDM stream."
                          " \"0\"=no compression, \"1\"=bz2 compression, \"2\"=z compression (default)");
   HDDM_USE_INTEGRITY_CHECKS = true;
   app->SetDefaultParameter("HDDM:USE_INTEGRITY_CHECKS",
                                HDDM_USE_INTEGRITY_CHECKS,
                          "Turn on/off automatic integrity checking on the"
                          " output HDDM stream."
                          " Set to \"0\" to turn off (it's on by default)");
   app->SetDefaultParameter("MERGE:MIN_TAGGER_HITS", MERGE_MIN_TAGGER_HITS,
                            "skip random-trigger events with fewer tagger hits than this (beam off; default 5); 0 = merge all");
   jout << "MERGE_MIN_TAGGER_HITS = " << MERGE_MIN_TAGGER_HITS << endl;
   app->SetDefaultParameter("MERGE:TAG_KEEP_TRUE", MERGE_TAG_KEEP_TRUE,
                            "1 = the simulated tagger hit always stays; random tagger hits within the merge window before or after it in the same counter are dropped (default 0 = standard merge)");
   jout << "MERGE_TAG_KEEP_TRUE = " << MERGE_TAG_KEEP_TRUE << endl;
   app->SetDefaultParameter("MERGE:FDC_SPLIT_ASSIGN", MERGE_FDC_SPLIT_ASSIGN,
                            "put hits of the split FDC cathode strips 85-108 of random-trigger events on their half (bottom = strip+1000) "
                            "before the merge; switches itself off for a file whose events already carry strips > 1000 (default 1); 0 = off");
   jout << "MERGE_FDC_SPLIT_ASSIGN = " << MERGE_FDC_SPLIT_ASSIGN << endl;
   app->SetDefaultParameter("MERGE:FDC_STRIP_SHAPE", MERGE_FDC_STRIP_SHAPE,
                            "FDC strip pulse merge: 1 = waveform level, measured fADC125 pulse shape, stop/continue of the peak search drawn with the measured probability (default); 2 = first peak of the smooth sum; 0 = one-sample rule");
   hddm_s_merger::set_fdc_strip_shape_merge(MERGE_FDC_STRIP_SHAPE != 0);
   jout << "MERGE_FDC_STRIP_SHAPE = " << MERGE_FDC_STRIP_SHAPE << endl;

   // enable on-the-fly bzip2 compression on output stream
   if (HDDM_USE_COMPRESSION == 0) {
      jout << " HDDM compression disabled" << std::endl;
   } else if (HDDM_USE_COMPRESSION == 1) {
      jout << " Enabling bz2 compression of output HDDM file stream" 
           << std::endl;
      fout->setCompression(hddm_s::k_bz2_compression);
   } else {
      jout << " Enabling z compression of output HDDM file stream (default)" 
           << std::endl;
      fout->setCompression(hddm_s::k_z_compression);
   }

   // enable a CRC data integrity check at the end of each event record
   if (HDDM_USE_INTEGRITY_CHECKS) {
      jout << " Enabling CRC data integrity check in output HDDM file stream"
           << std::endl;
      fout->setIntegrityChecks(hddm_s::k_crc32_integrity);
   }
   else {
      jout << " HDDM integrity checks disabled" << std::endl;
   }

   // We set the mutex type to "ERRORCHECK" so that if the
   // signal handler is called, we can unlock the mutex
   // safely whether we have it locked or not.
   pthread_mutexattr_t attr;
   pthread_mutexattr_init(&attr);
   pthread_mutexattr_settype(&attr, PTHREAD_MUTEX_ERRORCHECK);
   pthread_mutex_init(&output_file_mutex, NULL);
   pthread_mutex_init(&input_file_mutex, NULL);
   pthread_mutex_init(&smearer_mutex, NULL);
   
   // pthreads does not provide an "invalid" value for 
   // a pthread_t that we can initialize with. Furthermore,
   // the pthread_t may be a simple as an integer or as
   // a complicated structure. Hence, to make this portable
   // we clear it with bzero.
   bzero(&output_file_mutex_last_owner, sizeof(pthread_t));
   bzero(&input_file_mutex_last_owner, sizeof(pthread_t));
   bzero(&smearer_mutex_last_owner, sizeof(pthread_t));
   
   // FDC cathode strip readout threshold on raw_amp = q / FDC_ADC_ASCALE (ADC counts). By default the
   // per-strip values of /FDC/packageN/strip_thresholds are used, or 50 where a table is absent.
   app->SetDefaultParameter("FDC:RAW_AMP_THRESHOLD", fdc_config_t::FDC_RAW_AMP_THR,
                            "FDC strip dropped if raw_amp = q / FDC_ADC_ASCALE is below this, in ADC counts;"
                            " < 0 = per strip from CCDB /FDC/packageN/strip_thresholds, 50 where absent (default);"
                            " >= 0 = this value for every strip (0 = no cut)");
   app->SetDefaultParameter("FDC:PEAKAMP_ASCALE", fdc_config_t::FDC_PEAKAMP_ASCALE,
                            "> 0: FDC strip peakAmp = q / this in every run, while the readout threshold stays on"
                            " q / FDC_ADC_ASCALE of the run; <= 0 (default): peakAmp = q / FDC_ADC_ASCALE");
   app->SetDefaultParameter("FDC:Q4_TABLE", fdc_config_t::FDC_Q4_TABLE,
                            "q4: text table of per-strip gain (ADC/pC) and readout threshold (ADC), per-wire plateau efficiency and"
                            " per-plane wire turn-on vs Qw (see FDCSmearer.h); empty (default) = off");
   app->SetDefaultParameter("FDC:STRIP_TIME_TABLE", fdc_config_t::FDC_STRIP_TIME_TABLE,
                            "q5: text table of the strip time shift and spread (ns) vs strip ADC, measured from data (see FDCSmearer.h);"
                            " needs FDC:Q4_TABLE; empty (default) = off");
   for (int k = 0; k < 4; k++)
      app->SetDefaultParameter("FDC:STRIP_T0_PKG" + std::to_string(k + 1), fdc_config_t::FDC_STRIP_T0_PKG[k],
                               "q5: strip time residue of the data REST in this package (ns), subtracted from the strip times; needs FDC:Q4_TABLE");
   app->SetDefaultParameter("FDC:FORM_EFF_TABLE", fdc_config_t::FDC_FORM_EFF_TABLE,
                            "q6: text table of the pseudo-point formation factor eff_data/eff_MC(radius, doca) of the run set (see FDCSmearer.h);"
                            " empty (default) = off");
   app->SetDefaultParameter("FDC:FORM_EFF_PARAMS", fdc_config_t::FDC_FORM_EFF_PARAMS,
                            "q6p: text table of the 14-parameter formation model per run set (see FDCSmearer.h); the row holding the run is used;"
                            " empty (default) = off; exclusive with FDC:FORM_EFF_TABLE");
   app->SetDefaultParameter("FDC:FORM_EFF_TABLE_PLANE", fdc_config_t::FDC_FORM_EFF_TABLE_PLANE,
                            "q15: per-plane table of the formation factor per run set (see FDCSmearer.h); needs FDC:FORM_EFF_PARAMS; empty (default) = off");
   app->SetDefaultParameter("FDC:STRIP_RESPONSE_TABLE", fdc_config_t::FDC_STRIP_RESPONSE_TABLE,
                            "q8ws: per-run-set strip response measured in data (see FDCSmearer.h), replaces the CCDB strip efficiencies; empty (default) = off");
   app->SetDefaultParameter("FDC:LATE_FRAC0", fdc_config_t::FDC_LATE_FRAC0, "q7: late-delay probability away from the cell edge (see FDCSmearer.h)");
   app->SetDefaultParameter("FDC:LATE_FRAC_EDGE", fdc_config_t::FDC_LATE_FRAC_EDGE, "q7: extra late-delay probability at the cell edge, x exp((d - D0)/W)");
   app->SetDefaultParameter("FDC:LATE_D0", fdc_config_t::FDC_LATE_D0, "q7: late delay edge position D0 (mm, default 4.7)");
   app->SetDefaultParameter("FDC:LATE_W", fdc_config_t::FDC_LATE_W, "q7: late delay edge width W (mm, default 0.4)");
   app->SetDefaultParameter("FDC:LATE_TAU_EDGE", fdc_config_t::FDC_LATE_TAU_EDGE, "q7: delay scale of the edge component (ns); <= 0 (default) = LATE_TAU");
   app->SetDefaultParameter("FDC:LATE_TAU", fdc_config_t::FDC_LATE_TAU, "q7: late delay scale (ns, exponential); <= 0 (default) = off");
   app->SetDefaultParameter("FDC:STRIP_YSHIFT_SIGMA", fdc_config_t::FDC_STRIP_YSHIFT_SIGMA, "q7: along-wire strip shift per track and chamber (cm, Gaussian); <= 0 (default) = off");
   app->SetDefaultParameter("FDC:STRIP_YSHIFT_TAILFRAC", fdc_config_t::FDC_STRIP_YSHIFT_TAILFRAC, "q7: fraction of the along-wire shifts drawn from the tail Gaussian");
   app->SetDefaultParameter("FDC:STRIP_YSHIFT_VSIGN", fdc_config_t::FDC_STRIP_YSHIFT_VSIGN, "q7: relative sign of the plane-3 strip shift (+1 = along the wire, default)");
   app->SetDefaultParameter("FDC:STRIP_YSHIFT_TAILSIGMA", fdc_config_t::FDC_STRIP_YSHIFT_TAILSIGMA, "q7: sigma of the tail along-wire shifts (cm)");
   app->SetDefaultParameter("FDC:FORM_KILL", fdc_config_t::FDC_FORM_KILL,
                            "q6: how a crossing is removed: 1 = the track's nearest-wire hit, 2 = the track's strip hits, 3 = one of them at random");
   app->SetDefaultParameter("FDC:FORM_KILL_WIREFRAC", fdc_config_t::FDC_FORM_KILL_WIREFRAC,
                            "q6: with FDC:FORM_KILL = 3, probability that the nearest-wire hit (not the strips) is the one removed (default 0.5)");
   app->SetDefaultParameter("FDC:REST_ASCALE", fdc_config_t::FDC_REST_ASCALE,
                            "q4: > 0: FDC strip q = this x peakAmp after the random merge (a_scale of the data REST); <= 0 (default) = off");
   app->SetDefaultParameter("FDC:DRIFT_SMEAR_NS", fdc_config_t::FDC_DRIFT_SMEAR_NS,
                            "Gaussian drift-time smear in ns, common to the wire and strip hits of one track in one chamber; 0 = off");
   app->SetDefaultParameter("CDC:LATE_FRAC", cdc_config_t::CDC_LATE_FRAC, "q7c2: fraction of CDC hits with an exponential delay (own random stream, never past the window); 0 = off");
   app->SetDefaultParameter("CDC:LATE_TAU", cdc_config_t::CDC_LATE_TAU, "q7c2: mean of that delay in ns");
   app->SetDefaultParameter("CDC:TSMEAR_SCALE", cdc_config_t::CDC_TSMEAR_SCALE,
                            "q7c: universal factor on the CDC drift-time smear (CDC_TDRIFT_SIGMA + diffusion); 1 = CCDB as is");
   app->SetDefaultParameter("FDC:FIT_SMEAR_NS", fdc_config_t::FDC_FIT_SMEAR_NS,
                            "q7f: extra Gaussian drift-time smear in ns at the fit stage (after formation; conditioned on no hit crossing a time window); 0 = off");
   app->SetDefaultParameter("FDC:CATHODE_SIGMA", fdc_config_t::FDC_CATHODE_SIGMA_SET,
                            "FDC_CATHODE_SIGMA override in microns, sets the strip pedestal noise; < 0 = CCDB");
   app->SetDefaultParameter("FDC:GAIN_SCALE", fdc_config_t::FDC_GAIN_SCALE,
                            "FDC gas-gain factor on the strip charge and wire dE before the thresholds; 1 = off");
   for (int i = 0; i < 4; i++)
      app->SetDefaultParameter("FDC:GAIN_PKG" + std::to_string(i + 1), fdc_config_t::FDC_GAIN_PKG[i],
                               "FDC extra gain factor for package " + std::to_string(i + 1) + " (times FDC:GAIN_SCALE); 1 = off");
   app->SetDefaultParameter("FDC:GAIN_SIGMA", fdc_config_t::FDC_GAIN_SIGMA,
                            "FDC avalanche gain fluctuation (log-normal sigma), one factor per chamber and track for wire and strips; 0 = off");
   app->SetDefaultParameter("FDC:DOCA_ATTEN", fdc_config_t::FDC_DOCA_ATTEN,
                            "FDC signal attenuation a: wire dE and strip q scaled by max(0.05, 1 - a doca^2) (doca in cm); 0 = off");
   app->SetDefaultParameter("FDC:STRIP_THRESHOLD", fdc_config_t::FDC_STRIP_THR_SET,
                            "FDC strip charge threshold in pC; < 0 = FDC_THRESHOLD_FACTOR * FDC_PED_NOISE (CCDB)");
   app->SetDefaultParameter("FDC:WIRE_THRESHOLD_KEV", fdc_config_t::FDC_WIRE_THR_KEV_SET,
                            "FDC anode threshold on the gain-scaled wire dE in keV; < 0 = FDC_THRESH_KEV (CCDB)");

   return; //NOERROR;
}

void MyProcessor::BeginRun(const std::shared_ptr<const JEvent>& event)
{
    // Generally, simulations should be generated and analyzed with a non-default
    // set of calibrations, since the calibrations needed for simulations are
    // different than those needed for data.  
    // Conventionally, the CCDB variations needed for simulations start with the 
    // string "mc".  To guard against accidentally not setting the variation correctly
    // we check to see if the variation is set and if it contains the string "mc".
    // Note that for now, we only print a warning and do not exit immediately.
    // It might be advisable to apply some tougher love.
        double ecal_installed = 0;

	auto locRunNumber = event->GetRunNumber();
	
	if(locCheckCCDBContext) {
	  // only do this once per brun record
	  locCheckCCDBContext = true;
	  
	  // load the CCDB context
	  auto app =  event->GetJApplication();
	  auto run_number = event->GetRunNumber();
	  JCalibration* jcalib = app->GetService<JCalibrationManager>()->GetJCalibration(run_number);
	  
	  string context = jcalib->GetContext();
	  
	  jout << "checking context = " << context << endl;
	  
	  // Really we should parse the context string, but since "mc" shouldn't show up
	  // outside of the context, we just search the whole string.
	  // Also make sure that the variation is being set
	  if( (context.find("variation") == string::npos) || (context.find("mc") == string::npos) ) {
	    PrintCCDBWarning(context);
	  }
	  
	  std::map<string, float> parms;
	  jcalib->Get("TOF/tof_parms", parms);
	  hddm_s_merger::set_ftof_min_delta_t_ns(parms.at("TOF_TWO_HIT_RESOL"));
	  jcalib->Get("FDC/fdc_parms", parms);
	  hddm_s_merger::set_fdc_wires_min_delta_t_ns(parms.at("FDC_TWO_HIT_RESOL"));
	  jcalib->Get("START_COUNTER/start_parms", parms);
	  hddm_s_merger::set_stc_min_delta_t_ns(parms.at("START_TWO_HIT_RESOL"));
	  jcalib->Get("BCAL/bcal_parms", parms);
	  hddm_s_merger::set_bcal_min_delta_t_ns(parms.at("BCAL_TWO_HIT_RESOL"));
	  jcalib->Get("FCAL/fcal_parms", parms);
	  hddm_s_merger::set_fcal_min_delta_t_ns(parms.at("FCAL_TWO_HIT_RESOL"));
	  
	  jcalib->Get("ECAL/install_status", ecal_installed); 
	  
	}
	

	// load configuration parameters for all the detectors
	pthread_mutex_lock(&smearer_mutex);
	smearer_mutex_last_owner = pthread_self();
	
	if(smearer != NULL)
	  delete smearer;
	
        if(ecal_installed < 0.5){ // exclude ECAL
          cout << "ECAL is not installed in this run  = " << endl;
          // Since DETECTORS_TO_LOAD="all" uses all sub-detectoctors listed in smear.cc, just use this list and exclude the ECAL         
          config->DETECTORS_TO_LOAD = "BCAL,FCAL,CDC,FDC,TOF,START,TAGH,TAGM,PS,PSC,TPOL,DIRC,CCAL,FMWPC,CTOF,TRD";
        }
	
	smearer = new Smear(config, event, config->DETECTORS_TO_LOAD);
	
	
#ifdef HAVE_RCDB
	// Pull configuration parameters from RCDB
	bool haveRCDBConfigFile = false;
	if(!config->SKIP_READING_RCDB) {
	  haveRCDBConfigFile = config->ParseRCDBConfigFile(locRunNumber);
	}
	if(haveRCDBConfigFile) {
	  
	        const double fadc250_period_ns(4.);
	        const double fadc125_period_ns(8.);
		
		// Default parameters

		int cdc_npeak     =  1;
		double cdc_nw     =  200.;

                // cathode strips fa125 readout
		int fdc_npeak     =  1;
		double fdc_nw  =  80.;

		// wires f1tdc readout
		int fdc_nhits     =  100;
		double fdc_width = 50;
		
		int stc_npeak     =  3;
		int stc_nhits     =  8;
		double stc_width  =  80;
		double stc_nsa    =  20;
		double stc_nsb    =  5;
             
		int bcal_npeak     =  1;
		int bcal_nhits     =  8;
		double bcal_width  =  100;
		double bcal_nsa    =  26;
		double bcal_nsb    =  1;

		int tof_npeak     =  3;
		int tof_nhits     =  64;
		double tof_width  =  80;
		double tof_nsa    =  10;
		double tof_nsb    =  1;

		int fcal_npeak     =  3;
		double fcal_nsa    =  15;
		double fcal_nsb    =  1;

		int ps_npeak   =  3;
		double ps_nsa  =  10;
		double ps_nsb  =  3;

		int psc_npeak     =  3;
		int psc_nhits     =  8;
		double psc_nsa    =  6;
		double psc_nsb    =  3;
		double psc_width  =  100;

		int tagm_npeak     =  3;
		int tagm_nhits     =  8;

		double tagm_width  =  60;
		double tagm_nsa    =  6;
		double tagm_nsb    =  3;

		int tpol_npeak  =  1;


		// hits merging / truncation parameters for the CDC
		if(config->readout["CDC"].size() > 0){
		  cdc_npeak   =  config->readout["CDC"].at("NPEAK");
		  cdc_nw      =  config->readout["CDC"].at("NW");
		}

		// first 16 and last 20 samples are used for data processing
		double cdc_gate = (cdc_nw - 36) * fadc125_period_ns;   

		hddm_s_merger::set_cdc_max_hits(cdc_npeak);
		hddm_s_merger::set_cdc_readout_window_ns(cdc_gate);
		


		// hits merging / truncation parameters for the FDC
		if(config->readout["FDC"].size() > 0){
		  fdc_nhits  =  config->readout["FDC"].at("NHITS");
		  fdc_width = config->readout["FDC"].at("WIDTH");
		  fdc_npeak  =  config->readout["FDC"].at("NPEAK");
		  fdc_nw  =  config->readout["FDC"].at("NW");
		}

		double fdc_gate = (fdc_nw - 36) * fadc125_period_ns;

		hddm_s_merger::set_fdc_wires_max_hits(fdc_nhits);
		// FDC wires: the merge keeps the CCDB two-hit resolution FDC/fdc_parms FDC_TWO_HIT_RESOL (set above, 25 ns), the same
		// value HDGeant4 uses for its own wire hit merging, instead of the readout WIDTH + 5 ns (55 ns). Measured on real
		// random-trigger events of all run periods (2026-12-29): no two hits on a wire closer than 18 ns, about 60% of second
		// hits recorded at 20-30 ns, all from about 31 ns; 25 ns is the compromise.
		(void)fdc_width;
		jout << "FDC wire merge two-hit resolution = " << hddm_s_merger::get_fdc_wires_min_delta_t_ns()
		     << " ns (CCDB FDC_TWO_HIT_RESOL; readout WIDTH not used for FDC wires)" << endl;
		hddm_s_merger::set_fdc_strips_max_hits(fdc_npeak);
		hddm_s_merger::set_fdc_strips_readout_window_ns(fdc_gate);



		// hits merging / truncation parameters for the STC
		if(config->readout["ST"].size() > 0){
		  stc_npeak = config->readout["ST"].at("NPEAK");
		  stc_nhits = config->readout["ST"].at("NHITS");
		  stc_width = config->readout["ST"].at("WIDTH");
		  stc_nsa = config->readout["ST"].at("NSA");
		  stc_nsb = config->readout["ST"].at("NSB");
		}
		
		double stc_gate = (stc_nsa + stc_nsb) * fadc250_period_ns;

		hddm_s_merger::set_stc_adc_max_hits(stc_npeak);
		hddm_s_merger::set_stc_tdc_max_hits(stc_nhits);
		hddm_s_merger::set_stc_min_delta_t_ns(stc_width + 5.);
		hddm_s_merger::set_stc_integration_window_ns(stc_gate);
		

		// hits merging / truncation parameters for the BCAL
		if(config->readout["BCAL"].size() > 0){
		  bcal_npeak  =  config->readout["BCAL"].at("NPEAK");
		  bcal_nhits  =  config->readout["BCAL"].at("NHITS");
		  bcal_width = config->readout["BCAL"].at("WIDTH");
		  bcal_nsa = config->readout["BCAL"].at("NSA");
		  bcal_nsb = config->readout["BCAL"].at("NSB");
		}

		double bcal_gate = (bcal_nsa + bcal_nsb) * fadc250_period_ns;

		hddm_s_merger::set_bcal_adc_max_hits(bcal_npeak);
		hddm_s_merger::set_bcal_tdc_max_hits(bcal_nhits);
		hddm_s_merger::set_bcal_min_delta_t_ns(bcal_width + 5.);
		hddm_s_merger::set_bcal_integration_window_ns(bcal_gate);

	       
		
		// hits merging / truncation parameters for the TOF
		if(config->readout["TOF"].size() > 0){
		  tof_npeak = config->readout["TOF"].at("NPEAK");
		  tof_nhits = config->readout["TOF"].at("NHITS");
		  tof_width = config->readout["TOF"].at("WIDTH");
		  tof_nsa = config->readout["TOF"].at("NSA");
		  tof_nsb = config->readout["TOF"].at("NSB");		  
		}

		double tof_gate = (tof_nsa + tof_nsb) * fadc250_period_ns;

		hddm_s_merger::set_ftof_adc_max_hits(tof_npeak);
		hddm_s_merger::set_ftof_tdc_max_hits(tof_nhits);
		hddm_s_merger::set_ftof_min_delta_t_ns(tof_width + 5.);
		hddm_s_merger::set_ftof_integration_window_ns(tof_gate);
		

		// hits merging / truncation parameters for the FCAL
		if(config->readout["FCAL"].size() > 0){
		  fcal_npeak = config->readout["FCAL"].at("NPEAK");
		  fcal_nsb = config->readout["FCAL"].at("NSB");
		  
		}

		double fcal_gate = (fcal_nsa + fcal_nsb) * fadc250_period_ns;

		hddm_s_merger::set_fcal_max_hits(fcal_npeak);
		hddm_s_merger::set_fcal_integration_window_ns(fcal_gate);


		// hits merging / truncation parameters for the ECAL
		int ecal_npeak     =  3;
		double ecal_nsa    =  15;
		double ecal_nsb    =  1;
		
		if(config->readout["ECAL"].size() > 0){
		  ecal_npeak = config->readout["ECAL"].at("NPEAK");
		  ecal_nsb = config->readout["ECAL"].at("NSB");		  
		}
		
		double ecal_gate = (ecal_nsa + ecal_nsb) * fadc250_period_ns;
		
		hddm_s_merger::set_ecal_max_hits(ecal_npeak);
		hddm_s_merger::set_ecal_integration_window_ns(ecal_gate);
				
		
		// hits merging / truncation parameters for the CCAL
		int ccal_npeak     =  3;
		double ccal_nsa    =  15;
		double ccal_nsb    =  1;
		
		if(config->readout["CCAL"].size() > 0){
		  ccal_npeak = config->readout["CCAL"].at("NPEAK");
		  ccal_nsb = config->readout["CCAL"].at("NSB");		  
		}

		double ccal_gate = (ccal_nsa + ccal_nsb) * fadc250_period_ns;
		
		hddm_s_merger::set_ccal_max_hits(ccal_npeak);
		hddm_s_merger::set_ccal_integration_window_ns(ccal_gate);

		


		// hits merging / truncation parameters for the PS
		if(config->readout["PS"].size() > 0){
		  ps_npeak = config->readout["PS"].at("NPEAK");
		  ps_nsa = config->readout["PS"].at("NSA");
		  ps_nsb = config->readout["PS"].at("NSB");
		}

		if(config->readout["PSC"].size() > 0){
		  psc_npeak = config->readout["PSC"].at("NPEAK");
		  psc_nhits = config->readout["PSC"].at("NHITS");
		  psc_nsa = config->readout["PSC"].at("NSA");
		  psc_nsb = config->readout["PSC"].at("NSB");
		  psc_width = config->readout["PSC"].at("WIDTH");
		}

		double ps_gate  = (ps_nsa + ps_nsb) * fadc250_period_ns;
		double psc_gate = (psc_nsa + psc_nsb) * fadc250_period_ns;

		hddm_s_merger::set_ps_max_hits(ps_npeak);
		hddm_s_merger::set_ps_integration_window_ns(ps_gate);

		hddm_s_merger::set_psc_adc_max_hits(psc_npeak);
		hddm_s_merger::set_psc_tdc_max_hits(psc_nhits);
		hddm_s_merger::set_psc_min_delta_t_ns(psc_width + 5.);
		hddm_s_merger::set_psc_integration_window_ns(psc_gate);
		

		// hits merging / truncation parameters for the TAGM/TAGH
		if(config->readout["TAGM"].size() > 0){
		  tagm_npeak = config->readout["TAGM"].at("NPEAK");
		  tagm_nhits = config->readout["TAGM"].at("NHITS");
		  tagm_width = config->readout["TAGM"].at("WIDTH");
		  tagm_nsa = config->readout["TAGM"].at("NSA");
		  tagm_nsb = config->readout["TAGM"].at("NSB");
		}

		double tagm_gate = (tagm_nsa + tagm_nsb) * fadc250_period_ns;
		
		hddm_s_merger::set_tag_adc_max_hits(tagm_npeak);
		hddm_s_merger::set_tag_tdc_max_hits(tagm_nhits);
		hddm_s_merger::set_tag_min_delta_t_ns(tagm_width + 5.);
		hddm_s_merger::set_tag_integration_window_ns(tagm_gate);
		

		// hits merging / truncation parameters for the TPOL		
		if(config->readout["TPOL"].size() > 0){
		  tpol_npeak = config->readout["TPOL"].at("NPEAK");
		}
		
		hddm_s_merger::set_tpol_max_hits(tpol_npeak);


	}

#endif  // HAVE_RCDB

    // fast forward any merger input files over skipped events, once per
    // run: a later thread repeating this would rewind the shared streams
    // to the start of the file for all threads
    if (merge_positioned_run != locRunNumber) {
      std::map<hddm_s::istream*,hddm_s::streamposition>::iterator iter;
      for (iter = start2merge.begin(); iter != start2merge.end(); ++iter) {
        hddm_s::HDDM record2;

        iter->first->setPosition(start2merge.at(iter->first));
        iter->first->skip(skip2merge[iter->first]);
          
		if (!(*iter->first >> record2)) {
			std::cerr << "Trying to merge from empty input file, "
					  << "cannot continue!" << std::endl;
			exit(-1);
		}

        skip2merge[iter->first] = 0;
      }
      merge_positioned_run = locRunNumber;
    }

    hddm_s_merger::set_config_run_loaded(locRunNumber);
    pthread_mutex_unlock(&smearer_mutex);
    return; //NOERROR;
}

//------------------------------------------------------------------
// Process - Do processing for each event here
//------------------------------------------------------------------
void MyProcessor::Process(const std::shared_ptr<const JEvent>& event)
{
   JEventSource *source = event->GetJEventSource();
   DEventSourceHDDM *hddm_source = dynamic_cast<DEventSourceHDDM*>(source);
   if (!hddm_source) {
      cerr << " This program MUST be used with an HDDM file as input!" << endl;
      exit(-1);
   }
   hddm_s::HDDM *record = const_cast<hddm_s::HDDM*>(event->GetSingle<hddm_s::HDDM>());
   if (!record)
      return; //NOERROR;
 
   // Make sure the run-dependent config has been loaded for this run
   hddm_s::PhysicsEventList pev = record->getPhysicsEvents();
   if (pev.size() > 0) {
      if (hddm_s_merger::get_config_run_loaded() != pev(0).getRunNo()) {
         BeginRun(event);
      }
   }

   // Handle geometry records
   hddm_s::GeometryList geom = record->getGeometrys();
   if (geom.size() > 0) {
   JGeometryXML *jgeom = dynamic_cast<JGeometryXML*>(DEvent::GetDGeometry(event)->GetJGeometry());
      geom(0).setMd5smear(jgeom->GetChecksum());
      if (geom(0).getMd5smear() != geom(0).getMd5simulation()) {
         std::cerr << "Warning: simulation geometry checksum does not match"
                   << " the geometry description used by mcsmear."
                   << std::endl;
      }
   }
   
   // Smear values
   smearer->SmearEvent(record);

   // Load any external events to be merged during smearing
   std::map<hddm_s::istream*,double>::iterator iter;
   for (iter = files2merge.begin(); iter != files2merge.end(); ++ iter) {
      int count = iter->second;
      if (count != iter->second) {
         count = gDRandom.Poisson(iter->second);
      }
      for (int i=0; i < count; ++i) {
         std::unique_ptr<hddm_s::HDDM> record2;
         for (long ntries = 0; ; ++ntries) {
            record2.reset(new hddm_s::HDDM);
            if (!(*iter->first >> *record2)) {
               //pthread_mutex_lock(&input_file_mutex);
               //input_file_mutex_last_owner = pthread_self();
               iter->first->setPosition(start2merge.at(iter->first));
               if (!(*iter->first >> *record2)) {
                  //pthread_mutex_unlock(&input_file_mutex);
                  std::cerr << "Trying to merge from empty input file, "
                            << "cannot continue!" << std::endl;
                  exit(-1);
               }
               //pthread_mutex_unlock(&input_file_mutex);
            }
            ++Nmerge_read;
            if (CountTaggerHits(*record2) >= MERGE_MIN_TAGGER_HITS)
               break;
            ++Nmerge_skipped;
            if (ntries > 10000000) {
               std::cerr << "No random-trigger event with at least "
                         << MERGE_MIN_TAGGER_HITS << " tagger hits found "
                         << "in the merge input file, cannot continue!"
                         << std::endl;
               exit(-1);
            }
         }
         
         if (MERGE_FDC_SPLIT_ASSIGN) {
            bool labeled;
            {
               std::lock_guard<std::mutex> lock(fdc_split_mutex);
               labeled = fdc_split_labeled[iter->first];
            }
            if (!labeled && fdc_split_numbering_present(*record2)) {
               std::lock_guard<std::mutex> lock(fdc_split_mutex);
               if (!fdc_split_labeled[iter->first]) {
                  fdc_split_labeled[iter->first] = true;
                  hddm_s::PhysicsEventList pev2 = record2->getPhysicsEvents();
                  std::cout << " FDC split-strip half assignment switched off for random-trigger file "
                            << names2merge[iter->first] << ": it carries the split numbering (strip > 1000 in event "
                            << ((pev2.size() > 0)? pev2(0).getEventNo() : -1) << ")" << std::endl;
               }
               labeled = true;
            }
            if (!labeled) {
               fdc_split_assign_counts c;
               assign_fdc_split_halves(*record2, [](){ return gDRandom.Uniform(); }, c);
               std::lock_guard<std::mutex> lock(fdc_split_mutex);
               fdc_split_counts.triplet += c.triplet;
               fdc_split_counts.wire_only += c.wire_only;
               fdc_split_counts.strip_only += c.strip_only;
               fdc_split_counts.drawn += c.drawn;
               fdc_split_counts.split_elements += c.split_elements;
               ++fdc_split_events;
            }
         }

         if(config->MERGE_TAGGER_HITS == false) {
         	hddm_s_merger::set_tag_merging(false);
         }
         hddm_s_merger::set_t_shift_ns(0);
         hddm_s::RFsubsystemList RFtimes = record2->getRFsubsystems();
         hddm_s::RFsubsystemList::iterator RFiter;
         for (RFiter = RFtimes.begin(); RFiter != RFtimes.end(); ++RFiter)
            if (RFiter->getJtag() == "TAGH")
               hddm_s_merger::set_t_shift_ns(-RFiter->getTsync());
         long nonfinite0 = hddm_s_merger::get_nonfinite_times_this_thread();
         hddm_s_merger::set_tag_keep_true(MERGE_TAG_KEEP_TRUE);
         if (MERGE_FDC_STRIP_SHAPE == 1)
            hddm_s_merger::set_fdc_strip_uniform([](){ return gDRandom.Uniform(); });
         else
            hddm_s_merger::set_fdc_strip_uniform(nullptr);
         *record += *record2;
         if (hddm_s_merger::get_nonfinite_times_this_thread() != nonfinite0) {
            static std::mutex warned_mutex;
            static std::map<hddm_s::istream*, bool> warned;
            std::lock_guard<std::mutex> lock(warned_mutex);
            if (!warned[iter->first]) {
               warned[iter->first] = true;
               std::cerr << "mcsmear WARNING: random-trigger file "
                         << names2merge[iter->first] << " contains hits "
                         << "with a non-finite time; they are merged as they "
                         << "are (totals at the end of the job)" << std::endl;
            }
         }
      }
   }

   // q4: FDC strip q = FDC:REST_ASCALE x peakAmp for MC and random hits alike
   FDCSmearer::SetRestQ(record);

   // Apply DAQ truncation to hit lists
   if (config->APPLY_HITS_TRUNCATION)
      hddm_s_merger::truncate_hits(*record);

   // Write event to output file
   //pthread_mutex_lock(&output_file_mutex);
   //output_file_mutex_last_owner = pthread_self();
   *fout << *record;
   Nevents_written++;
   //pthread_mutex_unlock(&output_file_mutex);

   return; //NOERROR;
}

//------------------------------------------------------------------
// Finish   -Close output file here
//------------------------------------------------------------------
void MyProcessor::Finish(void)
{
   if (fout)
      delete fout;
   if (ofs) {
      ofs->close();
      cout << endl << "Closed HDDM file" << endl;
   }
   cout << " " << Nevents_written.load() << " event written to " << OUTFILENAME
        << endl;
   if (files2merge.size() > 0)
      cout << " random-trigger merge: " << Nmerge_read << " events read, "
           << Nmerge_skipped << " skipped with fewer than "
           << MERGE_MIN_TAGGER_HITS << " tagger hits" << endl;
   if (MERGE_TAG_KEEP_TRUE)
      cout << " tagger keep-true merge: " << hddm_s_merger::get_tag_hidden_total()
           << " random tagger hits dropped next to a simulated tagger hit" << endl;
   if (files2merge.size() > 0 && MERGE_FDC_SPLIT_ASSIGN) {
      long n = fdc_split_counts.triplet + fdc_split_counts.wire_only + fdc_split_counts.strip_only + fdc_split_counts.drawn;
      cout << " FDC split-strip half assignment: " << fdc_split_events << " random-trigger events, " << n
           << " hits on strips 85-108: wire + other strip " << fdc_split_counts.triplet << ", wire only " << fdc_split_counts.wire_only
           << ", other strip only " << fdc_split_counts.strip_only << ", drawn " << fdc_split_counts.drawn << "; "
           << fdc_split_counts.split_elements << " strip elements divided between the halves" << endl;
   }
   std::map<std::string, long> nonfinite = hddm_s_merger::get_nonfinite_time_counts();
   for (auto &nf : nonfinite)
      cout << " WARNING: " << nf.second << " random-trigger " << nf.first
           << " hits with a non-finite time were merged" << endl;
   
   return; //NOERROR;
}
