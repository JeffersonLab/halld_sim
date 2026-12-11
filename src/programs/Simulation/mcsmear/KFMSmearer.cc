// Smearing class for the KLF flux monitor (KFM), KLF take 7.
//
// Straws (kfmStrawTruthHit -> kfmStrawHit): as the CDCSmearer, with the
// CDC drift-time spread (diffusion + electronics), pedestal noise and ADC
// amplitude scale; the threshold is the median CDC wire threshold; no
// per-channel efficiencies and no gain-vs-doca correction (none exist for
// the KFM). Hits are kept inside the trigger lookback + CDC time window.
//
// Scintillators (kfmFwc/Fri/TofTruthHit -> kfmFwc/Fri/TofHit): as the
// TOFSmearer, with photo-statistics from TOF/tof_parms TOF_PHOTONS_PERMEV,
// a time resolution of 0.2 ns per PMT (S. Fegan) and the GlueX TOF
// threshold TOF_THRESH_MEV applied to the energy seen at the PMT (in
// HDGeant4 the KFM threshold is a tiny 0.001 keV). dE stays the energy
// seen at the PMT, without an attenuation correction.

#include "KFMSmearer.h"
#include "DANA/DEvent.h"

#include <algorithm>


//-----------
// kfm_config_t  (constructor)
//-----------
kfm_config_t::kfm_config_t(const std::shared_ptr<const JEvent>& event)
{
	STRAW_TDRIFT_SIGMA = 0;
	STRAW_TIME_WINDOW = 0;
	STRAW_PEDESTAL_SIGMA = 0;
	STRAW_DIFFUSION_PAR1 = 0;
	STRAW_DIFFUSION_PAR2 = 0;
	STRAW_DIFFUSION_PAR3 = 0;
	STRAW_ASCALE = 1.;
	STRAW_INTEGRAL_TO_AMPLITUDE = 1. / 28.8;    // as the CDC
	STRAW_THRESHOLD = 0;
	COUNTER_TIME_SIGMA = 0.2;
	COUNTER_PHOTONS_PERMEV = 400.;
	COUNTER_THRESH_MEV = 0;

	jout << "KFM: get CDC/cdc_parms parameters from CCDB..." << endl;
	map<string, double> cdcparms;
	if (DEvent::GetCalib(event, "CDC/cdc_parms", cdcparms)) {
		jerr << "Problem loading CDC/cdc_parms from CCDB!" << endl;
	} else {
		STRAW_TDRIFT_SIGMA   = cdcparms["CDC_TDRIFT_SIGMA"];
		STRAW_TIME_WINDOW    = cdcparms["CDC_TIME_WINDOW"];
		STRAW_PEDESTAL_SIGMA = cdcparms["CDC_PEDESTAL_SIGMA"];
	}
	jout << "KFM: get CDC/diffusion_parms parameters from CCDB..." << endl;
	map<string, double> diffusionparms;
	if (DEvent::GetCalib(event, "CDC/diffusion_parms", diffusionparms)) {
		jerr << "Problem loading CDC/diffusion_parms from CCDB!" << endl;
	} else {
		STRAW_DIFFUSION_PAR1 = diffusionparms["d1"];
		STRAW_DIFFUSION_PAR2 = diffusionparms["d2"];
		STRAW_DIFFUSION_PAR3 = diffusionparms["d3"];
	}
	jout << "KFM: get CDC/digi_scales parameters from CCDB..." << endl;
	map<string, double> digi_scales;
	if (DEvent::GetCalib(event, "CDC/digi_scales", digi_scales)) {
		jerr << "Problem loading CDC/digi_scales from CCDB!" << endl;
	} else {
		STRAW_ASCALE = digi_scales["CDC_ADC_ASCALE"];
	}
	vector<double> thresholds;
	if (DEvent::GetCalib(event, "CDC/hit_thresholds", thresholds) ||
	    thresholds.size() == 0)
	{
		jerr << "Problem loading CDC/hit_thresholds from CCDB!" << endl;
	} else {
		std::sort(thresholds.begin(), thresholds.end());
		STRAW_THRESHOLD = thresholds[thresholds.size() / 2];
	}

	jout << "KFM: get TOF/tof_parms parameters from CCDB..." << endl;
	map<string, double> tofparms;
	if (DEvent::GetCalib(event, "TOF/tof_parms", tofparms)) {
		jerr << "Problem loading TOF/tof_parms from CCDB!" << endl;
	} else {
		COUNTER_PHOTONS_PERMEV = tofparms.at("TOF_PHOTONS_PERMEV");
		COUNTER_THRESH_MEV = tofparms.at("TOF_THRESH_MEV");
	}

	jout << "KFM: straw threshold " << STRAW_THRESHOLD << " ADC, "
	     << "time window " << STRAW_TIME_WINDOW << " ns; scintillator "
	     << "threshold " << COUNTER_THRESH_MEV << " MeV, "
	     << COUNTER_PHOTONS_PERMEV << " photons/MeV, sigma_t "
	     << COUNTER_TIME_SIGMA << " ns" << endl;
}

//-----------
// SmearCounterHit: returns false if the hit is below threshold
//-----------
bool KFMSmearer::SmearCounterHit(double &t, double &dE)
{
	if (config->SMEAR_HITS) {
		t += gDRandom.SampleGaussian(kfm_config->COUNTER_TIME_SIGMA);
		double npe = dE * 1000. * kfm_config->COUNTER_PHOTONS_PERMEV;
		npe += gDRandom.SampleGaussian(sqrt(npe));
		dE = npe / kfm_config->COUNTER_PHOTONS_PERMEV / 1000.;
	}
	return (dE * 1000. > kfm_config->COUNTER_THRESH_MEV);
}

//-----------
// SmearEvent
//-----------
void KFMSmearer::SmearEvent(hddm_s::HDDM *record)
{
	// straws

	double t_max = config->TRIGGER_LOOKBACK_TIME + kfm_config->STRAW_TIME_WINDOW;
	hddm_s::KfmStrawList straws = record->getKfmStraws();
	hddm_s::KfmStrawList::iterator iter;
	for (iter = straws.begin(); iter != straws.end(); ++iter) {
		iter->deleteKfmStrawHits();
		hddm_s::KfmStrawTruthHitList thits = iter->getKfmStrawTruthHits();
		hddm_s::KfmStrawTruthHitList::iterator titer;
		for (titer = thits.begin(); titer != thits.end(); ++titer) {
			double t = titer->getT();
			double q = titer->getQ();
			double d = titer->getD();
			double amplitude = q;
			double smearcharge = 0;
			if (config->SMEAR_HITS) {
				double dsq = d*d;
				double sig_diffusion = kfm_config->STRAW_DIFFUSION_PAR1*d
				                     + kfm_config->STRAW_DIFFUSION_PAR2*dsq
				                     + kfm_config->STRAW_DIFFUSION_PAR3*dsq*d;
				double sig_electronics = kfm_config->STRAW_TDRIFT_SIGMA*1.0e9;
				t += gDRandom.SampleGaussian(sig_electronics + sig_diffusion);
				smearcharge = gDRandom.SampleGaussian(kfm_config->STRAW_PEDESTAL_SIGMA);
			}
			q += smearcharge;
			amplitude += smearcharge;
			double raw_amplitude = amplitude * kfm_config->STRAW_INTEGRAL_TO_AMPLITUDE
			                                 / kfm_config->STRAW_ASCALE;
			if (raw_amplitude > 3995)
				raw_amplitude = 3995;
			if (t > config->TRIGGER_LOOKBACK_TIME && t < t_max &&
			    raw_amplitude > kfm_config->STRAW_THRESHOLD)
			{
				hddm_s::KfmStrawHitList hits = iter->addKfmStrawHits();
				hits().setT(t);
				hits().setQ(q);
			}
		}
		if (config->DROP_TRUTH_HITS)
			iter->deleteKfmStrawTruthHits();
	}

	// forward window counter

	hddm_s::KfmFwcCounterList fwcs = record->getKfmFwcCounters();
	hddm_s::KfmFwcCounterList::iterator fiter;
	for (fiter = fwcs.begin(); fiter != fwcs.end(); ++fiter) {
		fiter->deleteKfmFwcHits();
		hddm_s::KfmFwcTruthHitList thits = fiter->getKfmFwcTruthHits();
		hddm_s::KfmFwcTruthHitList::iterator titer;
		for (titer = thits.begin(); titer != thits.end(); ++titer) {
			double t = titer->getT();
			double dE = titer->getDE();
			if (SmearCounterHit(t, dE)) {
				hddm_s::KfmFwcHitList hits = fiter->addKfmFwcHits();
				hits().setT(t);
				hits().setDE(dE);
			}
		}
		if (config->DROP_TRUTH_HITS)
			fiter->deleteKfmFwcTruthHits();
	}

	// forward range indicator

	hddm_s::KfmFriCounterList fris = record->getKfmFriCounters();
	hddm_s::KfmFriCounterList::iterator riter;
	for (riter = fris.begin(); riter != fris.end(); ++riter) {
		riter->deleteKfmFriHits();
		hddm_s::KfmFriTruthHitList thits = riter->getKfmFriTruthHits();
		hddm_s::KfmFriTruthHitList::iterator titer;
		for (titer = thits.begin(); titer != thits.end(); ++titer) {
			double t = titer->getT();
			double dE = titer->getDE();
			if (SmearCounterHit(t, dE)) {
				hddm_s::KfmFriHitList hits = riter->addKfmFriHits();
				hits().setEnd(titer->getEnd());
				hits().setT(t);
				hits().setDE(dE);
			}
		}
		if (config->DROP_TRUTH_HITS)
			riter->deleteKfmFriTruthHits();
	}

	// TOF wall

	hddm_s::KfmTofCounterList tofs = record->getKfmTofCounters();
	hddm_s::KfmTofCounterList::iterator oiter;
	for (oiter = tofs.begin(); oiter != tofs.end(); ++oiter) {
		oiter->deleteKfmTofHits();
		hddm_s::KfmTofTruthHitList thits = oiter->getKfmTofTruthHits();
		hddm_s::KfmTofTruthHitList::iterator titer;
		for (titer = thits.begin(); titer != thits.end(); ++titer) {
			double t = titer->getT();
			double dE = titer->getDE();
			if (SmearCounterHit(t, dE)) {
				hddm_s::KfmTofHitList hits = oiter->addKfmTofHits();
				hits().setEnd(titer->getEnd());
				hits().setT(t);
				hits().setDE(dE);
			}
		}
		if (config->DROP_TRUTH_HITS)
			oiter->deleteKfmTofTruthHits();
	}

	if (config->DROP_TRUTH_HITS) {
		hddm_s::KlongFluxMonitorList kfms = record->getKlongFluxMonitors();
		if (kfms.size() > 0) {
			kfms().deleteKfmStrawTruthPoints();
			kfms().deleteKfmScintTruthPoints();
		}
	}
}
