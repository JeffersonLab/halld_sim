#include "FDCSmearer.h"

#include <FDC/DFDCGeometry.h>
#include <JANA/JException.h>
#include "DANA/DEvent.h"


#include <sstream>
#include <fstream>
#include <set>
#include <tuple>
#include <cmath>
#include <random>
#include <vector>

double fdc_config_t::FDC_CATHODE_SIGMA_SET(-1.);
double fdc_config_t::FDC_DRIFT_SMEAR_NS(0.);
double fdc_config_t::FDC_FIT_SMEAR_NS(0.);
double fdc_config_t::FDC_GAIN_SCALE(1.);
double fdc_config_t::FDC_GAIN_PKG[4] = {1., 1., 1., 1.};
double fdc_config_t::FDC_DOCA_ATTEN(0.);
double fdc_config_t::FDC_GAIN_SIGMA(0.);
double fdc_config_t::FDC_STRIP_THR_SET(-1.);
double fdc_config_t::FDC_WIRE_THR_KEV_SET(-1.);
double fdc_config_t::FDC_RAW_AMP_THR(-1.);
const double fdc_config_t::FDC_RAW_AMP_THR_DEFAULT(50.);
double fdc_config_t::FDC_PEAKAMP_ASCALE(-1.);
std::string fdc_config_t::FDC_Q4_TABLE("");
std::string fdc_config_t::FDC_STRIP_TIME_TABLE("");
double fdc_config_t::FDC_STRIP_T0_PKG[4] = {0., 0., 0., 0.};
std::string fdc_config_t::FDC_FORM_EFF_TABLE("");
std::string fdc_config_t::FDC_FORM_EFF_PARAMS("");
std::string fdc_config_t::FDC_FORM_EFF_TABLE_PLANE("");
std::string fdc_config_t::FDC_STRIP_RESPONSE_TABLE("");
double fdc_config_t::FDC_LATE_FRAC0(0.), fdc_config_t::FDC_LATE_FRAC_EDGE(0.), fdc_config_t::FDC_LATE_D0(4.7), fdc_config_t::FDC_LATE_W(0.4), fdc_config_t::FDC_LATE_TAU(0.), fdc_config_t::FDC_LATE_TAU_EDGE(0.);
double fdc_config_t::FDC_STRIP_YSHIFT_SIGMA(0.), fdc_config_t::FDC_STRIP_YSHIFT_TAILFRAC(0.), fdc_config_t::FDC_STRIP_YSHIFT_TAILSIGMA(0.), fdc_config_t::FDC_STRIP_YSHIFT_VSIGN(1.);
int fdc_config_t::FDC_FORM_KILL(1);
double fdc_config_t::FDC_FORM_KILL_WIREFRAC(0.5);
double fdc_config_t::FDC_REST_ASCALE(-1.);

//-----------
// fdc_config_t  (constructor)
//-----------
fdc_config_t::fdc_config_t(const std::shared_ptr<const JEvent>& event) 
{
	// default values
	FDC_TDRIFT_SIGMA      = 0.0;
 	FDC_CATHODE_SIGMA     = 0.0;
 	FDC_PED_NOISE         = 0.0;
 	FDC_THRESHOLD_FACTOR  = 0.0;
 	FDC_TIME_WINDOW       = 0.0;
 	FDC_THRESH_KEV        = 0.0;

	// load data from CCDB
	cout << "Get FDC/fdc_parms parameters from CCDB..." << endl;
    map<string, double> fdcparms;
     if(DEvent::GetCalib(event, "FDC/fdc_parms", fdcparms)) {
     	jerr << "Problem loading FDC/fdc_parms from CCDB!" << endl;
     } else {
       	FDC_TDRIFT_SIGMA      = fdcparms["FDC_TDRIFT_SIGMA"];
       	FDC_CATHODE_SIGMA     = fdcparms["FDC_CATHODE_SIGMA"];
       	FDC_THRESHOLD_FACTOR  = fdcparms["FDC_THRESHOLD_FACTOR"];
     	//FDC_PED_NOISE         = fdcparms["FDC_PED_NOISE"];  // ???
       	FDC_TIME_WINDOW       = fdcparms["FDC_TIME_WINDOW"];
       	//FDC_HIT_DROP_FRACTION = fdcparms["FDC_HIT_DROP_FRACTION"];   // ???
       	FDC_THRESH_KEV 		  = fdcparms["FDC_THRESH_KEV"]; 
	}

	// scale for the strip peak amplitude written in fdcDigihit (0 = do not write fdcDigihit)
	FDC_ADC_ASCALE = 0.;
	map<string, double> digi_scales;
	if(DEvent::GetCalib(event, "FDC/digi_scales", digi_scales) || digi_scales.find("FDC_ADC_ASCALE") == digi_scales.end())
		jerr << "Problem loading FDC/digi_scales FDC_ADC_ASCALE from CCDB! fdcDigihit peakAmp will not be written." << endl;
	else
		FDC_ADC_ASCALE = digi_scales["FDC_ADC_ASCALE"];
	jout << "FDC strip peakAmp = q / FDC_ADC_ASCALE, FDC_ADC_ASCALE = " << FDC_ADC_ASCALE << endl;
	if (FDC_PEAKAMP_ASCALE > 0)
		jout << "FDC strip peakAmp = q / FDC:PEAKAMP_ASCALE = q / " << FDC_PEAKAMP_ASCALE
		     << " in every run; readout threshold on q / FDC_ADC_ASCALE = q / " << FDC_ADC_ASCALE << endl;

   	// Calculate ped noise level based on position resolution
   	//   FDC_PED_NOISE = -0.004594 + 0.008711*FDC_CATHODE_SIGMA +
   	//                    0.000010*FDC_CATHODE_SIGMA*FDC_CATHODE_SIGMA; //pC
	if (FDC_CATHODE_SIGMA_SET >= 0) FDC_CATHODE_SIGMA = FDC_CATHODE_SIGMA_SET;
   	FDC_PED_NOISE = -0.0938 + 0.0485*FDC_CATHODE_SIGMA;
	jout << "FDC_DRIFT_SMEAR_NS = " << FDC_DRIFT_SMEAR_NS << endl;
	jout << "FDC_GAIN_SCALE = " << FDC_GAIN_SCALE << " x package " << FDC_GAIN_PKG[0] << "/" << FDC_GAIN_PKG[1] << "/" << FDC_GAIN_PKG[2] << "/" << FDC_GAIN_PKG[3] << ", FDC_DOCA_ATTEN = " << FDC_DOCA_ATTEN << ", FDC_GAIN_SIGMA = " << FDC_GAIN_SIGMA << ", FDC_STRIP_THRESHOLD = " << FDC_STRIP_THR_SET << " pC, FDC_WIRE_THRESHOLD_KEV = " << FDC_WIRE_THR_KEV_SET << " (< 0: CCDB)" << endl;
	jout << "FDC_THRESH_KEV = " << FDC_THRESH_KEV << " (anode wire threshold)" << endl;
	jout << "FDC_CATHODE_SIGMA = " << FDC_CATHODE_SIGMA << " um, FDC_PED_NOISE = " << FDC_PED_NOISE << endl;


	// load efficiency correction factors
	for(int package=1; package<=4; package++) {
		vector< vector<double> > new_strip_efficiencies;
		vector< vector<double> > new_wire_efficiencies;

		char ccdb_str[100];
		sprintf(ccdb_str, "/FDC/package%d/strip_mc_efficiency", package);
    	if(DEvent::GetCalib(event, ccdb_str, new_strip_efficiencies)) {
        	stringstream err_ss;
        	err_ss << "Error loading " << ccdb_str << " !";
        	throw JException(err_ss.str());
        }
		sprintf(ccdb_str,"/FDC/package%d/wire_mc_efficiency", package);
    	if(DEvent::GetCalib(event, ccdb_str, new_wire_efficiencies)) {
        	stringstream err_ss;
        	err_ss << "Error loading " << ccdb_str << " !";
        	throw JException(err_ss.str());
        }

		for(int chamber=0; chamber<6; chamber++) {
        	channel_efficiencies.push_back( new_strip_efficiencies[2*chamber+1] );
        	channel_efficiencies.push_back( new_wire_efficiencies[chamber] );
        	channel_efficiencies.push_back( new_strip_efficiencies[2*chamber] );
		}
	}

	// readout thresholds of the cathode strips on raw_amp = q / FDC_ADC_ASCALE, in ADC counts, per strip from
	// /FDC/packageN/strip_thresholds (12 rows, as strip_mc_efficiency); FDC_RAW_AMP_THR_DEFAULT where a table is absent
	for(int package=1; package<=4; package++) {
		vector< vector<double> > new_thresholds;
		char ccdb_str[100];
		sprintf(ccdb_str, "/FDC/package%d/strip_thresholds", package);
		bool have_table = false;
		if (FDC_RAW_AMP_THR < 0) {
			have_table = !DEvent::GetCalib(event, ccdb_str, new_thresholds) && new_thresholds.size() == 12;
			if (have_table)
				jout << "FDC strip raw-amplitude thresholds of package " << package << " from " << ccdb_str << endl;
			else
				jout << "FDC strip raw-amplitude thresholds of package " << package << ": no " << ccdb_str
				     << ", default " << FDC_RAW_AMP_THR_DEFAULT << " ADC counts" << endl;
		}
		for(int chamber=0; chamber<6; chamber++) {
			channel_raw_amp_thresholds.push_back( have_table? new_thresholds[2*chamber+1] : vector<double>() );
			channel_raw_amp_thresholds.push_back( vector<double>() );
			channel_raw_amp_thresholds.push_back( have_table? new_thresholds[2*chamber] : vector<double>() );
		}
	}
	if (FDC_RAW_AMP_THR >= 0)
		jout << "FDC strip raw-amplitude threshold FDC:RAW_AMP_THRESHOLD = " << FDC_RAW_AMP_THR << " ADC counts for every strip" << endl;

	// q4 per-channel table (FDC:Q4_TABLE); every strip, wire and wire plane must be given, else the run is refused
	q4 = !FDC_Q4_TABLE.empty();
	if (q4) {
		for (int i = 0; i < 48; i++) for (int j = 0; j < 192; j++) q4_gain[i][j] = q4_thr[i][j] = -1;
		for (int i = 0; i < 24; i++) { q4_q50[i] = q4_width[i] = -1; for (int j = 0; j < 96; j++) q4_eff[i][j] = -1; }
		std::ifstream tf(FDC_Q4_TABLE.c_str());
		if (!tf) throw JException("FDC:Q4_TABLE " + FDC_Q4_TABLE + " cannot be opened");
		std::string line; int ns = 0, nw = 0, nt = 0;
		while (std::getline(tf, line)) {
			std::istringstream ls(line); std::string k; if (!(ls >> k) || k[0] == '#') continue;
			int a, b; double x, y;
			if (k == "S" && (ls >> a >> b >> x >> y) && a >= 1 && a <= 48 && b >= 1 && b <= 192 && x > 0) { q4_gain[a-1][b-1] = x; q4_thr[a-1][b-1] = y; ns++; }
			else if (k == "W" && (ls >> a >> b >> x) && a >= 1 && a <= 24 && b >= 1 && b <= 96 && x >= 0 && x <= 1) { q4_eff[a-1][b-1] = x; nw++; }
			else if (k == "T" && (ls >> a >> x >> y) && a >= 1 && a <= 24 && y > 0) { q4_q50[a-1] = x; q4_width[a-1] = y; nt++; }
			else throw JException("FDC:Q4_TABLE " + FDC_Q4_TABLE + ": bad line: " + line);
		}
		for (int i = 0; i < 48; i++) for (int j = 0; j < 192; j++) if (q4_gain[i][j] <= 0) throw JException("FDC:Q4_TABLE " + FDC_Q4_TABLE + ": strip missing");
		for (int i = 0; i < 24; i++) { if (q4_width[i] <= 0) throw JException("FDC:Q4_TABLE " + FDC_Q4_TABLE + ": wire turn-on missing");
			for (int j = 0; j < 96; j++) if (q4_eff[i][j] < 0) throw JException("FDC:Q4_TABLE " + FDC_Q4_TABLE + ": wire missing"); }
		double gs = 0, ts = 0; for (int i = 0; i < 48; i++) for (int j = 0; j < 192; j++) { gs += q4_gain[i][j]; ts += q4_thr[i][j]; }
		jout << "FDC q4 table " << FDC_Q4_TABLE << ": " << ns << " strips (mean gain " << gs / 9216 << " ADC/pC, mean threshold " << ts / 9216
		     << " ADC), " << nw << " wires, " << nt << " wire turn-on planes" << jendl;
	}
	// q5 strip time table (FDC:STRIP_TIME_TABLE)
	if (!FDC_STRIP_TIME_TABLE.empty()) {
		std::ifstream sf(FDC_STRIP_TIME_TABLE.c_str());
		if (!sf) throw JException("FDC:STRIP_TIME_TABLE " + FDC_STRIP_TIME_TABLE + " cannot be opened");
		std::string line;
		while (std::getline(sf, line)) {
			if (line.empty() || line[0] == '#') continue;
			if (line[0] == 'Q') {   // quantile form: Q <centre> <q_0 .. q_N>
				std::istringstream ls(line.substr(1)); double ce, v; std::vector<double> q;
				if (!(ls >> ce) || ce <= 0 || (!stt_lnA.empty() && log(ce) <= stt_lnA.back()))
					throw JException("FDC:STRIP_TIME_TABLE " + FDC_STRIP_TIME_TABLE + ": bad line: " + line.substr(0, 60));
				while (ls >> v) q.push_back(std::max(v, -100.));   // the lowest quantile is the histogram edge
				if (q.size() < 11 || (!stt_q.empty() && q.size() != stt_q[0].size()))
					throw JException("FDC:STRIP_TIME_TABLE " + FDC_STRIP_TIME_TABLE + ": bad quantile count: " + line.substr(0, 60));
				for (size_t k = 1; k < q.size(); k++) if (q[k] < q[k-1]) throw JException("FDC:STRIP_TIME_TABLE: quantiles not ordered");
				stt_lnA.push_back(log(ce)); stt_q.push_back(q); stt_shift.push_back(q[q.size() / 2]); stt_width.push_back(0.);
				continue;
			}
			if (!stt_q.empty()) throw JException("FDC:STRIP_TIME_TABLE: mixed table forms");
			std::istringstream ls(line); double lo, hi, ce, sh, w;
			if (!(ls >> lo >> hi >> ce >> sh >> w) || ce <= 0 || w < 0 || (!stt_lnA.empty() && log(ce) <= stt_lnA.back()))
				throw JException("FDC:STRIP_TIME_TABLE " + FDC_STRIP_TIME_TABLE + ": bad line: " + line);
			stt_lnA.push_back(log(ce)); stt_shift.push_back(sh); stt_width.push_back(w);
		}
		if (stt_lnA.empty()) throw JException("FDC:STRIP_TIME_TABLE " + FDC_STRIP_TIME_TABLE + ": no rows");
		if (!q4) throw JException("FDC:STRIP_TIME_TABLE needs FDC:Q4_TABLE (the strip ADC)");
		if (!stt_q.empty())
			jout << "FDC strip time quantile table " << FDC_STRIP_TIME_TABLE << ": " << stt_lnA.size() << " rows x " << stt_q[0].size()
			     << " quantiles, median " << stt_shift.front() << " ns at " << exp(stt_lnA.front()) << " ADC to " << stt_shift.back() << " ns at "
			     << exp(stt_lnA.back()) << " ADC" << jendl;
		else
		jout << "FDC strip time table " << FDC_STRIP_TIME_TABLE << ": " << stt_lnA.size() << " rows, shift " << stt_shift.front() << " ns at "
		     << exp(stt_lnA.front()) << " ADC to " << stt_shift.back() << " ns at " << exp(stt_lnA.back()) << " ADC, width " << stt_width.front()
		     << " to " << stt_width.back() << " ns" << jendl;
	}
	if (FDC_STRIP_T0_PKG[0] != 0 || FDC_STRIP_T0_PKG[1] != 0 || FDC_STRIP_T0_PKG[2] != 0 || FDC_STRIP_T0_PKG[3] != 0) {
		if (!q4) throw JException("FDC:STRIP_T0_PKG1..4 need FDC:Q4_TABLE");
		jout << "FDC strip time residue per package: " << FDC_STRIP_T0_PKG[0] << " " << FDC_STRIP_T0_PKG[1] << " " << FDC_STRIP_T0_PKG[2]
		     << " " << FDC_STRIP_T0_PKG[3] << " ns (subtracted from the strip times)" << jendl;
	}
	if (FDC_REST_ASCALE > 0)
		jout << "FDC:REST_ASCALE = " << FDC_REST_ASCALE << ": strip q = this x peakAmp after the random-trigger merge" << jendl;
	jout << "FDC q7f factorized fit stage: FDC:FIT_SMEAR_NS = " << FDC_FIT_SMEAR_NS << " ns (formation-stage DRIFT_SMEAR_NS = " << FDC_DRIFT_SMEAR_NS << " ns)" << jendl;
	if (FDC_LATE_TAU > 0)
		jout << "FDC q7 late delay: f(d) = " << FDC_LATE_FRAC0 << " + " << FDC_LATE_FRAC_EDGE << " exp((d - " << FDC_LATE_D0 << " mm)/" << FDC_LATE_W
		     << " mm), tau " << FDC_LATE_TAU << " ns, edge tau " << ((FDC_LATE_TAU_EDGE > 0) ? FDC_LATE_TAU_EDGE : FDC_LATE_TAU) << " ns" << jendl;
	if (FDC_STRIP_YSHIFT_SIGMA > 0)
		jout << "FDC q7 along-wire strip shift: sigma " << FDC_STRIP_YSHIFT_SIGMA << " cm, tail fraction " << FDC_STRIP_YSHIFT_TAILFRAC
		     << " sigma " << FDC_STRIP_YSHIFT_TAILSIGMA << " cm, plane-3 sign " << FDC_STRIP_YSHIFT_VSIGN << jendl;
	// q6 formation factor table (FDC:FORM_EFF_TABLE): every (radius, doca) cell must be given
	if (FDC_FORM_EFF_TABLE != "") {
		std::ifstream ff(FDC_FORM_EFF_TABLE.c_str());
		if (!ff) throw JException("FDC:FORM_EFF_TABLE " + FDC_FORM_EFF_TABLE + " cannot be opened");
		for (int i = 0; i < 20; i++) for (int j = 0; j < 25; j++) form_eff[i][j] = -1.;
		std::string line; int nl = 0; double sum = 0., fmin = 1e9;
		while (std::getline(ff, line)) {
			if (line.empty() || line[0] == '#') continue;
			std::istringstream ls(line); std::string tag; int rb, db; double f;
			if (!(ls >> tag >> rb >> db >> f) || tag != "F" || rb < 0 || rb > 19 || db < 0 || db > 24 || f < 0)
				throw JException("FDC:FORM_EFF_TABLE " + FDC_FORM_EFF_TABLE + ": bad line: " + line);
			form_eff[rb][db] = f; nl++; sum += std::min(f, 1.); fmin = std::min(fmin, f);
		}
		for (int i = 0; i < 20; i++) for (int j = 0; j < 25; j++) if (form_eff[i][j] < 0) throw JException("FDC:FORM_EFF_TABLE " + FDC_FORM_EFF_TABLE + ": missing cells");
		if (FDC_FORM_KILL < 1 || FDC_FORM_KILL > 3) throw JException("FDC:FORM_KILL must be 1, 2 or 3");
		if (FDC_FORM_KILL_WIREFRAC < 0 || FDC_FORM_KILL_WIREFRAC > 1) throw JException("FDC:FORM_KILL_WIREFRAC must be in 0-1");
		form = true;
		jout << "FDC q6 formation table " << FDC_FORM_EFF_TABLE << ": " << nl << " cells, mean min(factor,1) " << sum / nl << ", smallest " << fmin
		     << ", FDC:FORM_KILL = " << FDC_FORM_KILL << ", wire fraction " << FDC_FORM_KILL_WIREFRAC << jendl;
	}
	// q6p: 14-parameter formation model (FDC:FORM_EFF_PARAMS), the row of the current run
	if (FDC_FORM_EFF_PARAMS != "") {
		if (FDC_FORM_EFF_TABLE != "") throw JException("FDC:FORM_EFF_PARAMS and FDC:FORM_EFF_TABLE cannot both be given");
		if (FDC_FORM_KILL < 1 || FDC_FORM_KILL > 3) throw JException("FDC:FORM_KILL must be 1, 2 or 3");
		if (FDC_FORM_KILL_WIREFRAC < 0 || FDC_FORM_KILL_WIREFRAC > 1) throw JException("FDC:FORM_KILL_WIREFRAC must be in 0-1");
		std::ifstream pf(FDC_FORM_EFF_PARAMS.c_str());
		if (!pf) throw JException("FDC:FORM_EFF_PARAMS " + FDC_FORM_EFF_PARAMS + " cannot be opened");
		int run = event->GetRunNumber(); std::string line, setname; int nfound = 0;
		while (std::getline(pf, line)) {
			if (line.empty() || line[0] == '#') continue;
			std::istringstream ls(line); std::string name, runs; double v[14];
			if (!(ls >> name >> runs)) throw JException("FDC:FORM_EFF_PARAMS " + FDC_FORM_EFF_PARAMS + ": bad line: " + line);
			for (int i = 0; i < 14; i++) if (!(ls >> v[i])) throw JException("FDC:FORM_EFF_PARAMS " + FDC_FORM_EFF_PARAMS + ": fewer than 14 numbers: " + line);
			std::istringstream rs(runs); std::string tok; bool has = false;
			while (std::getline(rs, tok, ',')) if (!tok.empty() && std::stoi(tok) == run) has = true;
			if (!has) continue;
			nfound++; setname = name;
			for (int i = 0; i < 7; i++) { form_par[0][i] = v[i]; form_par[1][i] = v[7 + i]; }
		}
		if (nfound != 1) throw JException("FDC:FORM_EFF_PARAMS " + FDC_FORM_EFF_PARAMS + ": run " + std::to_string(run) + " found in " + std::to_string(nfound) + " rows (need exactly 1)");
		form = true; form_p = true;
		std::ostringstream os; os.precision(5);
		for (int k = 0; k < 2; k++) { os << (k ? " | mc" : "data"); for (int i = 0; i < 7; i++) os << " " << form_par[k][i]; }
		jout << "FDC q6p formation parameters " << FDC_FORM_EFF_PARAMS << ": run " << run << " -> run set " << setname << ": " << os.str()
		     << "; factor at d = 4.4 mm, r = 6.25 cm: " << form_factor(4.4, 6.25) << ", r = 41.25 cm: " << form_factor(4.4, 41.25)
		     << ", FDC:FORM_KILL = " << FDC_FORM_KILL << ", wire fraction " << FDC_FORM_KILL_WIREFRAC << jendl;
	}
	// q15: per-plane table of the formation factor (FDC:FORM_EFF_TABLE_PLANE), the 24 x 20 x 25 cells of the current run's set
	if (FDC_FORM_EFF_TABLE_PLANE != "") {
		if (!form_p) throw JException("FDC:FORM_EFF_TABLE_PLANE needs FDC:FORM_EFF_PARAMS (the global row, kept for the run-set check and the log)");
		std::ifstream tf(FDC_FORM_EFF_TABLE_PLANE.c_str());
		if (!tf) throw JException("FDC:FORM_EFF_TABLE_PLANE " + FDC_FORM_EFF_TABLE_PLANE + " cannot be opened");
		int run = event->GetRunNumber(); std::string line, setname; int ncell = 0; double sum = 0., fmin = 1e9;
		form_eff_pl.assign(24 * 20 * 25, -1.f);
		while (std::getline(tf, line)) {
			if (line.empty() || line[0] == '#') continue;
			std::istringstream ls(line); std::string name, runs; int pl, rb, db; double f;
			if (!(ls >> name >> runs >> pl >> rb >> db >> f)) throw JException("FDC:FORM_EFF_TABLE_PLANE " + FDC_FORM_EFF_TABLE_PLANE + ": bad line: " + line);
			std::istringstream rs(runs); std::string tok; bool has = false;
			while (std::getline(rs, tok, ',')) if (!tok.empty() && std::stoi(tok) == run) has = true;
			if (!has) continue;
			if (!setname.empty() && name != setname) throw JException("FDC:FORM_EFF_TABLE_PLANE: run " + std::to_string(run) + " found in two run sets");
			setname = name;
			if (pl < 1 || pl > 24 || rb < 0 || rb > 19 || db < 0 || db > 24 || !(f >= 0)) throw JException("FDC:FORM_EFF_TABLE_PLANE: value out of range: " + line);
			float &cell = form_eff_pl[((pl - 1) * 20 + rb) * 25 + db];
			if (cell >= 0) throw JException("FDC:FORM_EFF_TABLE_PLANE: cell given twice: " + line);
			cell = f; ncell++; sum += std::min(f, 1.); fmin = std::min(fmin, f);
		}
		if (ncell != 24 * 20 * 25) throw JException("FDC:FORM_EFF_TABLE_PLANE " + FDC_FORM_EFF_TABLE_PLANE + ": run " + std::to_string(run) + ": " + std::to_string(ncell) + " cells (need 12000)");
		form_tpl = true;
		auto at = [&](int pl, double r, double d) { return form_eff_pl[((pl - 1) * 20 + int(r / 2.5)) * 25 + int(d / 0.2)]; };
		jout << "FDC q15 per-plane formation table " << FDC_FORM_EFF_TABLE_PLANE << ": run " << run << " -> run set " << setname << ": 12000 cells, mean min(factor,1) "
		     << sum / ncell << ", smallest " << fmin << "; factor at d = 4.4 mm, r = 6.25 cm: plane 1 " << at(1, 6.25, 4.4) << ", plane 11 " << at(11, 6.25, 4.4)
		     << ", plane 20 " << at(20, 6.25, 4.4) << jendl;
	}
	// q8ws: per-run-set strip response table (FDC:STRIP_RESPONSE_TABLE), replaces the CCDB strip efficiencies
	if (FDC_STRIP_RESPONSE_TABLE != "") {
		std::ifstream tf(FDC_STRIP_RESPONSE_TABLE.c_str());
		if (!tf) throw JException("FDC:STRIP_RESPONSE_TABLE " + FDC_STRIP_RESPONSE_TABLE + " cannot be opened");
		for (int i = 0; i < 48; i++) for (int j = 0; j < 216; j++) { srt_keep[i][j] = 1.f; srt_gm[i][j] = 1.f; srt_w[i][j] = 0.f; }
		int run = event->GetRunNumber(); std::string line, setname; int nset = 0, ndead = 0, nweak = 0, nkeep = 0; std::set<int> seen;
		while (std::getline(tf, line)) {
			if (line.empty() || line[0] == '#') continue;
			std::istringstream ls(line); std::string name, runs; int cp, key; double keep, gm, w;
			if (!(ls >> name >> runs >> cp >> key >> keep >> gm >> w)) throw JException("FDC:STRIP_RESPONSE_TABLE " + FDC_STRIP_RESPONSE_TABLE + ": bad line: " + line);
			std::istringstream rs(runs); std::string tok; bool has = false;
			while (std::getline(rs, tok, ',')) if (!tok.empty() && std::stoi(tok) == run) has = true;
			if (!has) continue;
			if (!setname.empty() && name != setname) throw JException("FDC:STRIP_RESPONSE_TABLE: run " + std::to_string(run) + " found in two run sets");
			setname = name;
			if (cp == 0 && key == 0) { nset++; continue; }
			if (cp < 1 || cp > 48 || key < 1 || key > 216 || !(keep >= 0 && keep <= 1) || !(gm > 0) || !(w >= 0))
				throw JException("FDC:STRIP_RESPONSE_TABLE: value out of range: " + line);
			if (!seen.insert(cp * 1000 + key).second) throw JException("FDC:STRIP_RESPONSE_TABLE: channel given twice: " + line);
			srt_keep[cp-1][key-1] = keep; srt_gm[cp-1][key-1] = gm; srt_w[cp-1][key-1] = w;
			if (keep == 0) ndead++; else if (gm != 1 || w != 0) nweak++; else nkeep++;
		}
		if (nset != 1) throw JException("FDC:STRIP_RESPONSE_TABLE " + FDC_STRIP_RESPONSE_TABLE + ": run " + std::to_string(run) + " not marked in exactly one run set");
		srt = true;
		jout << "FDC q8ws strip response table " << FDC_STRIP_RESPONSE_TABLE << ": run " << run << " -> run set " << setname << ": " << ndead
		     << " dead, " << nweak << " weak (amplitude model), " << nkeep << " reduced keep; CCDB strip efficiencies not applied" << jendl;
	}

}


//-----------
// SmearEvent
//-----------
double fdc_config_t::form_factor(double d_mm, double r_cm) const
{
	// q6p: min(eff_data / eff_mc, 1) of the 14-parameter model (see FDCSmearer.h)
	double d = std::min(std::max(d_mm, 0.), 5.), r = std::min(std::max(r_cm, 3.75), 46.25), x = (r / 50.) * (r / 50.), e[2];
	for (int k = 0; k < 2; k++) {
		const double *p = form_par[k]; double w = sqrt(p[4] * p[4] + (p[6] * r) * (p[6] * r));
		e[k] = (p[0] - p[1] * x - p[2] * d) / (1. + exp((d - p[3] - p[5] * x) / w));
	}
	if (e[1] <= 1e-6) return 1.;
	return std::min(std::max(e[0] / e[1], 0.), 1.);
}

void FDCSmearer::SmearEvent(hddm_s::HDDM *record)
{
   double t_max = config->TRIGGER_LOOKBACK_TIME + fdc_config->FDC_TIME_WINDOW;
   const uint64_t q7_evno = record->getPhysicsEvent().getEventNo();   // q7f: seed of the fit-stage random stream
   double threshold = fdc_config->FDC_THRESHOLD_FACTOR * fdc_config->FDC_PED_NOISE; // for sparsification
   if (fdc_config->FDC_STRIP_THR_SET >= 0) threshold = fdc_config->FDC_STRIP_THR_SET;
   double wire_thr_kev = (fdc_config->FDC_WIRE_THR_KEV_SET >= 0) ? fdc_config->FDC_WIRE_THR_KEV_SET : fdc_config->FDC_THRESH_KEV;
   double gain_global = fdc_config->FDC_GAIN_SCALE;   // gas gain relative to the simulation: scales the avalanche charge seen on wires and strips

   hddm_s::FdcChamberList chambers = record->getFdcChambers();
   hddm_s::FdcChamberList::iterator iter;
   for (iter = chambers.begin(); iter != chambers.end(); ++iter) {
      int pkg = (iter->getModule() - 1) / 2;   // FDC package 0-3 (3 planes per module, 2 modules per package)
      double gain = gain_global * ((pkg >= 0 && pkg < 4) ? fdc_config->FDC_GAIN_PKG[pkg] : 1.);
      const bool q4 = fdc_config->q4;
      if (q4) gain = 1.;   // q4: the gain is per strip, in the table (ADC per pC)
      // q4: strip ADC summed per track on each cathode of this chamber ([0] plane 1, [1] plane 3), for the wire turn-on
      std::map<int, std::pair<double, double> > q4_qsum;
      // q6: formation factor, per simulated track in this chamber (FDC:FORM_EFF_TABLE, FDC:FORM_KILL)
      std::set<int> kill_wire, kill_strip; std::map<int, std::pair<double, int> > nearest;   // itrack -> (doca cm, nearest wire)
      if (fdc_config->form) {
         hddm_s::FdcAnodeWireList aw0 = iter->getFdcAnodeWires();
         for (auto aw = aw0.begin(); aw != aw0.end(); ++aw) {
            hddm_s::FdcAnodeTruthHitList th = aw->getFdcAnodeTruthHits();
            for (auto at = th.begin(); at != th.end(); ++at) {
               int it = at->getItrack(); if (it < 0) continue;
               auto f = nearest.find(it);
               if (f == nearest.end() || at->getD() < f->second.first) nearest[it] = std::make_pair((double)at->getD(), aw->getWire());
            }
         }
         std::map<int, double> rad; hddm_s::FdcTruthPointList tp = iter->getFdcTruthPoints();
         for (auto p = tp.begin(); p != tp.end(); ++p)
            if (!rad.count(p->getTrack())) rad[p->getTrack()] = sqrt(p->getX() * p->getX() + p->getY() * p->getY());
         for (auto &n : nearest) {
            auto r = rad.find(n.first); if (r == rad.end()) continue;
            int rb = int(r->second / 2.5); if (rb < 0) rb = 0; if (rb > 19) rb = 19;
            int db = int(n.second.first / 0.02); if (db < 0) db = 0; if (db > 24) db = 24;
            double keep = fdc_config->form_p ? fdc_config->form_factor(10. * n.second.first, r->second) : std::min(1., fdc_config->form_eff[rb][db]);
            if (fdc_config->form_tpl) {   // q15: per-plane table replaces the global factor
               int pl = 3 * (iter->getModule() - 1) + iter->getLayer();
               if (pl >= 1 && pl <= 24) keep = std::min(1.f, fdc_config->form_eff_pl[((pl - 1) * 20 + rb) * 25 + db]);
            }
            if (gDRandom.Rndm() >= keep) {
               int mode = fdc_config_t::FDC_FORM_KILL; if (mode == 3) mode = (gDRandom.Rndm() < fdc_config_t::FDC_FORM_KILL_WIREFRAC) ? 1 : 2;
               if (mode == 1) kill_wire.insert(n.first); else kill_strip.insert(n.first);
            }
         }
      }

      // drift-time fluctuation common to the wire hit and the strip hits induced by the same track in this chamber
      // (the strips see the charge induced by the wire avalanche, so the drift delay is the same for both); one shift per itrack
      std::map<int, double> drift_shift_ns;
      // q7: the track's doca to its nearest wire in this chamber (cm), from the anode truth hits, for the late delay
      std::map<int, double> q7_dmin;
      if (fdc_config_t::FDC_LATE_TAU > 0) {
         hddm_s::FdcAnodeWireList aw7 = iter->getFdcAnodeWires();
         for (auto aw = aw7.begin(); aw != aw7.end(); ++aw) {
            hddm_s::FdcAnodeTruthHitList th = aw->getFdcAnodeTruthHits();
            for (auto at = th.begin(); at != th.end(); ++at) {
               auto f = q7_dmin.find(at->getItrack());
               if (f == q7_dmin.end() || at->getD() < f->second) q7_dmin[at->getItrack()] = at->getD();
            }
         }
      }
      auto drift_shift = [&](int itrack) {   // q6 formation-stage drift smear (FDC:DRIFT_SMEAR_NS), exactly as in q6: applied before the windows
         if (!config->SMEAR_HITS || fdc_config->FDC_DRIFT_SMEAR_NS <= 0) return 0.;
         auto it = drift_shift_ns.find(itrack);
         if (it == drift_shift_ns.end())
            it = drift_shift_ns.emplace(itrack, gDRandom.SampleGaussian(fdc_config->FDC_DRIFT_SMEAR_NS)).first;
         return it->second;
      };
      // q7f (2026-11-28, factorized q7): fit-stage knobs act only on hits whose formation is already decided. Own random stream per event and
      // chamber (so every q6 draw, and therefore which hits form, is unchanged); the fit-stage time shift of a track in this chamber (extra drift
      // smear FDC:FIT_SMEAR_NS + late delay) is common to its wire and strips and is drawn conditioned on none of its formed hits crossing a
      // time window (rejection sampling); the along-wire strip shift changes the recorded strip charges only, thresholds and the wire turn-on use
      // the unshifted charges.
      std::mt19937_64 rng7(0x9E3779B97F4A7C15ULL ^ (q7_evno * 1000003ULL + 97ULL * (uint64_t)iter->getModule() + (uint64_t)iter->getLayer()));
      std::uniform_real_distribution<double> u7(0., 1.); std::normal_distribution<double> n7(0., 1.);
      const bool q7shift = config->SMEAR_HITS && (fdc_config_t::FDC_FIT_SMEAR_NS > 0 || fdc_config_t::FDC_LATE_TAU > 0);
      auto fit_shift_draw = [&](int itrack) {
         double sh = (fdc_config_t::FDC_FIT_SMEAR_NS > 0) ? fdc_config_t::FDC_FIT_SMEAR_NS * n7(rng7) : 0.;
         if (fdc_config_t::FDC_LATE_TAU > 0) {
            auto dm = q7_dmin.find(itrack);
            if (dm != q7_dmin.end()) {
               double d = std::min(10. * dm->second, fdc_config_t::FDC_LATE_D0);
               double fe = fdc_config_t::FDC_LATE_FRAC_EDGE * exp((d - fdc_config_t::FDC_LATE_D0) / fdc_config_t::FDC_LATE_W);
               double te = (fdc_config_t::FDC_LATE_TAU_EDGE > 0) ? fdc_config_t::FDC_LATE_TAU_EDGE : fdc_config_t::FDC_LATE_TAU;
               double u = u7(rng7);
               if (u < fdc_config_t::FDC_LATE_FRAC0) sh += -fdc_config_t::FDC_LATE_TAU * log(1. - u7(rng7));
               else if (u < fdc_config_t::FDC_LATE_FRAC0 + fe) sh += -te * log(1. - u7(rng7));
            }
         }
         return sh;
      };
      struct q7_ps { hddm_s::FdcCathodeStripList::iterator s; double q, t, amp; bool dig; int it; };   // formed strip hit, recorded charge, unshifted time
      struct q7_pw { hddm_s::FdcAnodeWireList::iterator w; double t, dE; int it; };                    // formed wire hit, unshifted time
      std::vector<q7_ps> q7_pend_s; std::vector<q7_pw> q7_pend_w;

      // signal attenuation vs the track's doca to its wire in this chamber (charge lost at the cell edge), per itrack, from the anode truth hits
      std::map<int, double> atten;
      auto atten_of_doca = [&](double d) { return std::max(0.05, 1. - fdc_config->FDC_DOCA_ATTEN * d * d); };
      if (fdc_config->FDC_DOCA_ATTEN > 0) {
         hddm_s::FdcAnodeWireList awires = iter->getFdcAnodeWires();
         for (auto aw = awires.begin(); aw != awires.end(); ++aw) {
            hddm_s::FdcAnodeTruthHitList ath = aw->getFdcAnodeTruthHits();
            for (auto at = ath.begin(); at != ath.end(); ++at) {
               double a = atten_of_doca(at->getD());
               auto it = atten.find(at->getItrack());
               if (it == atten.end() || a > it->second) atten[at->getItrack()] = a;   // the wire with the closest approach
            }
         }
      }
      auto atten_of_track = [&](int itrack) { auto it = atten.find(itrack); return (it == atten.end()) ? 1. : it->second; };
      // avalanche gain fluctuation, one factor per track in this chamber (the strips see the charge induced by the same wire avalanche)
      std::map<int, double> fluct;
      auto fluct_of_track = [&](int itrack) {
         if (fdc_config->FDC_GAIN_SIGMA <= 0) return 1.;
         auto it = fluct.find(itrack);
         if (it == fluct.end()) {
            double s = fdc_config->FDC_GAIN_SIGMA;
            it = fluct.emplace(itrack, exp(gDRandom.SampleGaussian(s) - 0.5 * s * s)).first;
         }
         return it->second;
      };

      // q7: along-wire strip shift, one dy per track in this chamber, applied by moving charge between neighbouring strips of the track
      std::map<std::tuple<int, int, int>, double> q7_qraw, q7_scale;   // (plane, strip, itrack) -> truth charge, charge scale factor
      if (fdc_config_t::FDC_STRIP_YSHIFT_SIGMA > 0 && config->SMEAR_HITS) {
         hddm_s::FdcCathodeStripList st7 = iter->getFdcCathodeStrips();
         for (auto s7 = st7.begin(); s7 != st7.end(); ++s7) {
            hddm_s::FdcCathodeTruthHitList th7 = s7->getFdcCathodeTruthHits();
            for (auto t7 = th7.begin(); t7 != th7.end(); ++t7) q7_qraw[std::make_tuple(s7->getPlane(), s7->getStrip(), t7->getItrack())] += t7->getQ();
         }
         std::map<int, double> dy;
         for (auto &e : q7_qraw) {
            int pl = std::get<0>(e.first), s = std::get<1>(e.first), it = std::get<2>(e.first);
            if (!dy.count(it)) {
               bool tail = fdc_config_t::FDC_STRIP_YSHIFT_TAILFRAC > 0 && u7(rng7) < fdc_config_t::FDC_STRIP_YSHIFT_TAILFRAC;
               dy[it] = (tail ? fdc_config_t::FDC_STRIP_YSHIFT_TAILSIGMA : fdc_config_t::FDC_STRIP_YSHIFT_SIGMA) * n7(rng7);
            }
            double delta = (pl == 3 ? fdc_config_t::FDC_STRIP_YSHIFT_VSIGN : 1.) * 0.966 * dy[it] / 0.5;
            // neighbour charge; second halves of split strips are numbered 1085-1108, so the full strips 84 and 109
            // border both halves of the split region
            auto qat = [&](int sn) { auto f = q7_qraw.find(std::make_tuple(pl, sn, it)); return f == q7_qraw.end() ? 0. : f->second; };
            auto qn = [&](int ds) {
               int sn = s + ds;
               if (sn == 1084) sn = 84;
               else if (sn == 1109) sn = 109;
               double q = qat(sn);
               if ((s == 84 && ds == 1) || (s == 109 && ds == -1)) q += qat(sn + 1000);
               return q;
            };
            double q0 = e.second, q1 = std::max(0., q0 - delta * (qn(1) - qn(-1)) / 2.);
            q7_scale[e.first] = (q0 > 0) ? q1 / q0 : 1.;
         }
      }
      auto q7_sc = [&](int pl, int s, int it) { auto f = q7_scale.find(std::make_tuple(pl, s, it)); return f == q7_scale.end() ? 1. : f->second; };

      // Add pedestal noise to strip charge data
      hddm_s::FdcCathodeStripList strips = iter->getFdcCathodeStrips();
      hddm_s::FdcCathodeStripList::iterator siter;
      for (siter = strips.begin(); siter != strips.end(); ++siter) {
          // If a fdcCathodeHit already exists delete it
          siter->deleteFdcCathodeHits();
          hddm_s::FdcCathodeTruthHitList thits = 
                                         siter->getFdcCathodeTruthHits();
          hddm_s::FdcCathodeTruthHitList::iterator titer;
          for (titer = thits.begin(); titer != thits.end(); ++titer) {
            // correct simulation efficiencies 
            // q8ws: the measured strip response replaces the CCDB strip efficiency
            int srt_cp = -1, srt_k = -1;
            if (fdc_config->srt) {
               srt_cp = fdc_config_t::q4_cplane(siter->getModule(), siter->getLayer(), siter->getPlane()) - 1;
               int s_ = siter->getStrip(); srt_k = (s_ > 1000) ? s_ - 1000 + 108 - 1 : s_ - 1;
               if (srt_cp < 0 || srt_cp > 47 || srt_k < 0 || srt_k > 215) continue;
               if (fdc_config->srt_keep[srt_cp][srt_k] < 1.f && !gDRandom.DecideToAcceptHit(fdc_config->srt_keep[srt_cp][srt_k]))
                  continue;
            }
            else if (config->APPLY_EFFICIENCY_CORRECTIONS
                  && !gDRandom.DecideToAcceptHit(fdc_config->GetEfficiencyCorrectionFactor(siter)))
              	continue;
          
            double qsig = titer->getQ() * gain * atten_of_track(titer->getItrack()) * fluct_of_track(titer->getItrack());
            if (fdc_config->srt && (fdc_config->srt_gm[srt_cp][srt_k] != 1.f || fdc_config->srt_w[srt_cp][srt_k] > 0.f))
               qsig *= fdc_config->srt_gm[srt_cp][srt_k] * exp(fdc_config->srt_w[srt_cp][srt_k] * gDRandom.SampleGaussian(1.));
            double dq7 = qsig * (q7_sc(siter->getPlane(), siter->getStrip(), titer->getItrack()) - 1.);   // q7f: strip-shift change, recorded only
            double q = qsig;
            double t = titer->getT() + drift_shift(titer->getItrack());
          	if(config->SMEAR_HITS) {
             	q += gDRandom.SampleGaussian(fdc_config->FDC_PED_NOISE);
             	t += gDRandom.SampleGaussian(fdc_config->FDC_TDRIFT_SIGMA)*1.0e9;
			}
            if (q4) {
               // q4: strip ADC = gain x q, readout threshold per strip, both from the table
               int cp = fdc_config_t::q4_cplane(siter->getModule(), siter->getLayer(), siter->getPlane());
               int s = siter->getStrip(); if (s > 1000) s -= 1000;
               if (cp < 1 || cp > 48 || s < 1 || s > 192) continue;
               double adc = fdc_config->q4_gain[cp-1][s-1] * q;
               if (config->SMEAR_HITS && !fdc_config->stt_lnA.empty()) {
                  // q5: strip time walk and spread vs strip amplitude, measured from data (FDC:STRIP_TIME_TABLE)
                  if (!fdc_config->stt_q.empty()) t += fdc_config->StripTimeDraw(adc, gDRandom.Rndm());
                  else { double sh, w; fdc_config->StripTime(adc, sh, w); t += sh + gDRandom.SampleGaussian(w); }
               }
               t -= fdc_config_t::FDC_STRIP_T0_PKG[(cp - 1) / 12];   // q5 item 5: strip time residue of the data REST, per package
               if (adc < fdc_config->q4_thr[cp-1][s-1] || t <= config->TRIGGER_LOOKBACK_TIME || t >= t_max)
                  continue;
               if (kill_strip.count(titer->getItrack())) {   // q6: strip hit dropped, its charge still counts for the wire turn-on
                  auto &qk = q4_qsum[titer->getItrack()];
                  if (siter->getPlane() == 3) qk.second += adc; else qk.first += adc;
                  continue;
               }
               q7_pend_s.push_back({siter, q + dq7, t, fdc_config->q4_gain[cp-1][s-1] * (q + dq7), true, titer->getItrack()});   // q7f: written after the shift draw
               auto &qs = q4_qsum[titer->getItrack()];
               if (siter->getPlane() == 3) qs.second += adc; else qs.first += adc;
               continue;
            }
            // readout threshold on the raw amplitude raw_amp = q / FDC_ADC_ASCALE, in ADC counts
            if (fdc_config->FDC_ADC_ASCALE > 0
                  && q / fdc_config->FDC_ADC_ASCALE < fdc_config->GetRawAmpThreshold(siter))
               continue;
            if (kill_strip.count(titer->getItrack())) continue;   // q6
            if (q > threshold && t > config->TRIGGER_LOOKBACK_TIME && t < t_max) {
               // strip peak amplitude on the data scale, read by DEventSourceHDDM as DFDCHit::pulse_height (q7f: written after the shift draw)
               double qr = q + dq7;
               q7_pend_s.push_back({siter, qr, t, (fdc_config->FDC_ADC_ASCALE > 0) ? qr / ((fdc_config->FDC_PEAKAMP_ASCALE > 0)? fdc_config->FDC_PEAKAMP_ASCALE
                                                                                : fdc_config->FDC_ADC_ASCALE) : 0., fdc_config->FDC_ADC_ASCALE > 0, titer->getItrack()});
            }
         }

         if (config->DROP_TRUTH_HITS)
            siter->deleteFdcCathodeTruthHits();
      }

      // Add drift time varation to the anode data 
      hddm_s::FdcAnodeWireList wires = iter->getFdcAnodeWires();
      hddm_s::FdcAnodeWireList::iterator witer;
      for (witer = wires.begin(); witer != wires.end(); ++witer) {
         // If a fdcAnodeHit exists already delete it
         witer->deleteFdcAnodeHits();
         hddm_s::FdcAnodeTruthHitList thits = witer->getFdcAnodeTruthHits();
         hddm_s::FdcAnodeTruthHitList::iterator titer;
         for (titer = thits.begin(); titer != thits.end(); ++titer) {
            if (kill_wire.count(titer->getItrack()) && nearest[titer->getItrack()].second == witer->getWire()) continue;   // q6
            // anode discriminator threshold, applied to the energy deposited on the wire
            // (dE in GeV, summed by hdgeant4 over the track segments it combined into this hit)
            double att = (fdc_config->FDC_DOCA_ATTEN > 0) ? atten_of_doca(titer->getD()) : 1.;
            if (q4) {
               // q4: plateau efficiency of the wire x turn-on of its plane vs Qw of this track in this chamber
               int L = 3 * (witer->getModule() - 1) + witer->getLayer(), w = witer->getWire();
               if (L < 1 || L > 24 || w < 1 || w > 96) continue;
               auto it = q4_qsum.find(titer->getItrack());
               double qw = (it == q4_qsum.end()) ? 0. : 0.5 * (it->second.first + it->second.second);
               if (!gDRandom.DecideToAcceptHit(fdc_config->q4_eff[L-1][w-1] * fdc_config->Q4TurnOn(L, qw)))
                  continue;
            }
            else if (titer->getDE() * gain * att * fluct_of_track(titer->getItrack()) * 1e6 < wire_thr_kev)
               continue;
             // correct simulation efficiencies 
		     if (config->APPLY_EFFICIENCY_CORRECTIONS
             		&& !gDRandom.DecideToAcceptHit(fdc_config->GetEfficiencyCorrectionFactor(witer)))
             		continue;

            double t = titer->getT() + drift_shift(titer->getItrack());
          	if(config->SMEAR_HITS) {
               t += gDRandom.SampleGaussian(fdc_config->FDC_TDRIFT_SIGMA)*1.0e9;
            }
            if (t > config->TRIGGER_LOOKBACK_TIME && t < t_max)
               q7_pend_w.push_back({witer, t, titer->getDE(), titer->getItrack()});   // q7f: written after the shift draw
         }

         if (config->DROP_TRUTH_HITS)
            witer->deleteFdcAnodeTruthHits();
      }
      // q7f: fit-stage shift per track, conditioned on no formed hit of the track crossing a window, then the formed hits are written
      std::map<int, std::pair<double, double> > q7_tr;   // itrack -> (earliest, latest) unshifted time of its formed hits in this chamber
      auto q7_span = [&](int it, double t) { auto f = q7_tr.find(it); if (f == q7_tr.end()) q7_tr[it] = std::make_pair(t, t);
                                             else { f->second.first = std::min(f->second.first, t); f->second.second = std::max(f->second.second, t); } };
      for (auto &h : q7_pend_s) q7_span(h.it, h.t);
      for (auto &h : q7_pend_w) q7_span(h.it, h.t);
      std::map<int, double> q7_sh;
      for (auto &tr : q7_tr) {
         double sh = 0.;
         if (q7shift) {
            double lo = config->TRIGGER_LOOKBACK_TIME - tr.second.first, hi = t_max - tr.second.second;   // allowed: lo < sh < hi
            int k = 0;
            for (; k < 1000; k++) { sh = fit_shift_draw(tr.first); if (sh > lo && sh < hi) break; }
            if (k == 1000) sh = 0.;
         }
         q7_sh[tr.first] = sh;
      }
      for (auto &h : q7_pend_s) {
         hddm_s::FdcCathodeHitList hits = h.s->addFdcCathodeHits();
         hits().setQ(h.q);
         hits().setT(h.t + q7_sh[h.it]);
         if (h.dig) { hddm_s::FdcDigihitList digihit = hits().addFdcDigihits(); digihit().setPeakAmp(h.amp); }
      }
      for (auto &h : q7_pend_w) {
         hddm_s::FdcAnodeHitList hits = h.w->addFdcAnodeHits();
         hits().setT(h.t + q7_sh[h.it]);
         hits().setDE(h.dE);
      }
      if (config->DROP_TRUTH_HITS)
         iter->deleteFdcTruthPoints();
   }
}

//-----------
// SetRestQ (q4): strip q = FDC:REST_ASCALE x peakAmp for every FDC strip hit with an amplitude, after the random-trigger merge
//-----------
void FDCSmearer::SetRestQ(hddm_s::HDDM *record)
{
   if (fdc_config_t::FDC_REST_ASCALE <= 0) return;
   hddm_s::FdcCathodeHitList hits = record->getFdcCathodeHits();
   for (auto h = hits.begin(); h != hits.end(); ++h)
      if (h->getFdcDigihits().size() > 0)
         h->setQ(fdc_config_t::FDC_REST_ASCALE * h->getFdcDigihit().getPeakAmp());
}

