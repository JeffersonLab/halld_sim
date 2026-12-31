// Smearing class for forward drift chamber (FDC)

#ifndef _FDCSMEARER_H_
#define _FDCSMEARER_H_

#include "Smearer.h"


class fdc_config_t 
{
  public:
	fdc_config_t(const std::shared_ptr<const JEvent>& event);

	double FDC_TDRIFT_SIGMA;
	double FDC_CATHODE_SIGMA;
	double FDC_PED_NOISE;         // in pC calculated in above
	double FDC_THRESHOLD_FACTOR;  // number of pedestal sigmas for determining sparcification threshold
	//double FDC_HIT_DROP_FRACTION = 0.0; // 1000.0E-9
	double FDC_TIME_WINDOW;
	double FDC_THRESH_KEV;        // fdc anode discriminator threshold
	double FDC_ADC_ASCALE;        // /FDC/digi_scales FDC_ADC_ASCALE; strip peakAmp = q / FDC_ADC_ASCALE, as in data (DFDCHit_factory: q = a_scale * pulse_height)

    static double FDC_DRIFT_SMEAR_NS;        // FDC:DRIFT_SMEAR_NS, Gaussian drift-time smear (ns) common to the wire and strip hits of one track in one chamber (0 = off)
    static double FDC_FIT_SMEAR_NS;          // q7f FDC:FIT_SMEAR_NS: extra Gaussian drift-time smear (ns), fit stage: drawn after formation, never moves a hit across a time window (0 = off)
    static double FDC_CATHODE_SIGMA_SET;     // FDC:CATHODE_SIGMA, override of FDC_CATHODE_SIGMA in microns (< 0 = use CCDB)
    static double FDC_GAIN_SCALE;            // FDC:GAIN_SCALE, gas-gain factor applied to the strip charge q and the wire dE before the thresholds (1 = off)
    static double FDC_GAIN_PKG[4];           // FDC:GAIN_PKG1..4, extra gain factor per FDC package (modules 1-2, 3-4, 5-6, 7-8), times FDC_GAIN_SCALE (1 = off)
    static double FDC_STRIP_THR_SET;         // FDC:STRIP_THRESHOLD, strip charge threshold in pC (< 0 = FDC_THRESHOLD_FACTOR * FDC_PED_NOISE from CCDB)
    static double FDC_GAIN_SIGMA;            // FDC:GAIN_SIGMA s, avalanche gain fluctuation: one log-normal factor exp(s G - s^2/2) per chamber and track, shared by its wire hit and the strips it induces (0 = off)
    static double FDC_DOCA_ATTEN;            // FDC:DOCA_ATTEN a, signal (wire dE and the track's strip q in the chamber) scaled by max(0.05, 1 - a doca^2), doca in cm (0 = off)
    static double FDC_WIRE_THR_KEV_SET;      // FDC:WIRE_THRESHOLD_KEV, anode threshold on the gain-scaled wire dE in keV (< 0 = FDC_THRESH_KEV from CCDB)
    static double FDC_RAW_AMP_THR;        // FDC:RAW_AMP_THRESHOLD in ADC counts; < 0 (default): per strip from CCDB /FDC/packageN/strip_thresholds,
                                          // FDC_RAW_AMP_THR_DEFAULT where a table is absent; >= 0: this value for every strip (0: no cut)
    static const double FDC_RAW_AMP_THR_DEFAULT;
    static double FDC_PEAKAMP_ASCALE;     // FDC:PEAKAMP_ASCALE; > 0: strip peakAmp = q / this, the same in every run (the readout threshold
                                          // stays on q / FDC_ADC_ASCALE of the run); <= 0 (default): peakAmp = q / FDC_ADC_ASCALE

	// q4 (rho0study-10-2026, 2026-11-20): per-channel FDC response measured from raw hits only (fdccal plugin, BOR record).
	// FDC:Q4_TABLE = path of a text table for the run; empty (default) = off. Lines (# = comment):
	//   S <cp> <strip> <gain> <thr>  cathode plane cp = 2*(gLayer-1) + 1 (plane 1) or + 2 (plane 3), strip 1-192: strip ADC = gain x q (pC),
	//                                readout threshold thr in ADC counts (hit dropped if ADC < thr)
	//   W <L> <wire> <eff>           wire plane L = gLayer 1-24, wire 1-96: efficiency on the charge plateau
	//   T <L> <q50> <width>          wire plane L: turn-on 1/(1 + exp(-(Qw - q50)/width)) vs Qw = (Q_U + Q_V)/2, the mean of the strip ADC
	//                                sums the same track induces on the two cathodes of the chamber (as Qw of the fdccal plugin)
	// With the table: strip ADC (fdcDigihit peakAmp) = gain x q, the readout threshold per strip, the wire hit kept with probability
	// eff x turn-on(Qw); FDC:GAIN_SCALE, GAIN_PKG, RAW_AMP_THRESHOLD, PEAKAMP_ASCALE and the wire keV threshold are not used.
	static std::string FDC_Q4_TABLE;
	// FDC:REST_ASCALE a > 0: after the random-trigger merge, every FDC strip hit gets q = a x peakAmp (MC and random hits alike), so that q
	// is on the scale of the data REST the simulation is compared with (a = /FDC/digi_scales of that REST); <= 0 (default) = off
	static double FDC_REST_ASCALE;
	// q5 (rho0study-10-2026, 2026-11-23): FDC:STRIP_TIME_TABLE = path of a text table of the strip time vs strip amplitude, measured from
	// data (wire t - strip t of isolated cluster pairs, relative to the strips above 800 ADC); empty (default) = off. Lines (# = comment):
	//   <lo> <hi> <centre> <shift> <width>   ADC, ADC, ADC, ns, ns
	// In q4 mode every strip hit gets t += shift(A) + Gaussian(width(A)), A = its ADC, interpolated linearly in ln A between the bin centres
	// and constant beyond the first and last centre, before the readout time window is applied.
	static std::string FDC_STRIP_TIME_TABLE;
	// q5 item 5 (2026-11-23): FDC:STRIP_T0_PKG1..4 (ns, default 0): calibration residue of the strip times of the data REST the simulation is
	// compared with, per package: subtracted from every strip time in q4 mode (data strips come earlier relative to the wire by this much)
	static double FDC_STRIP_T0_PKG[4];
	// q6 (rho0study-10-2026, 2026-11-27): FDC:FORM_EFF_TABLE = text table of the pseudo-point formation factor eff_data/eff_MC(doca, radius)
	// of the run set, lines "F <rbin> <dbin> <factor>", rbin 0-19 = radius in 2.5 cm bins, dbin 0-24 = doca in 0.2 mm bins (# = comment);
	// empty (default) = off. Each simulated track's crossing of a chamber (doca of its nearest wire from the anode truth hits, radius from its
	// truth point in the chamber; tracks without a truth point there are left alone) is removed with probability 1 - min(factor, 1), by
	// FDC:FORM_KILL = 1: dropping the track's hit on that nearest wire, 2: dropping the track's strip hits in the chamber (their charge
	// still counts for the wire turn-on), 3: one of the two at random, the wire with probability FDC:FORM_KILL_WIREFRAC (default 0.5).
	// q6p (2026-11-28): FDC:FORM_EFF_PARAMS = text table of the 14-parameter formation model (rho0study-10-2026 tables/fdc_formation_eff_14par.txt):
	// lines "<run set> <run,run,...> a0 a1 b d50 w0 c kappa (data) a0 a1 b d50 w0 c kappa (mc)" (# = comment); the row whose run list holds the
	// current run is used (no row = error). eff(d, r) = (a0 - a1 x - b d)/(1 + exp((d - d50 - c x)/w)), x = (r/50 cm)^2, w = sqrt(w0^2 + (kappa r)^2),
	// d = doca in mm (clamped to 0-5), r in cm (clamped to 3.75-46.25); the crossing is kept with probability min(eff_data/eff_mc, 1), removed as for
	// FDC:FORM_EFF_TABLE (FDC:FORM_KILL, FDC:FORM_KILL_WIREFRAC). Exclusive with FDC:FORM_EFF_TABLE.
	static std::string FDC_FORM_EFF_PARAMS;
	// q15 (rho0study-10-2026, 2026-12-30): FDC:FORM_EFF_TABLE_PLANE = per-plane TABLE of the formation factor min(eff_data/eff_mc, 1),
	// lines "<run set> <run,run,...> <plane 1-24> <rbin 0-19> <dbin 0-24> <factor>" (# = comment), rbin = radius in 2.5 cm bins, dbin = doca in
	// 0.2 mm bins, as FDC:FORM_EFF_TABLE; all 24 x 20 x 25 cells of the current run's set must be given (the run must be in exactly one set).
	// Needs FDC:FORM_EFF_PARAMS (kept for the run-set check and the log); replaces its factor plane by plane and cell by cell. plane = 3 (module - 1) + layer.
	static std::string FDC_FORM_EFF_TABLE_PLANE;
	std::vector<float> form_eff_pl;   // [plane 0-23][rbin 0-19][dbin 0-24]
	bool form_tpl = false;
	// q8ws (rho0study-10-2026, 2026-12-30): FDC:STRIP_RESPONSE_TABLE = per-run-set strip response measured in data, REPLACING the CCDB
	// strip_mc_efficiency for strips (wires keep the CCDB table). Lines "<run set> <run,run,...> <cathode plane 1-48> <key 1-216> <keep> <gm> <w>"
	// (# = comment); cathode plane = q4_cplane(module, layer, plane); key = strip, + 108 for the second half of a split strip (hddm strip + 1000);
	// each simulated strip hit is kept with probability <keep>, and its charge is multiplied by g with ln g ~ Gauss(ln gm, w) (before the pedestal
	// noise and the threshold). Strips not listed: keep 1, g 1. Lines "<set> <runs> 0 0 1 1 0" mark a run set; the run must be in exactly one set.
	static std::string FDC_STRIP_RESPONSE_TABLE;
	bool srt = false;
	float srt_keep[48][216], srt_gm[48][216], srt_w[48][216];
	// q7 (2026-11-28): fit-stage hit properties. (1) late avalanche: with probability f(d) = FDC:LATE_FRAC0 + FDC:LATE_FRAC_EDGE exp((min(d, D0) - D0)/W)
	// (d = the track's doca to its nearest wire in the chamber, mm; D0 = FDC:LATE_D0, W = FDC:LATE_W, mm) the track's common drift shift in the chamber
	// (wire and strips alike) gets an extra delay drawn from Exp(FDC:LATE_TAU ns); off when LATE_TAU <= 0. (2) along-wire strip shift: one shift dy per
	// track per chamber, Gaussian FDC:STRIP_YSHIFT_SIGMA (cm), with probability FDC:STRIP_YSHIFT_TAILFRAC Gaussian FDC:STRIP_YSHIFT_TAILSIGMA instead;
	// applied to the track's strip charges by q_i -> q_i - delta (q_i+1 - q_i-1)/2, delta = +-0.966 dy / 0.5 cm (opposite in the two views, so the
	// strip x is unchanged and y moves by dy); off when STRIP_YSHIFT_SIGMA <= 0.
	static double FDC_LATE_FRAC0, FDC_LATE_FRAC_EDGE, FDC_LATE_D0, FDC_LATE_W, FDC_LATE_TAU;
	// FDC:LATE_TAU_EDGE (ns, default 0 = same as LATE_TAU): delay scale of the edge component (probability FRAC_EDGE exp(...)); the bulk component
	// (probability FRAC0) keeps LATE_TAU. Added 2026-11-28 after set B (the edge delays did not reach past the 170-190 ns acceptance cliff).
	static double FDC_LATE_TAU_EDGE;
	static double FDC_STRIP_YSHIFT_SIGMA, FDC_STRIP_YSHIFT_TAILFRAC, FDC_STRIP_YSHIFT_TAILSIGMA;
	// FDC:STRIP_YSHIFT_VSIGN (default +1): relative sign of the strip-number shift in cathode plane 3 vs plane 1. +1 moves the strip position along the
	// wire (y); -1 moves it across (x), as found in the 2026-11-28 test (mdx width 172 -> 266 um, along pull almost unchanged).
	static double FDC_STRIP_YSHIFT_VSIGN;
	double form_par[2][7];
	bool form_p = false;
	double form_factor(double d_mm, double r_cm) const;
	static std::string FDC_FORM_EFF_TABLE;
	static int FDC_FORM_KILL;
	static double FDC_FORM_KILL_WIREFRAC;
	double form_eff[20][25];
	bool form = false;
	std::vector<double> stt_lnA, stt_shift, stt_width;
	// quantile form of the table (lines "Q <centre ADC> <q_0 .. q_N>" at p = i/N): the strip time added is drawn from the data's distribution
	// by inverse CDF, the quantiles interpolated linearly in ln A between the bin centres (2026-11-23, to give the data's non-Gaussian tails)
	std::vector<std::vector<double> > stt_q;
	double StripTimeDraw(double adc, double u) const {
		double x = log(adc > 1. ? adc : 1.); size_t n = stt_lnA.size(); size_t i = 0; double f = 0.;
		if (x <= stt_lnA[0]) { i = 0; f = 0.; } else if (x >= stt_lnA[n-1]) { i = n - 2; f = 1.; }
		else { i = 1; while (stt_lnA[i] < x) i++; i--; f = (x - stt_lnA[i]) / (stt_lnA[i+1] - stt_lnA[i]); }
		if (n == 1) { i = 0; f = 0.; }
		auto qd = [&](const std::vector<double> &q) { size_t m = q.size() - 1; double y = u * m; size_t k = (size_t)y; if (k >= m) k = m - 1;
			double g = y - k; return q[k] + g * (q[k+1] - q[k]); };
		double a = qd(stt_q[i]); return (n == 1 || f == 0.) ? a : (1. - f) * a + f * qd(stt_q[i+1]); }
	void StripTime(double adc, double &shift, double &width) const {
		double x = log(adc > 1. ? adc : 1.); size_t n = stt_lnA.size();
		if (x <= stt_lnA[0]) { shift = stt_shift[0]; width = stt_width[0]; return; }
		if (x >= stt_lnA[n-1]) { shift = stt_shift[n-1]; width = stt_width[n-1]; return; }
		size_t i = 1; while (stt_lnA[i] < x) i++;
		double f = (x - stt_lnA[i-1]) / (stt_lnA[i] - stt_lnA[i-1]);
		shift = stt_shift[i-1] + f * (stt_shift[i] - stt_shift[i-1]); width = stt_width[i-1] + f * (stt_width[i] - stt_width[i-1]); }
	bool q4;
	double q4_gain[48][192], q4_thr[48][192], q4_eff[24][96], q4_q50[24], q4_width[24];
	static int q4_cplane(int module, int layer, int plane) { return 2 * (3 * (module - 1) + layer - 1) + ((plane == 3)? 2 : 1); }
	double Q4TurnOn(int L, double qw) const { return 1. / (1. + exp(-(qw - q4_q50[L-1]) / q4_width[L-1])); }

	vector< vector<double > > channel_efficiencies;
	vector< vector<double > > channel_raw_amp_thresholds;   // same row order as channel_efficiencies; empty rows for the anode wires
	
	double GetEfficiencyCorrectionFactor(hddm_s::FdcCathodeStripList::iterator &siter) {
		// cathode strips
		int gPlane = 9*(siter->getModule()-1) + 3*(siter->getLayer()-1) 
             		+ (siter->getPlane()-1);               // starts counting at 0
        int element = siter->getStrip();
        // The second half of a split strip (85-108) is numbered strip + 1000 by the
        // simulation; CCDB has one MC efficiency per strip, shared by both halves.
        if (element > 1000)
            element -= 1000;

        //cout << "module = " << siter->getModule() << " layer = " << siter->getLayer()
        //   << " plane = " << siter->getPlane() << " gPlane = " << gPlane 
        //   << " strip = " << siter->getStrip() << endl;

		return channel_efficiencies.at(gPlane).at(element-1);
	}

	double GetRawAmpThreshold(hddm_s::FdcCathodeStripList::iterator &siter) {
		// readout threshold of a cathode strip on raw_amp = q / FDC_ADC_ASCALE, in ADC counts
		if (FDC_RAW_AMP_THR >= 0)
			return FDC_RAW_AMP_THR;
		int gPlane = 9*(siter->getModule()-1) + 3*(siter->getLayer()-1) 
             		+ (siter->getPlane()-1);               // starts counting at 0
		int element = siter->getStrip();
		if (element > 1000)    // second half of a split strip (85-108): same channel table entry as the strip
			element -= 1000;
		const vector<double> &row = channel_raw_amp_thresholds.at(gPlane);
		return (element >= 1 && element <= (int)row.size())? row[element-1] : FDC_RAW_AMP_THR_DEFAULT;
	}

	double GetEfficiencyCorrectionFactor(hddm_s::FdcAnodeWireList::iterator &witer) {
		// anode wires
		int gPlane = 9*(witer->getModule()-1) + 3*(witer->getLayer()-1) + 1;  // starts counting at 0
        int element = witer->getWire();

        //cout << "module = " << witer->getModule() << " layer = " << witer->getLayer()
        //  //<< " plane = " << witer->getPlane() 
        //   << " gPlane = " << gPlane 
        //   << " wire = " << witer->getWire() << endl;

		return channel_efficiencies.at(gPlane).at(element-1);
    }
};



class FDCSmearer : public Smearer
{
  public:
	FDCSmearer(const std::shared_ptr<const JEvent>& event, mcsmear_config_t *in_config) : Smearer(event, in_config) {
		fdc_config = new fdc_config_t(event);
	}
	~FDCSmearer() {
		delete fdc_config;
	}
	
	void SmearEvent(hddm_s::HDDM *record);
	static void SetRestQ(hddm_s::HDDM *record);   // FDC:REST_ASCALE, called after the random-trigger merge

  private:
  	fdc_config_t  *fdc_config;
};



#endif // _FDCSMEARER_H_
