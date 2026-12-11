// Smearing class for the KLF flux monitor (KFM): straw tracker,
// forward window counter (FWC), forward range indicator (FRI), TOF wall.
// KLF take 7, klf branch only (claude/rtj 2026-12-10).
#ifndef _KFMSMEARER_H_
#define _KFMSMEARER_H_

#include "Smearer.h"

class kfm_config_t
{
  public:
	kfm_config_t(const std::shared_ptr<const JEvent>& event);

	// straws: CDC-type, response copied from the CDC
	double STRAW_TDRIFT_SIGMA;     // electronics time spread (s), CDC/cdc_parms
	double STRAW_TIME_WINDOW;      // readout window (ns), CDC/cdc_parms
	double STRAW_PEDESTAL_SIGMA;   // pedestal noise (charge units), CDC/cdc_parms
	double STRAW_DIFFUSION_PAR1;   // diffusion time spread vs doca, CDC/diffusion_parms
	double STRAW_DIFFUSION_PAR2;
	double STRAW_DIFFUSION_PAR3;
	double STRAW_ASCALE;           // ADC amplitude scale, CDC/digi_scales
	double STRAW_INTEGRAL_TO_AMPLITUDE;
	double STRAW_THRESHOLD;        // ADC units: median of CDC/hit_thresholds

	// scintillators: response modelled on the FTOF
	double COUNTER_TIME_SIGMA;     // per PMT (ns): 0.2 (S. Fegan)
	double COUNTER_PHOTONS_PERMEV; // TOF/tof_parms
	double COUNTER_THRESH_MEV;     // at the PMT, TOF/tof_parms TOF_THRESH_MEV
};

class KFMSmearer : public Smearer
{
  public:
	KFMSmearer(const std::shared_ptr<const JEvent>& event, mcsmear_config_t *in_config) : Smearer(event, in_config) {
		kfm_config = new kfm_config_t(event);
	}
	~KFMSmearer() {
		delete kfm_config;
	}

	void SmearEvent(hddm_s::HDDM *record);

  private:
	bool SmearCounterHit(double &t, double &dE);

  	kfm_config_t  *kfm_config;
};

#endif // _KFMSMEARER_H_
