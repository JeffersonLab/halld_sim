#include "TLorentzVector.h"
#include "TLorentzRotation.h"

#include "AMPTOOLS_AMPS/decayAngles.h"

#include "AMPTOOLS_DATAIO/IsoPsPlotGenerator.h"
#include "IUAmpTools/Histogram1D.h"
#include "IUAmpTools/Histogram2D.h"
#include "IUAmpTools/Kinematics.h"



// Function to check if a string is a valid number
static bool isValidNumber(const string& argInput, double &value){
    char* end = nullptr;
    errno = 0;  // reset global error
    value = std::strtod(argInput.c_str(), &end);

    // Check if 
    // (1) no conversion was performed 
    // (2) there are leftover characters
    // (3) an overflow/underflow occurred   
    if(end == argInput.c_str() || *end != '\0' || errno != 0) {
        return false;  // not a valid number
    }
    // If end points to the end of string, it's fully numeric
    return true;
}


static double parseValidatedNumber(const string& label, const string& argInput){
    double tmpValue = 0.0;
    if(!isValidNumber(argInput, tmpValue)){
      throw std::invalid_argument("Iso_ps_refl: invalid " + label + ": " + argInput);
    }
    return tmpValue;
}




/* Constructor to display FitResults */
IsoPsPlotGenerator::IsoPsPlotGenerator( const FitResults& results, Option opt, bool fill2D ) : PlotGenerator( results, opt )
{
  m_fill2D = fill2D;
  createHistograms();
}

IsoPsPlotGenerator::IsoPsPlotGenerator( const FitResults& results, bool fill2D ) : PlotGenerator( results )
{
  m_fill2D = fill2D;
  createHistograms();
}


/* Constructor for event generator (no FitResult) */
IsoPsPlotGenerator::IsoPsPlotGenerator( bool fill2D ) : PlotGenerator( )
{
  m_fill2D = fill2D;
  createHistograms();
}


void IsoPsPlotGenerator::createHistograms( ) {
  cout << " calls to bookHistogram go here" << endl;
  
   bookHistogram( kProd_Ang, new Histogram1D( 50, -180., 180., "ProdAng", "#Phi [deg]" ) );
   bookHistogram( kCosTheta, new Histogram1D( 50, -1., 1., "CosTheta_GJ", "cos#theta^{[GJ]}" ) );
   bookHistogram( kPhi, new Histogram1D( 50, -180., 180., "Phi_GJ", "#phi^{[GJ]} [deg]" ) );
   bookHistogram( kCosThetaH, new Histogram1D( 50, -1., 1., "CosTheta_HF", "cos#theta^{[HF]}" ) );
   bookHistogram( kPhiH, new Histogram1D( 50, -180., 180., "Phi_HF", "#phi^{[HF]} [deg]" ) );

   bookHistogram( kIsoMass, new Histogram1D( 200, 0., 3., "MIso", "m(2#pi)  [GeV]") );
   bookHistogram( kIsoPsMass, new Histogram1D( 200, 0.2, 3.2, "MIsoPs", "m(3#pi)  [GeV]") );
   bookHistogram( kt, new Histogram1D( 200, 0, 1.0 , "t", "-t  [GeV^{2}]" ) );
   bookHistogram( kRecoilMass, new Histogram1D( 200, 0.9, 1.9 , "ProtonPiplusL_M", "m(p#pi^{+}_{L}) [GeV]" ) );

   // Temporary not used
   //   bookHistogram( kProtonPsMass, new Histogram1D( 200, 0.8, 3.8, "ProtonPiminus_M", "m(p#pi^{-}) [GeV]" ) );
   //   bookHistogram( kRecoilPsMass, new Histogram1D( 200, 1.0, 4.0, "ProtonPiplusLPiminus_M", "m(p#pi^{+}_{L}#pi^{-}) [GeV]" ) );

   
   if ( m_fill2D ) {
     bookHistogram( kProd_Ang_vs_IsoPsMass,  new Histogram2D( 50, -180., 180., 200, 0.2, 3.2, "ProdAng_vs_MIsoPs",   "#Phi vs m(3#pi);#Phi [deg]"));
     bookHistogram( kCosTheta_vs_IsoPsMass,  new Histogram2D( 50, -1.,   1., 200, 0.2, 3.2,  "CosTheta_GJ_vs_MIsoPs","cos#theta^{[GJ]} vs m(3#pi);cos#theta^{[GJ]}"));
     bookHistogram( kPhi_vs_IsoPsMass,       new Histogram2D( 50, -180., 180., 200, 0.2, 3.2, "Phi_GJ_vs_MIsoPs",    "#phi^{[GJ]} vs m(3#pi);#phi^{[GJ]} [deg]"));
     bookHistogram( kCosThetaH_vs_IsoPsMass, new Histogram2D( 50, -1.,   1., 200, 0.2, 3.2,  "CosTheta_HF_vs_MIsoPs","cos#theta^{[HF]} vs m(3#pi);cos#theta^{[HF]}"));
     bookHistogram( kPhiH_vs_IsoPsMass,      new Histogram2D( 50, -180., 180., 200, 0.2, 3.2, "Phi_HF_vs_MIsoPs",    "#phi^{[HF]} vs m(3#pi);#phi^{[HF]} [deg]"));

     bookHistogram( kIsoMass_vs_IsoPsMass,   new Histogram2D( 200, 0., 3., 200, 0.2, 3.2,  "MIso_vs_MIsoPs",     "m(2#pi) vs m(3#pi);m(2#pi) [GeV]"));
     bookHistogram( kt_vs_IsoPsMass,         new Histogram2D( 50, 0., 1., 200, 0.2, 3.2,  "t_vs_MIsoPs",         "-t vs m(3#pi);-t [GeV^{2}]"));
     bookHistogram( kRecoilMass_vs_IsoPsMass,new Histogram2D( 50, 0.9, 1.9, 200, 0.2, 3.2,  "RecoilM_vs_MIsoPs", "m(p#pi^{+}_{L}) vs m(3#pi);m(p#pi^{+}_{L}) [GeV]"));
   }
   
 
}

void IsoPsPlotGenerator::projectEvent( Kinematics* kin ){

  // this function will make this class backwards-compatible with older versions
  // (v0.10.x and prior) of AmpTools, but will not be able to properly obtain
  // the polariation plane in the lab when multiple orientations are used
  projectEvent( kin, "" );
}

void IsoPsPlotGenerator::projectEvent( Kinematics* kin, const string& reactionName ){

   // PlotGenerator works only with a 2-body vector decay   

   // Fixed target
   TLorentzVector target(0,0,0,0.938272);
   TVector3 eps;
   
   
   //cout << "project event" << endl;
   TLorentzVector beam   = kin->particle( 0 );
   TLorentzVector proton = kin->particle( 1 );
   TLorentzVector bach = kin->particle( 2 );
   TLorentzVector iso_daught1 = kin->particle( 3 );
   TLorentzVector iso_daught2 = kin->particle( 4 );
   TLorentzVector piplusL = kin->particle( 5 );
  
   
   // Final state P4 momenta
   TLorentzVector X = iso_daught1 + iso_daught2 + bach;
   TLorentzVector recoil = proton + piplusL;

   //Momenta for the 1st permutation   
   TLorentzVector iso_a = iso_daught1 + iso_daught2;
   TLorentzVector proton_ps_a = proton + bach;
   TLorentzVector recoil_ps_a = recoil + bach;
   
   //Momenta for the 2nd permutation (bach <=> iso_daught1)  
   TLorentzVector iso_b = bach + iso_daught2;
   TLorentzVector proton_ps_b = proton + iso_daught1;
   TLorentzVector recoil_ps_b = recoil + iso_daught1;

   //Momentum transfer, meson-system mass, and baryon-system mass
   double Mandt = fabs((target-recoil).M2());
   double MIsoPs = X.M();
   double MReco = recoil.M();
   
  
   // Either read the diamond orientation angle directly from the config file (if provided), or read eps-vector from the (Beam_PX,Beam_PY)-components in the input tree   
   // Then calculate polarization angle in the Gottfried-Jackson frame
   // We find the first Iso_ps_refl in the List, pick the amplitude arguments and check the number of those
   auto ampList = cfgInfo()->amplitudeList(reactionName, "", "");
   vector<string> args;
   double beam_polAngle, prod_angle;

     for (auto amp : ampList) {
     if (amp->factors().at(0).at(0) == "Iso_ps_refl") { 
       args = amp->factors().at(0);
       break;
     }
   }
   
   
   
   //Initialize eps-vector and forcibly set xy-components of the beam vector to zero     
   eps.SetXYZ(beam.X(),beam.Y(),0.);
   beam.SetX(0.);
   beam.SetY(0.);
 
   
   if (args.size() == 9) {    
     beam_polAngle = TMath::DegToRad()*parseValidatedNumber("polarization angle", args[7]);    
     prod_angle = TMath::RadToDeg()*getPhiProd(beam_polAngle, X, beam, target, 2, true);
   }
   else {
     prod_angle = TMath::RadToDeg()*getPhiProd(eps, X, beam, target, 2, true);
   }
  
   
  
   
   
   // Calculate decay angles for X in the Gottfried-Jackson frame and for Isobar in the Helicity frame  
   // Angles for the 1st permutation
   vector <double> thetaPhiAnglesTwoStep_a = getTwoStepAngles(X, iso_a, iso_daught1, TLorentzVector(0,0,0,0), beam, target, 2, true);

   // Angles for the 2nd permutation (bach <=> iso_daught1)
   vector <double> thetaPhiAnglesTwoStep_b = getTwoStepAngles(X, iso_b, bach, TLorentzVector(0,0,0,0), beam, target, 2, true);

   
   //Symmetrized angles and masses will be passed as vectors of unit length   
   vector <double> cosTheta_a = {TMath::Cos(thetaPhiAnglesTwoStep_a[0])};
   vector <double> cosTheta_b = {TMath::Cos(thetaPhiAnglesTwoStep_b[0])};

   vector <double> phi_a = {TMath::RadToDeg()*thetaPhiAnglesTwoStep_a[1]};
   vector <double> phi_b = {TMath::RadToDeg()*thetaPhiAnglesTwoStep_b[1]};

   vector <double> cosThetaH_a = {TMath::Cos(thetaPhiAnglesTwoStep_a[2])};
   vector <double> cosThetaH_b = {TMath::Cos(thetaPhiAnglesTwoStep_b[2])};
   
   vector <double> phiH_a = {TMath::RadToDeg()*thetaPhiAnglesTwoStep_a[3]};
   vector <double> phiH_b = {TMath::RadToDeg()*thetaPhiAnglesTwoStep_b[3]};
   
   vector <double> iso_mass_a = {iso_a.M()};
   vector <double> iso_mass_b = {iso_b.M()};
   
   //   vector <double> protonps_mass_a = {proton_ps_a.M()};
   //   vector <double> protonps_mass_b = {proton_ps_b.M()};
   
   //   vector <double> recoilps_mass_a = {recoil_ps_a.M()};
   //   vector <double> recoilps_mass_b = {recoil_ps_b.M()};
  

   
   //First, insensitive to the symmetrization quantities
   fillHistogram( kProd_Ang, prod_angle );
   fillHistogram( kt, Mandt );
   fillHistogram( kIsoPsMass, MIsoPs );
   fillHistogram( kRecoilMass, MReco );

      

   //Now, symmetrized quantities 
   fillHistogram( kCosTheta, cosTheta_a, 0.5 );
   fillHistogram( kCosTheta, cosTheta_b, 0.5 );
 
   fillHistogram( kPhi, phi_a, 0.5 );
   fillHistogram( kPhi, phi_b, 0.5 );
 
   fillHistogram( kCosThetaH, cosThetaH_a, 0.5 );
   fillHistogram( kCosThetaH, cosThetaH_b, 0.5 );
 
   fillHistogram( kPhiH, phiH_a, 0.5 );
   fillHistogram( kPhiH, phiH_b, 0.5 );
   
   fillHistogram( kIsoMass, iso_mass_a, 0.5 );
   fillHistogram( kIsoMass, iso_mass_b, 0.5 );

   
   // Temporary not used
   //   fillHistogram( kProtonPsMass, protonps_mass_a, 0.5 );
   //   fillHistogram( kProtonPsMass, protonps_mass_b, 0.5 );
  
   //   fillHistogram( kRecoilPsMass, recoilps_mass_a, 0.5 );
   //   fillHistogram( kRecoilPsMass, recoilps_mass_b, 0.5 );

      

   if ( m_fill2D ) {

     vector<double> v_prod_ang = {prod_angle, MIsoPs};
     vector<double> v_t = {Mandt, MIsoPs};
     vector<double> v_recoil = {MReco, MIsoPs};     
     
     vector<double> v_cosTheta_a  = {cosTheta_a[0], MIsoPs};
     vector<double> v_phi_a       = {phi_a[0], MIsoPs};
     vector<double> v_cosThetaH_a = {cosThetaH_a[0], MIsoPs};
     vector<double> v_phiH_a      = {phiH_a[0], MIsoPs};
     vector<double> v_isoMass_a   = {iso_mass_a[0], MIsoPs};

     vector<double> v_cosTheta_b  = {cosTheta_b[0], MIsoPs};
     vector<double> v_phi_b       = {phi_b[0], MIsoPs};
     vector<double> v_cosThetaH_b = {cosThetaH_b[0], MIsoPs};
     vector<double> v_phiH_b      = {phiH_b[0], MIsoPs};
     vector<double> v_isoMass_b   = {iso_mass_b[0], MIsoPs};

    
     fillHistogram( kProd_Ang_vs_IsoPsMass, v_prod_ang );
     fillHistogram( kt_vs_IsoPsMass, v_t );
     fillHistogram( kRecoilMass_vs_IsoPsMass, v_recoil );
    
     
     fillHistogram( kCosTheta_vs_IsoPsMass, v_cosTheta_a, 0.5 );
     fillHistogram( kCosTheta_vs_IsoPsMass, v_cosTheta_b, 0.5 );
     
     fillHistogram( kPhi_vs_IsoPsMass, v_phi_a, 0.5 );
     fillHistogram( kPhi_vs_IsoPsMass, v_phi_b, 0.5 );

     fillHistogram( kCosThetaH_vs_IsoPsMass, v_cosThetaH_a, 0.5 );     
     fillHistogram( kCosThetaH_vs_IsoPsMass, v_cosThetaH_b, 0.5 );

     fillHistogram( kPhiH_vs_IsoPsMass, v_phiH_a, 0.5 );
     fillHistogram( kPhiH_vs_IsoPsMass, v_phiH_b, 0.5 );

     fillHistogram( kIsoMass_vs_IsoPsMass, v_isoMass_a, 0.5 );
     fillHistogram( kIsoMass_vs_IsoPsMass, v_isoMass_b, 0.5 );

   }
   
   
}
