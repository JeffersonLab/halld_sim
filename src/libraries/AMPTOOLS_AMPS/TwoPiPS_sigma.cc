
#include <cassert>
#include <iostream>
#include <string>
#include <complex>
#include <cstdlib>

#include "TLorentzVector.h"

#include "barrierFactor.h"
#include "breakupMomentum.h"

#include "particleType.h"

#include "IUAmpTools/Kinematics.h"
#include "AMPTOOLS_AMPS/TwoPiPS_sigma.h"

// Class modeled after BreitWigner amplitude function provided for examples with AmpTools.
// Dependence of swave 2pi cross section on W (mass of 2pi system) Elton 4/17/2017
// Version for sigma f0(500) production  Elton 9/9/2018
// PS for 3-Body production (e.g. f0(500) pi0pi0 production with target recoil) Elton 9/18/202


TwoPiPS_sigma::TwoPiPS_sigma( const vector< string >& args ) :
UserAmplitude< TwoPiPS_sigma >( args )
{
  
  assert( args.size() == 2);
  m_daughters = pair< string, string >( args[0], args[1] );
  
}

complex< GDouble >
TwoPiPS_sigma::calcAmplitude( GDouble** pKin ) const
{
  TLorentzVector P1, P2, Ptot, Ptemp, Precoil;
  
  for( unsigned int i = 0; i < m_daughters.first.size(); ++i ){
    
    string num; num += m_daughters.first[i];
    int index = atoi(num.c_str());
    Ptemp.SetPxPyPzE( pKin[index][1], pKin[index][2],
                      pKin[index][3], pKin[index][0] );    // pi+ is index 1
    P1 += Ptemp;
    Ptot += Ptemp;

    // cout << " 1i=" << i << " num=" << num << " index=" << index  << " P1.M=" << P1.M() << endl;
    //P1.Print();
    //Ptot.Print();
  }
  
  for( unsigned int i = 0; i < m_daughters.second.size(); ++i ){
    
    string num; num += m_daughters.second[i];
    int index = atoi(num.c_str());
    Ptemp.SetPxPyPzE( pKin[index][1], pKin[index][2],
                      pKin[index][3], pKin[index][0] );    // pi- is index 2
    P2 += Ptemp;
    Ptot += Ptemp;   

    //cout << " 2i=" << i << " num=" << num << " index=" << index << " P2.M=" << P2.M() << endl;
    //P2.Print();
    //Ptot.Print();
  }
  
  Precoil.SetPxPyPzE (pKin[3][1], pKin[3][2], pKin[3][3], pKin[3][0]);   // Recoil is particle 3
  
  GDouble Wpipi  = Ptot.M();
  GDouble mass1 = P1.M();         // mass1 = mass2 = mpi0
  GDouble mass2 = P2.M();
  // GDouble Mt = Precoil.M();
  GDouble Eg = pKin[0][0];          // incident photon energy

  GDouble numerator = Wpipi*Wpipi > 4*mass1*mass1? sqrt(Wpipi*Wpipi/4 - mass1*mass1) : 0;

  // complex<GDouble> Aw = sqrt(numerator / (Eg*Eg * Mt*Mt) );
  complex<GDouble> Aw = 40.*sqrt(numerator / (Eg*Eg) );   // Remove mass from denominator and scale so Aw is closer to unity // Mt is a constant for this reaction

   Aw = isfinite(real(Aw))  && isfinite(imag(Aw))? Aw : 0;   // protect against infitinites

    if (Wpipi < mass1+mass2) Aw = 0;
    
    //cout << "TwoPiPS_sigma: calcAmplitude: 2pi mass=" << Wpipi << " Eg=" << Eg << " Mt=" << Mt << " AwNorm=" << std::norm(Aw) << " AwPhase=" << std::arg(Aw) << endl;
  
  return( Aw );
}

void
TwoPiPS_sigma::updatePar( const AmpParameter& par ){
 
  // could do expensive calculations here on parameter updates
  
}


