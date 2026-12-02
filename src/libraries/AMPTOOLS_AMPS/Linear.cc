#include <cassert>
#include <iostream>
#include <string>
#include <complex>
#include <cstdlib>

#include "IUAmpTools/Kinematics.h"
#include "AMPTOOLS_AMPS/Linear.h"

// this amplitude returns a function that is linear in
// invariant mass and has a constant phase.  It takes
// the form of e^(i*phi) ( a + b*M ), where M is an
// invariant mass and phi, a, and b, are all real
// numbers -- an equivalent formulation in the form of 
// A e^(i*phi) ( 1 + s*M ) is also useful, and the
// two can be toggled between using the keywords
// 'MagPhi' or 'SSP' (scale/slope/phase)

Linear::Linear( const vector< string >& args ) :
UserAmplitude< Linear >( args )
{
  assert( args.size() == 6 );
  
  m_daughters = pair< string, string >( args[0], args[1] );

  m_par0 = AmpParameter( args[2] ); // a or A
  m_par1 = AmpParameter( args[3] ); // b or s
  m_par2 = AmpParameter( args[4] ); // phi

  if( args[5] == "MagPhi" )
    m_represMagPhi = true;
  else if( args[5] =="SSP" )
    m_represMagPhi = false;
  else
    cout << "ERROR: " << args[5] << " is not a defined mode for the Linear amplitude class! Choose 'MagPhi' or 'SSP' (scale/slope/phase) instead" << endl;

  registerParameter( m_par0 );
  registerParameter( m_par1 );
  registerParameter( m_par2 );
}

complex< GDouble >
Linear::calcAmplitude( GDouble** pKin, GDouble* userVars ) const
{
  GDouble mass = userVars[kMass];

  double real_tot;
  double imag_tot;

  if( m_represMagPhi ){
    real_tot = cos( m_par2 ) * ( m_par0 + m_par1 * mass );
    imag_tot = sin( m_par2 ) * ( m_par0 + m_par1 * mass );
  }
  else{
    real_tot = m_par0 * cos( m_par2 ) * ( 1 + m_par1 * mass );
    imag_tot = m_par0 * sin( m_par2 ) * ( 1 + m_par1 * mass );
  }

  complex< GDouble > ans( real_tot, imag_tot );
  return ans;
}

void Linear::calcUserVars( GDouble** pKin, GDouble* userVars ) const
{ 
  TLorentzVector P1, P2, Ptot, Ptemp;

  for( unsigned int i = 0; i < m_daughters.first.size(); ++i ){

    string num; num += m_daughters.first[i];
    int index = atoi(num.c_str());
    Ptemp.SetPxPyPzE( pKin[index][1], pKin[index][2],
                      pKin[index][3], pKin[index][0] );
    P1 += Ptemp;
    Ptot += Ptemp;
  }

  for( unsigned int i = 0; i < m_daughters.second.size(); ++i ){

    string num; num += m_daughters.second[i];
    int index = atoi(num.c_str());
    Ptemp.SetPxPyPzE( pKin[index][1], pKin[index][2],
                      pKin[index][3], pKin[index][0] );
    P2 += Ptemp;
    Ptot += Ptemp;
  }
  userVars[kMass] = Ptot.M();
}

void
Linear::updatePar( const AmpParameter& par )
{
}


#ifdef GPU_ACCELERATION
void
Linear::launchGPUKernel( dim3 dimGrid, dim3 dimBlock, GPU_AMP_PROTO ) const {
  // TODO: update GPU to reflect current formulations
  GPULinear_exec( dimGrid,  dimBlock, GPU_AMP_ARGS,
                  m_real_p0, m_real_p1, m_imag_p0, m_imag_p1 );

}
#endif //GPU_ACCELERATION

