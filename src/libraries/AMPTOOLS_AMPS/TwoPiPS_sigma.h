#if !defined(TWOPIPS_SIGMA)
#define TWOPIPS_SIGMA

#include "IUAmpTools/Amplitude.h"
#include "IUAmpTools/AmpParameter.h"
#include "IUAmpTools/UserAmplitude.h"
#include "GPUManager/GPUCustomTypes.h"

#include <utility>
#include <string>
#include <complex>
#include <vector>

using std::complex;
using namespace std;

class Kinematics;

class TwoPiPS_sigma : public UserAmplitude< TwoPiPS_sigma >
{
  
public:
	
	TwoPiPS_sigma() : UserAmplitude< TwoPiPS_sigma >() {}
	TwoPiPS_sigma( const vector< string >& args );
	
	~TwoPiPS_sigma(){}
  
	string name() const { return "TwoPiPS_sigma"; }
  
  complex< GDouble > calcAmplitude( GDouble** pKin ) const;
	  
  void updatePar( const AmpParameter& par );
    
#ifdef GPU_ACCELERATION

  	//void launchGPUKernel( dim3 dimGrid, dim3 dimBlock, GPU_AMP_PROTO ) const;

	bool isGPUEnabled() const { return true; }

#endif // GPU_ACCELERATION
  
private:
	
  pair< string, string > m_daughters;  
};

#endif
