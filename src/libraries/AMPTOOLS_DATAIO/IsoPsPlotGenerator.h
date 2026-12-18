#if !(defined ISOPSPLOTGENERATOR)
#define ISOPSPLOTGENERATOR

#include <vector>
#include <string>

#include "IUAmpTools/PlotGenerator.h"

using namespace std;

class FitResults;
class Kinematics;

class IsoPsPlotGenerator : public PlotGenerator
{
    
public:
  
  // create indexing over different 1D and 2D histograms
  enum { kProd_Ang = 0, kCosTheta = 1, kPhi = 2, kCosThetaH = 3, kPhiH = 4, kIsoMass = 5, kIsoPsMass = 6, kt = 7, kRecoilMass = 8, kNumHists = 9,
    kProd_Ang_vs_IsoPsMass = 9, kCosTheta_vs_IsoPsMass = 10, kPhi_vs_IsoPsMass = 11, kCosThetaH_vs_IsoPsMass = 12, kPhiH_vs_IsoPsMass = 13,
    kIsoMass_vs_IsoPsMass = 14, kt_vs_IsoPsMass = 15, kRecoilMass_vs_IsoPsMass = 16, kNumHists2D};

  IsoPsPlotGenerator( const FitResults& results, Option opt, bool fill2D = false);
  IsoPsPlotGenerator( const FitResults& results, bool fill2D = false);
  IsoPsPlotGenerator( bool fill2D = false );
 
private:

  bool m_fill2D;  
  void projectEvent( Kinematics* kin );
  void projectEvent( Kinematics* kin, const string& reactionName );
  void createHistograms( );
 
};

#endif

