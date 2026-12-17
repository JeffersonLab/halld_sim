#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <map>

#include "TClass.h"
#include "TApplication.h"
#include "TGClient.h"
#include "TROOT.h"
#include "TH1.h"
#include "TStyle.h"
#include "TClass.h"
#include "TFile.h"
#include "TMultiGraph.h"
#include "TGraphErrors.h"

#include "IUAmpTools/AmpToolsInterface.h"
#include "IUAmpTools/FitResults.h"

#include "AmpPlotter/PlotterMainWindow.h"
#include "AmpPlotter/PlotFactory.h"

#include "AMPTOOLS_DATAIO/IsoPsPlotGenerator.h"
#include "AMPTOOLS_DATAIO/ROOTDataReader.h"
#include "AMPTOOLS_DATAIO/ROOTDataReaderBootstrap.h"
#include "AMPTOOLS_DATAIO/ROOTDataReaderTEM.h"
#include "AMPTOOLS_DATAIO/FSRootDataReader.h"
#include "AMPTOOLS_AMPS/BreitWigner.h"
#include "AMPTOOLS_AMPS/Uniform.h"
#include "AMPTOOLS_AMPS/PiPiSWaveAMPK.h"
#include "AMPTOOLS_AMPS/Iso_ps_refl.h"
#include "AMPTOOLS_AMPS/PhaseOffset.h"
#include "AMPTOOLS_AMPS/ComplexCoeff.h"
#include "AMPTOOLS_AMPS/Piecewise.h"
#include "AMPTOOLS_AMPS/OmegaDalitz.h"



#include "MinuitInterface/MinuitMinimizationManager.h"
#include "IUAmpTools/ConfigFileParser.h"
#include "IUAmpTools/ConfigurationInfo.h"



void atiSetup(){
  
  AmpToolsInterface::registerAmplitude( BreitWigner() );
  AmpToolsInterface::registerAmplitude( Uniform() );
  AmpToolsInterface::registerAmplitude( Iso_ps_refl() );
  AmpToolsInterface::registerAmplitude( PhaseOffset() );
  AmpToolsInterface::registerAmplitude( ComplexCoeff() );
  AmpToolsInterface::registerAmplitude( Piecewise() );
  AmpToolsInterface::registerAmplitude( OmegaDalitz() );
  AmpToolsInterface::registerAmplitude( PiPiSWaveAMPK() );

  
  AmpToolsInterface::registerDataReader( ROOTDataReader() );
  AmpToolsInterface::registerDataReader( FSRootDataReader() );
  AmpToolsInterface::registerDataReader( ROOTDataReaderTEM() );
}

using namespace std;

int main( int argc, char* argv[] ){


  cout << endl << " *** Viewing Results Using AmpPlotter and writing root histograms *** " << endl << endl;

  if (argc < 2){
    cout << "Usage:" << endl << endl;
    cout << "\tisops_plotter <results file name> -o <output root file name> -t <output text file name>" << endl << endl;
    return 0;
  }

  bool showGui = false;
  bool write2D = false;
  bool writeRootFile = false;
  bool writeTextFile = false;  

  string resultsName(argv[1]);
  string outName, outparsName;

  
  for (int iarg = 2; iarg < argc; iarg++){

    string arg(argv[iarg]);

    if (arg == "-o" && iarg+1 < argc)  {outName = argv[++iarg]; writeRootFile = true;}
    if (arg == "-t" && iarg+1 < argc)  {outparsName = argv[++iarg]; writeTextFile = true;}
    if (arg == "-2d") write2D = true;
    if (arg == "-g")  showGui = true;

    
    if (arg == "-h"){
      cout << endl << " Usage for: " << argv[0] << endl << endl;
      cout << "\t -o <file>\t output root file path" << endl;
      cout << "\t -t <file>\t output text file path" << endl;
      cout << "\t -2d\t\t write 2D correlations" << endl;
      cout << "\t -g <file>\t show GUI" << endl;  
      exit(0);
    }
  }



    // ************************
    // parse the command line parameters
    // ************************

  cout << "Fit results file name    = " << resultsName << endl;
  cout << "Output root file name    = " << outName << endl;
  cout << "Output text file name    = " << outparsName << endl << endl;

    // ************************
    // load the results and display the configuration info
    // ************************

  cout << "Loading Fit results" << endl;
  FitResults results( resultsName );
  if( !results.valid() ){
    
    cout << "Invalid fit results in file:  " << resultsName << endl;
    exit( 1 );
  }
    cout << "Fit results loaded" << endl;
    // ************************
    // set up the plot generator
    // ************************
    cout << "before atisetup();"<< endl;
    atiSetup();
    cout << "Plotgen results"<< endl;

    IsoPsPlotGenerator plotGen( results, PlotGenerator::kNoGenMC, write2D ); //Take out 2nd argument if needed
    cout << " Initialized ati and PlotGen" << endl;

 
    // *************************
    // Define Amplitudes and Coherent sums
    // *****************************

    vector<string> reflname = {"Uniform","PosRefl", "NegRefl"};
    vector<string> amphistname = {"Flat"};    
    vector<string> amphistname_pipiIso = {"pipiIso_0-S","pipiIso_1+P-","pipiIso_1+P0","pipiIso_1+P+","pipiIso_2-D--","pipiIso_2-D-","pipiIso_2-D0","pipiIso_2-D+","pipiIso_2-D++"};
    vector<string> amphistname_rhoIso = {"rhoIso_0-P","rhoIso_1+S-","rhoIso_1+S0","rhoIso_1+S+","rhoIso_1+D-","rhoIso_1+D0","rhoIso_1+D+","rhoIso_2+D--","rhoIso_2+D-","rhoIso_2+D0","rhoIso_2+D+","rhoIso_2+D++","rhoIso_2-P--","rhoIso_2-P-","rhoIso_2-P0","rhoIso_2-P+","rhoIso_2-P++"}; 
    vector<string> amphistname_f2Iso = {"f2Iso_2-S--","f2Iso_2-S-","f2Iso_2-S0","f2Iso_2-S+","f2Iso_2-S++","f2Iso_2-D--","f2Iso_2-D-","f2Iso_2-D0","f2Iso_2-D+","f2Iso_2-D++"};

    amphistname.insert(amphistname.end(), amphistname_pipiIso.begin(), amphistname_pipiIso.end());
    amphistname.insert(amphistname.end(), amphistname_rhoIso.begin(), amphistname_rhoIso.end());
    amphistname.insert(amphistname.end(), amphistname_f2Iso.begin(), amphistname_f2Iso.end());

    vector<string> ampsumname = {"pipiIso_0-S","pipiIso_1+P","pipiIso_2-D","rhoIso_0-P","rhoIso_1+S","rhoIso_1+D","rhoIso_2+D","rhoIso_2-P","f2Iso_2-S","f2Iso_2-D"};

    
    
    // ************************
    // Set up an output ROOT file to store histograms
    // ************************

    if (writeRootFile) {
    
      TFile* plotfile = new TFile( outName.c_str(), "recreate");
      TH1::AddDirectory(kFALSE);
      TDirectory* plotfile_dir_jplm = plotfile->mkdir("Contributions_JPLM");  
      TDirectory* plotfile_dir_jpl = plotfile->mkdir("Contributions_JPL");  

     
      // *************************
      // Loop over 'reactions', which are different beamtimes and/or different polarization types 
      // *************************
      size_t nReactions = results.reactionList().size();
      std::map<std::string, TH1*> summedHists;

     
      for (unsigned int ireaction = 0; ireaction < nReactions; ireaction++) {

	string reactionName = results.reactionList()[ireaction];

	//WRITING SEPARATE FILES FOR DIFF POLS    
	//  outName = reactionName + ".root";
	//TFile* plotfile = new TFile( outName.c_str(), "recreate");
	//TH1::AddDirectory(kFALSE);

	//    string dirname = "Contributions_"+reactionName;
	//    TDirectory* plotfile_dir = plotfile->mkdir(dirname.c_str());  
  
	plotGen.enableReaction( reactionName );
	vector<string> sums = plotGen.uniqueSums();
	vector<string> amps = plotGen.uniqueAmplitudes();
	cout << "Reaction " << reactionName << " enabled with " << sums.size() << " sums and " << amps.size() << " amplitudes" << endl;

	
	// loop over defined reflectivity configurations (Uniform, PosRefl, NegRefl, and Total)
	for (unsigned int irefl = 0; irefl <= reflname.size(); irefl++){

	  // loop over defined amplitudes  (JPLM amplitudes, JPL coherent sums, and Total)
	  for (unsigned int iamp = 0; iamp <= amphistname.size() + ampsumname.size(); iamp++ ) {
	    
	    // AmpTools default, turn on all sum::amplitude
	      for (unsigned int jamp = 0; jamp < amps.size(); jamp++ ) plotGen.enableAmp( jamp );
	      for (unsigned int jsum = 0; jsum < sums.size(); jsum++) plotGen.enableSum(jsum);

	      //Leave in certain reflectivity sums by excluding all nonmatching reflectivity names
	      //Negative reflectivity: "ImagNegSign" & "RealPosSign", as in the config file
	      //Positive reflectivity: "RealNegSign" & "ImagPosSign", as in the config file
	   	
	      if (irefl < reflname.size()) {
		for (unsigned int i = 0; i < sums.size(); i++){
		  if( reflname[irefl] == "NegRefl" ){
		    if(sums[i].find("RealNegSign") != std::string::npos || sums[i].find("ImagPosSign") != std::string::npos || sums[i].find("UniBG") != std::string::npos){
		      plotGen.disableSum(i);     //cout<<"disable sum "<<sums[i]<<"\n";
		    }
		  }
		  if( reflname[irefl] == "PosRefl" ){
		    if(sums[i].find("ImagNegSign") != std::string::npos || sums[i].find("RealPosSign") != std::string::npos || sums[i].find("UniBG") != std::string::npos) {
		      plotGen.disableSum(i);      //cout<<"disable sum "<<sums[i]<<"\n";
		    }
		  }
		  if( reflname[irefl] == "Uniform" ){
		    if(sums[i].find("ImagNegSign") != std::string::npos || sums[i].find("RealPosSign") != std::string::npos
		       || sums[i].find("RealNegSign") != std::string::npos || sums[i].find("ImagPosSign") != std::string::npos) {
		      plotGen.disableSum(i);      //cout<<"disable sum "<<sums[i]<<"\n";
		    }
		  }
		}
	      }
	      
	      //Pick up the right JPLM amplitude or the set of JPLM amplitudes with common JPL
	      // Disabled are all the amplitudes with nonmatching names
	      if (iamp < amphistname.size()){	      
		for (unsigned int jamp = 0; jamp < amps.size(); jamp++ ) 
		  if( amps[jamp].find(amphistname[iamp].data()) == std::string::npos )  plotGen.disableAmp( jamp );
	      } 
	      else if (iamp < amphistname.size() + ampsumname.size()){
		for (unsigned int jamp = 0; jamp < amps.size(); jamp++ ) 
		  if( amps[jamp].find(ampsumname[iamp-amphistname.size()].data()) == std::string::npos )  plotGen.disableAmp( jamp );	      
	      }


	      
	
	    // GENERATE HISTOGRAMS BY MEANS OF PLOT GENERATOR	
    
	    cout << "Looping over input data" << endl;
	    // loop over data, accMC, and genMC
	    //We filter histograms with an assumption that "Flat" and "Uniform" are always first in amphistname and reflname, respectively

	    bool singleData =  (irefl == reflname.size()) && (iamp == amphistname.size() + ampsumname.size()); 
	    bool singleFlatWave = (irefl == 0 && iamp > 0) || (irefl > 0 && iamp == 0); 


	    for (unsigned int iplot = 0; iplot < PlotGenerator::kNumTypes; iplot++){
		
	      if ( iplot == PlotGenerator::kGenMC) continue; // no acceptance correction 
	      if ( iplot == PlotGenerator::kData && !singleData ) continue; // only plot data once
	      if ( iplot == PlotGenerator::kBkgnd && !singleData ) continue; // only plot background once
	      if ( iplot == PlotGenerator::kAccMC && singleFlatWave ) continue; // only plot Flat wave once
	      if ( iplot == PlotGenerator::kGenMC && singleFlatWave ) continue; // only plot Flat wave once
		
		
	      // loop over different variables, same loop for 1D and 2D histograms
	      unsigned int nvar  = (write2D) ? IsoPsPlotGenerator::kNumHists2D : IsoPsPlotGenerator::kNumHists;
	      for (unsigned int ivar  = 0; ivar < nvar; ivar++){
	  
		// set reaction name as a prefix to the histogram name if all reactions are saved separately
		// set a common name or no name as a prefix to the histogram name if all reactions are summed up 
		//string histname = reactionName;
		string histname = "";
	  
	  
		if (ivar == IsoPsPlotGenerator::kProd_Ang)  histname += "Prod_Ang";
		else if (ivar == IsoPsPlotGenerator::kCosTheta)  histname += "CosTheta_GJ";
		else if (ivar == IsoPsPlotGenerator::kPhi)  histname += "Phi_GJ";
		else if (ivar == IsoPsPlotGenerator::kCosThetaH)  histname += "CosTheta_HF";
		else if (ivar == IsoPsPlotGenerator::kPhiH)  histname += "Phi_HF";
		else if (ivar == IsoPsPlotGenerator::kIsoMass)  histname += "MIso";
		else if (ivar == IsoPsPlotGenerator::kIsoPsMass)  histname += "MIsoPs";
		else if (ivar == IsoPsPlotGenerator::kt)  histname += "minust";
		else if (ivar == IsoPsPlotGenerator::kRecoilMass)  histname += "ProtonPiplusL_M";
		else if (ivar == IsoPsPlotGenerator::kProd_Ang_vs_IsoPsMass)   histname += "ProdAng_vs_MIsoPs";
		else if (ivar == IsoPsPlotGenerator::kCosTheta_vs_IsoPsMass)   histname += "CosTheta_GJ_vs_MIsoPs";
		else if (ivar == IsoPsPlotGenerator::kPhi_vs_IsoPsMass)        histname += "Phi_GJ_vs_MIsoPs";
		else if (ivar == IsoPsPlotGenerator::kCosThetaH_vs_IsoPsMass)  histname += "CosTheta_HF_vs_MIsoPs";
		else if (ivar == IsoPsPlotGenerator::kPhiH_vs_IsoPsMass)       histname += "Phi_HF_vs_MIsoPs";
		else if (ivar == IsoPsPlotGenerator::kIsoMass_vs_IsoPsMass)    histname += "MIso_vs_MIsoPs";
		else if (ivar == IsoPsPlotGenerator::kt_vs_IsoPsMass)          histname += "t_vs_MIsoPs";
		else if (ivar == IsoPsPlotGenerator::kRecoilMass_vs_IsoPsMass) histname += "RecoilM_vs_MIsoPs";
		else continue;


		if (iplot == PlotGenerator::kData) histname += "_data";
		if (iplot == PlotGenerator::kBkgnd) histname += "_bkgnd";
		if (iplot == PlotGenerator::kAccMC) histname += "_fit";
		if (iplot == PlotGenerator::kGenMC) histname += "_gen";
	  
		if (irefl < reflname.size()){
		  histname += "_";
		  histname += reflname[irefl]; // reflectivity suffix
		}
		if (iamp < amphistname.size()) {
		  histname += "_";
		  histname += amphistname[iamp]; //individual JPLM wave suffix 
		}
		else if (iamp < amphistname.size() + ampsumname.size()){
		  histname += "_";
		  histname += ampsumname[iamp - amphistname.size()];   // coherent JPL sum suffix
		}

		
		Histogram* hist = plotGen.projection(ivar, reactionName, iplot);
		TH1* thist = hist->toRoot();
		thist->SetName(histname.c_str());

		// sum histograms across reactions
		if (summedHists.find(histname) == summedHists.end())
		  summedHists[histname] = (TH1*) thist->Clone();
		else 
		  summedHists[histname]->Add(thist);

		//write separate histograms for each reaction
		//if (iamp==0) plotfile->cd();
		//else if (iamp < amphistname.size()) plotfile_dir_a->cd();
		//else if (iamp < amphistname.size() + ampsumname.size()) plofiledir2->cd();
		//thist->Write();
	  
		delete thist;
	      } 
	    } 
	  } // end of loop over amplitudes
	} // end of loop over reflectivities
      }// end of loop over 'reactions'



      //Now, write (nonzero) summed up histograms to the root file      
      for (auto it = summedHists.begin(); it != summedHists.end(); it++) {

	std::string hsummed_name = it->first;
	TH1* hsummed = it->second;    
	if (hsummed->Integral() == 0.) continue;
	else hsummed->SetName(hsummed_name.c_str());

	if (hsummed_name.back() == '+' || hsummed_name.back() == '-' || hsummed_name.back() == '0')  plotfile_dir_jplm->cd();
	else if (hsummed_name.find('+') != std::string::npos || hsummed_name.find('-') != std::string::npos) plotfile_dir_jpl->cd();
	else plotfile->cd();
	hsummed->Write();

	//Write '0-P', '0-S', etc. '0-L' waves second time
	if (hsummed_name.find("0-") != std::string::npos){
	  plotfile_dir_jplm->cd();	
	  hsummed->Write();	
	}	

	delete hsummed;
      }
      
      plotfile->Close(); 
    }
  

    if (writeTextFile){
    
      // ************************
      // Open an output text file to write fit parameters and results
      // ************************

      ofstream outfile;
      outfile.open(outparsName);
      
  
      const ConfigurationInfo* fit_config = results.configInfo();
      const vector<ParameterInfo*> config_pars = fit_config->parameterList();
      const vector <string> parnames = results.parNameList();  
      vector <string> config_parnames;
      
      for (const auto* config_par : config_pars) 
	config_parnames.push_back(config_par->parName());

      
      //PRINT ONLY THE MODEL PARAMETERS     
      outfile << "FIT CONFIGURATION PARAMETERS" << endl;      
      for (const auto* config_par : config_pars){
	const string name = config_par->parName();
	outfile << name << " = " << results.parValue(name) << " +- " << results.parError(name) << endl;
      }	
      outfile << "***************************************************************************************" << endl;

      
      //PRINT ALL THE PRODUCTION COEFFICIENTS THAT MINUIT OPERATES
      outfile << "UNSCALED AMPLITUDES" << endl;
      for(unsigned int ii = 0; ii < parnames.size(); ii++){       
	if (std::find(config_parnames.begin(), config_parnames.end(), parnames[ii]) != config_parnames.end())
	  continue;
	// leave only the Spring2017_PARA_0::UniBG, Spring2017_PARA_0::RealNegSign and Spring2017_PARA_0::ImagNegSign coherent sums
	if (parnames[ii].find("Spring2017") == std::string::npos)
	  continue;
	if (parnames[ii].find("UniBG") != std::string::npos || parnames[ii].find("ImagNegSign") != std::string::npos || parnames[ii].find("RealNegSign") != std::string::npos) 
	  outfile << parnames[ii] << " = " << results.parValue(parnames[ii]) << " +- " << results.parError(parnames[ii]) << endl;
      }
      outfile << "***************************************************************************************" << endl;
       
  
      // CALCULATE INTENSITY FRACTIONS AND PHASE DIFFERENCES
      // All 'reactions' are already turned on
      // The next calculations only need to happen one time

       
      //Define vector with full amplitudes
      vector<string> fullamps = plotGen.fullAmplitudes();

      //Define vectors for combining amplitudes with unique JPLMeps 
      const int nAmps = amphistname.size();
      vector<string> ampPosRefl[nAmps];
      vector<string> ampNegRefl[nAmps];
      vector< pair<string,string> > phaseDiffNames;

      //Define vectors for combining amplitudes with unique JPLeps 
      const int nSums = ampsumname.size();
      vector<string> ampsumPosRefl[nSums];
      vector<string> ampsumNegRefl[nSums];

      //Define arrays for phases
      string ampPhaseNegRefl[nAmps];
      string ampPhasePosRefl[nAmps];
      

      for(unsigned int i = 0; i < fullamps.size(); i++){    
	
	// Split by reflectivities and grab contributions for each JPLM amplitude 
	for(int iamp=0; iamp<nAmps; iamp++) {
	  string locampname = amphistname[iamp];
	  
	  if (fullamps[i].find("::" + locampname) == std::string::npos) continue;

	  if (fullamps[i].find("::Flat") != std::string::npos){ 
            ampPosRefl[0].push_back(fullamps[i]);
	    ampNegRefl[0].push_back(fullamps[i]);
    	    ampPhasePosRefl[0] = fullamps[i];
	    ampPhaseNegRefl[0] = fullamps[i];
	  }
	    
	  if (fullamps[i].find("ImagNegSign") != std::string::npos || fullamps[i].find("RealPosSign") != std::string::npos)
	    ampNegRefl[iamp].push_back(fullamps[i]);

	  if (fullamps[i].find("ImagPosSign") != std::string::npos || fullamps[i].find("RealNegSign") != std::string::npos)
	    ampPosRefl[iamp].push_back(fullamps[i]);

 	  // leave only the Spring2017_PARA_0::ImagPosSign and Spring2017_PARA_0::ImagNegSign coherent sums
	  if (fullamps[i].find("Spring2017") != std::string::npos && fullamps[i].find("ImagNegSign") != std::string::npos)
	    ampPhaseNegRefl[iamp] = fullamps[i];
	  if (fullamps[i].find("Spring2017") != std::string::npos && fullamps[i].find("RealNegSign") != std::string::npos)
	    ampPhasePosRefl[iamp] = fullamps[i];

	}

	// Split by reflectivities and grab contributions for each JPL sum 
	for(int isum=0; isum<nSums; isum++) {
	  string locsumname = ampsumname[isum];
	    
	  if (fullamps[i].find("::" + locsumname) == std::string::npos) continue;

	  if (fullamps[i].find("ImagNegSign") != std::string::npos || fullamps[i].find("RealPosSign") != std::string::npos)
	    ampsumNegRefl[isum].push_back(fullamps[i]);
	      
	  if (fullamps[i].find("ImagPosSign") != std::string::npos || fullamps[i].find("RealNegSign") != std::string::npos)
	    ampsumPosRefl[isum].push_back(fullamps[i]);
	}
    
    
	// second loop over amplitudes to get phase difference names
	for(unsigned int j = i+1; j < fullamps.size(); j++){

	  // leave only the Spring2017_PARA_0::ImagPosSign and Spring2017_PARA_0::ImagNegSign coherent sums
	  if (fullamps[i].find("Spring2017") == std::string::npos || fullamps[j].find("Spring2017") == std::string::npos) continue;      
	  if (fullamps[i].find("UniBG") != std::string::npos || fullamps[j].find("UniBG") != std::string::npos) continue;      
	  if (fullamps[i].find("Real") != std::string::npos || fullamps[j].find("Real") != std::string::npos) continue;      
      
	  // only pair amplitudes in the same coherent sums
	  if (fullamps[i].find("ImagNegSign") != std::string::npos && fullamps[j].find("ImagNegSign") == std::string::npos) continue;
	  if (fullamps[i].find("ImagPosSign") != std::string::npos && fullamps[j].find("ImagPosSign") == std::string::npos) continue;
	    
	  phaseDiffNames.push_back( std::make_pair(fullamps[i], fullamps[j]) );
	  //      std::cout << "PAIRED:\t" << fullamps[i] << "\t" << fullamps[j] << endl; 
	}
      }


      outfile << "TOTAL EVENTS = " << results.intensity().first << " +- " << results.intensity().second << endl;

      /*      
      cout << "Computing intensities of amplitudes [each reaction]" << endl;
      for (unsigned int i = 0; i < fullamps.size(); i++){
	vector<string> useamp;
	useamp.push_back(fullamps[i]);
	if (fullamps[i].find("ImagNegSign") != std::string::npos || fullamps[i].find("ImagPosSign") != std::string::npos) 
	  outfile << "FIT FRACTION " << fullamps[i] << " = " << results.intensity(useamp).first / results.intensity().first <<" +- "<< results.intensity(useamp).second / results.intensity().first <<  endl;
      }


      cout << "Computing phases of amplitudes" << endl;
      for(int i = 1; i < nAmps; i++){
	if(ampPhasePosRefl[i].empty()) continue; //amplitude not represented in the fit
	outfile << "PHASE NegRefl " << amphistname[i] << " = " << std::arg(results.productionParameter(ampPhaseNegRefl[i])) << endl; 
	outfile << "PHASE PosRefl " << amphistname[i] << " = " << std::arg(results.productionParameter(ampPhasePosRefl[i])) << endl;
      }
      */
      

      cout << "Computing intensities of amplitudes [full fit]" << endl;      
      outfile << "FIT FRACTION (full fit) Uniform = " << results.intensity(ampPosRefl[0]).first  / results.intensity().first << " +- "
                << results.intensity(ampPosRefl[0]).second / results.intensity().first << endl;

      for(int i = 1; i < nAmps; i++){
	if(ampPosRefl[i].empty()) continue; //amplitude not represented in the fit
	outfile << "FIT FRACTION (full fit) NegRefl " << amphistname[i] << " = " << results.intensity(ampNegRefl[i]).first / results.intensity().first << " +- "
		<< results.intensity(ampNegRefl[i]).second / results.intensity().first << endl;
	outfile << "FIT FRACTION (full fit) PosRefl " << amphistname[i] << " = " << results.intensity(ampPosRefl[i]).first / results.intensity().first << " +- "
		<< results.intensity(ampPosRefl[i]).second / results.intensity().first << endl;
      }
      
      cout << "Computing intensities of coherent sums [full fit]" << endl;                  
      for(int i = 0; i < nSums; i++){
	if(ampsumPosRefl[i].empty()) continue; //sum not represented in the fit
	outfile << "FIT FRACTION (full fit) NegRefl " << ampsumname[i] << " = " << results.intensity(ampsumNegRefl[i]).first / results.intensity().first << " +- "
		<< results.intensity(ampsumNegRefl[i]).second / results.intensity().first << endl;
	outfile << "FIT FRACTION (full fit) PosRefl " << ampsumname[i] << " = " << results.intensity(ampsumPosRefl[i]).first / results.intensity().first << " +- "
		<< results.intensity(ampsumPosRefl[i]).second / results.intensity().first << endl;
      }
      

      cout << "Computing phase differences" << endl;
      for(unsigned int i = 0; i < phaseDiffNames.size(); i++) {
	pair <double, double> phaseDiff = results.phaseDiff( phaseDiffNames[i].first, phaseDiffNames[i].second );
	outfile << "PHASE DIFF " << phaseDiffNames[i].first << "__" << phaseDiffNames[i].second << " = " << phaseDiff.first << " +- " << phaseDiff.second << endl;
      }

      

      
      outfile.close();
    }

  
  
  // covariance matrix
  vector< vector< double > > covMatrix;
  covMatrix = results.errorMatrix();



    // ************************
    // start the GUI
    // ************************

  if(showGui) {

	  cout << ">> Plot generator ready, starting GUI..." << endl;
	  
	  int dummy_argc = 0;
	  char* dummy_argv[] = {};  
	  TApplication app( "app", &dummy_argc, dummy_argv );
	  
	  gStyle->SetFillColor(10);
	  gStyle->SetCanvasColor(10);
	  gStyle->SetPadColor(10);
	  gStyle->SetFillStyle(1001);
	  gStyle->SetPalette(1);
	  gStyle->SetFrameFillColor(10);
	  gStyle->SetFrameFillStyle(1001);
   
     cout << " Initialized App " << endl;     
	  PlotFactory factory( plotGen );	
     cout << " Created Plot Factory " << endl;
	  PlotterMainWindow mainFrame( gClient->GetRoot(), factory );
     cout << " Main frame created " << endl;
     
	  app.Run();
     cout << " App running" << endl;
  }
    
  return 0;

}
