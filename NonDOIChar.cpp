#include "Tools/Iterators/CoincidenceIterator.h"
#include "Tools/Energy.h"
#include "Tools/Timing.h"
#include "Tools/Indexing.h"
#include "Tools/Plotting.h"
#include <iostream>

// ROOT Imports
#include <TFile.h>
#include <TTree.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TF1.h>
#include <TSpectrum.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TGraphErrors.h>
#include <TApplication.h>

// Imports
#include <utility>
#include <filesystem>
#include <fstream>
#include <algorithm>

// Constants
// constexpr int PixPerModule = 64;
constexpr int NumPixels = 128;
constexpr int minEnergyEntries = 5000;
constexpr int minTimingEntries = 250;

/* SCRIPT DESCRIPTION 
A module characterization script
    - calculate the energy resolution of every pixel
    - calculate the CTR of every pixel pair
    - plot distribution ER's
    - plot distribution of CTR's
    - return the variables as a module characterization
*/

struct Chars
{
    float CTR;
    float ER1;
    float ER2;
};


Chars ModuleChar(const char* filePrefix, bool multiplex, const char* dataResDir, std::string Name, vector<vector<double>> calFuncParams){

    // Create Directories
    if (!filesystem::exists(string(dataResDir) + "/TimeResolution")){filesystem::create_directories(string(dataResDir) + "/TimeResolution");}
    if (!filesystem::exists(string(dataResDir) + "/EnergySpectra")){filesystem::create_directories(string(dataResDir) + "/EnergySpectra");}
    if (!filesystem::exists(string(dataResDir) + "/CTSpectra")){filesystem::create_directories(string(dataResDir) + "/CTSpectra");}
    if (!filesystem::exists(string(dataResDir) + "/Fit")){filesystem::create_directories(string(dataResDir) + "/Fit");}
    if (!filesystem::exists(string(dataResDir) + "/Count")){filesystem::create_directories(string(dataResDir) + "/Count");}
    if (!filesystem::exists(string(dataResDir) + "/EnergyResolution")){filesystem::create_directories(string(dataResDir) + "/EnergyResolution");}

    // Create the dataFileName
    char fileName[1024];
	sprintf(fileName, "%s.ldat", filePrefix);
    
    // Create CoincidenceIterator and Coincidence
    CoincidenceIterator c_iter(fileName);
    Coincidence coinc;

    // Coincidence Counters
    int TotalCoincs = 0;
    int TotalValidCoincs = 0;

    // Get module mapping tables
    vector<pair<int,int>> map_table_1 = LoadPixelMapping();
    vector<pair<int,int>> map_table_2 = FlipTable(map_table_1, 0);

    // Set Energy Spectra Parameters
    int esMax = 50;
    int esBins = 200;
    int peakFitWidth = 2;
    string SpectraUnits = "Energy (QDC Units)";
    float peakEstPosition = -1;
    float minPeakPos = 15;
    if (!(calFuncParams.empty())) {
        esMax = 1500;
        esBins = 300;
        peakFitWidth = 15;
        SpectraUnits = "Energy (keV)";
        peakEstPosition = 511;
        float minPeakPos = -1;
    }

    // Get Energy Spectra
    // vector<TH1F*> EnergySpectra = GetChanESCoinc(fileName, 128, "", false, calFuncParams, esMax, esBins, map_table_1);
    vector<TH1F*> EnergySpectra = GetChanESCoinc(fileName, 128, "", false, calFuncParams, esMax, esBins, {});

    // Split ES into Modules
    vector<TH1F*> Module1ES(EnergySpectra.begin() + 0, EnergySpectra.begin() + 64);
    vector<TH1F*> Module2ES(EnergySpectra.begin() + 64, EnergySpectra.begin() + 128);

    // Characterize Energy Spectra
    vector<EnergyPeak> Module1Peaks = CharEnergyPeaksExp(Module1ES, 64, peakFitWidth, minEnergyEntries, peakEstPosition, minPeakPos);
    vector<EnergyPeak> Module2Peaks = CharEnergyPeaksExp(Module2ES, 64, peakFitWidth, minEnergyEntries, peakEstPosition, minPeakPos);

    // Combine Energy Spectra
    vector<EnergyPeak> EnergyPeaks = Module1Peaks;
    EnergyPeaks.insert(EnergyPeaks.end(), Module2Peaks.begin(), Module2Peaks.end());

    // Get Coincidence Timing Spectra
    // vector<TH1F*> CoincTimingSpectra = GetChanCTCoinc(fileName, EnergyPeaks, 128, multiplex, "", 1000, 100, calFuncParams, map_table_1);
    vector<TH1F*> CoincTimingSpectra = GetChanCTCoinc(fileName, EnergyPeaks, 128, multiplex, "", 400, 60, calFuncParams, {});

    // Characterize Coincidence Timing Spectra
    vector<CT> CTs = CharCTs(CoincTimingSpectra, minTimingEntries, 300);

    // Plot Distribution of Pixel Pair Offsets
    PlotPairOffsets(CTs, "Distribution of Corrected Pixel Pair Coincidence Timing Spectrum Means", string(dataResDir) + "/TimeResolution/TimeOffsets.png", 800, 600, -400, 400, "#mu_{ij}^{corr} (ps)");

    // Plot the CTR distribution
    float CTR = PlotCTR(CTs, Name + ": Distributions of Coincidence Timing Resolutions", string(dataResDir) + "/TimeResolution/CTR.png");
    cout << "Coincidence Timing Resolution: " << CTR << "(ps)\n";

    // Plot the ER distribution
    pair<float, float> CharER_1 = CharEnergyResolution(Module1Peaks, 25, 5, {5,30});
    float ER1 = PlotEnergyResolution(Module1Peaks, "Distribution of Pixel Energy Resolutions: Module 1", string(dataResDir) + "/EnergyResolution/1D_ER1.png", CharER_1.first, CharER_1.second, true, {5,35});
    cout << "Energy Resolution (Module 1): " << ER1 << " %\n";

    pair<float, float> CharER_2 = CharEnergyResolution(Module2Peaks, 25, 5, {5,30});
    float ER2 = PlotEnergyResolution(Module2Peaks,"Distribution of Pixel Energy Resolutions: Module 2", string(dataResDir) + "/EnergyResolution/1D_ER2.png", CharER_2.first, CharER_2.second, true, {5,35});
    cout << "Energy Resolution (Module 2): " << ER2 << " %\n";

    PlotEnergyResolution(Module1Peaks, Module2Peaks, "", string(dataResDir) + "/EnergyResolution/1D_ER.png", CharER_1.first, CharER_1.second, CharER_2.first, CharER_2.second, true, {3,35});

    // Plot the ER vs Position
    PlotEnergyResolutionPosition(Module1Peaks, map_table_1, 1, "", string(dataResDir) + "/EnergyResolution/2D_ER1.png");
    PlotEnergyResolutionPosition(Module2Peaks, map_table_2, 2, "", string(dataResDir) + "/EnergyResolution/2D_ER2.png");

    // Plot the CTR vs position
    PlotCTRPosition(CTs, map_table_1, map_table_2, "", string(dataResDir) + "/TimeResolution/CTRvsPos");
    
    // Plot the Energy Spectra
    PlotEnergySpectra(Module1ES, Module1Peaks, string(dataResDir) + "/EnergySpectra", Name + ": Energy Spectrum", SpectraUnits, 1, map_table_1);
    PlotEnergySpectra(Module2ES, Module2Peaks, string(dataResDir) + "/EnergySpectra", Name + ": Energy Spectrum", SpectraUnits, 2, map_table_2);

    // Plot the Coincidence Timing Spectra
    PlotCTSpecta(CoincTimingSpectra, CTs, Name + ": Coincidence Timing Spectrum", string(dataResDir) + "/CTSpectra", minTimingEntries);

    // Get the Flood Maps
    vector<vector<vector<int>>> floodMaps = GetPixelCountsCoinc2D(fileName, map_table_1, map_table_2, EnergyPeaks, calFuncParams);

    // Flip Appropriate flood Map
    floodMaps[5] = FlipFloodMap(floodMaps[1], 0);

    // Plot FloodMaps
    PlotPixelCounts2D(floodMaps[0], "Flood Map: Module 1", string(dataResDir) + "/Count/Module1_FloodMap.png");
    PlotPixelCounts2D(floodMaps[1], "Flood Map: Module 2", string(dataResDir) + "/Count/Module2_FloodMap.png");

    // Plot Flood Quality
    PlotCharPeakFitQuality(Module1Peaks, string(dataResDir) + "/Fit/Fit1");
    PlotCharPeakFitQuality(Module2Peaks, string(dataResDir) + "/Fit/Fit2");
    PlotERvsFitQuality(Module1Peaks, string(dataResDir) + "/Fit/ERvsFit1");
    PlotERvsFitQuality(Module2Peaks, string(dataResDir) + "/Fit/ERvsFit2");

    // Get Channel Counts and PLot
    vector<TH1F*> hCounts = GetChannelCountsCoinc(fileName);
    PlotChannelCounts(hCounts, string(dataResDir) + "/Count/ChannelCounts.png");

    // Clean Up Memory
    for (TH1F* h : EnergySpectra) delete h;
    for (TH1F* h : CoincTimingSpectra) delete h;

    return {CTR, ER1, ER2};
}

int main(int argc, char** argv){

    // Modules Results 
    std::vector<Chars> gModuleResults; 

    // Get file name
    const char* filePrefix = argv[1];
    char fileName[1024];
	sprintf(fileName, "%s.ldat", filePrefix);

    // Create Results folder directory
    const char* resDir = argv[2];
    char dataResDir[1024];
    sprintf(dataResDir, "Experiments/NonDOIChar/%s", resDir);

    // Get the Energy Calibration File
    vector<vector<double>> chanFuncParams = {};
    string ecalFile = "";
    if (argc > 3) {
        ecalFile = string(argv[3]);
    }
    vector<vector<string>> strChanFuncParams = ReadCSV(ecalFile);
    chanFuncParams = StringDataToDouble(strChanFuncParams);

    // Characterize Module
    Chars results = ModuleChar(filePrefix, false, dataResDir, "NonDOI_LYSO", chanFuncParams);

    // Results
    cout << "Energy Resolution (Module 1): " << results.ER1 << "%\n";
    cout << "Energy Resolution (Module 2): " << results.ER2 << "%\n";
    cout << "Coincidence Timing Resolution: " << results.CTR << "ps\n";
}