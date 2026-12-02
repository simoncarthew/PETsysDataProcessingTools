#include "Tools/Iterators/CoincidenceIterator.h"
#include "Tools/Indexing.h"
#include "Tools/Imaging.h"
#include "Tools/Plotting.h"
#include "Tools/Timing.h"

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
#include <fstream>
#include <iostream>
#include <iomanip>

using namespace std;

int main(int argc, char** argv){
    
    // Load Coincidence File
    const char* filePrefix = argv[1];
    char fileName[1024];
	sprintf(fileName, "%s.ldat", filePrefix);

    // Load Mapping Tables
    vector<pair<int,int>> map_table_1 = LoadPixelMapping();
    vector<pair<int,int>> map_table_2 = FlipTable(map_table_1, 0);

    // Convert Maps To Position Table
    // vector<Position> positionTable1 = CreatePositionMap(map_table_1, {-109.4 / 2, 0, 0});
    // vector<Position> positionTable2 = CreatePositionMap(map_table_2, {109.4 / 2, 0, 0});

    vector<Position> positionTable1 = CreatePositionMap(map_table_1, {-16.5 / 2, 0, 0});
    vector<Position> positionTable2 = CreatePositionMap(map_table_2, {16.5 / 2, 0, 0});


    // Get Energy Spectra
    vector<TH1F*> EnergySpectra = GetChanESCoinc(fileName, 128);

    // Characterize Energy Spectra
    vector<EnergyPeak> EnergyPeaks = CharEnergyPeaksExp(EnergySpectra, 128, 2, 2500);

    // Get LORs
    vector<LOR> LORs = GetLORs(fileName, positionTable1, positionTable2, EnergyPeaks);

    // Plot LORs
    Plot3DLORs(LORs, "Experiments/Position/Close/3DLORs.png");
    Plot2DLORs(LORs, "Experiments/Position/Close/2DLORs.png", 109.4 /2);
    PlotS(LORs, "Experiments/Position/Close/S.png");
    PlotTheta(LORs, "Experiments/Position/Close/Theta.png");
    PlotSinogram(LORs, "Experiments/Position/Close/Sinogram.png");

    // Flood Maps for Reference
    vector<vector<vector<int>>> floodMaps = GetFloodMapsCoinc(fileName, EnergyPeaks, 16);
    floodMaps[5] = FlipFloodMap(floodMaps[5], 0);
    PlotFloodMap(floodMaps[1], "Flood Map: Module 1", "Experiments/Position/Close/Module1_FloodMap.png");
    PlotFloodMap(floodMaps[5], "Flood Map: Module 2", "Experiments/Position/Close/Module2_FloodMap.png");

    // Save List Mode
    SaveListMode(LORs, "Experiments/Position/Close/ListModeData.csv");
}