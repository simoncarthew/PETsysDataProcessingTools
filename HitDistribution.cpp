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

    // Load Energy Spectra
    vector<TH1F*> EnergySpectra = GetChanESCoinc(fileName, 128);

    // Characterize Energy Spectra
    vector<EnergyPeak> EnergyPeaks = CharEnergyPeaksExp(EnergySpectra, 128, 2, 2500);

    // Load Mapping Tables
    vector<pair<int,int>> map_table_1 = LoadPixelMapping();
    vector<pair<int,int>> map_table_2 = FlipTable(map_table_1, 0);

    // Get Hit Distances
    vector<vector<pair<int,int>>> hitDistances = GetHitDistances(fileName, EnergyPeaks, 128, map_table_1, map_table_2);

    // Plot 1D Distributions
    PlotHitDistances1D(hitDistances, "Experiments/HitDistribution/1D");
    PlotHitDistances2D(hitDistances, "Experiments/HitDistribution/2D");

    // Get Global Hit Distances
    vector<pair<int,int>>globHitDistances = GetGlobHitDistances(hitDistances);

    // Plot Global Hit Distances
    PlotHitDistances1D(globHitDistances, "Experiments/HitDistribution/Glob");
    PlotHitDistances2D(globHitDistances, "Experiments/HitDistribution/Glob2D.png");
}