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

    // Load Groups File
    const char* groupPrefix = argv[1];
    char groupName[1024];
	sprintf(groupName, "%s.ldat", groupPrefix);

    // Load Coincidence File
    const char* coincPrefix = argv[2];
    char coincName[1024];
	sprintf(coincName, "%s.ldat", coincPrefix);

    // Get Results Folder Name
    const char* resDir = argv[3];
    char dataResDir[1024];
    sprintf(dataResDir, "Experiments/GroupsVSCoincs/%s", resDir);

    // Create Directories
    if (!filesystem::exists(string(dataResDir) + "/GroupEnergySpectra")){filesystem::create_directories(string(dataResDir) + "/GroupEnergySpectra");}
    if (!filesystem::exists(string(dataResDir) + "/CoincEnergySpectra")){filesystem::create_directories(string(dataResDir) + "/CoincEnergySpectra");}

    // Load Group Energy Spectra
    vector<TH1F*> GroupEnergySpectra = GetChanESGroup(groupName, 128);

    // Load Coinc Energy Spectra
    vector<TH1F*> CoincEnergySpectra = GetChanESCoinc(coincName, 128);

    // Empty Energy Peaks
    vector<EnergyPeak> EnergyPeaks(128, {-1, -1, -1, -1, -1, -1, {}, "", -1, -1});

    // Plot Group Energy Spectra
    PlotEnergySpectra(GroupEnergySpectra, EnergyPeaks, string(dataResDir) + "/GroupEnergySpectra");

    // Plot Coinc Energy Spectra
    PlotEnergySpectra(CoincEnergySpectra, EnergyPeaks, string(dataResDir) + "/CoincEnergySpectra");
}