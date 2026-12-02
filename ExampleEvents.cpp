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
#include <algorithm>

using namespace std;

int main(int argc, char** argv){

    // Load Coincidence File
    const char* coincPrefix = argv[1];
    char coincName[1024];
	sprintf(coincName, "%s.ldat", coincPrefix);

    // Create CoincidenceIterator and Coincidence
    CoincidenceIterator c_iter(coincName);
    Coincidence coinc;

    // Get Energy Spectra
    vector<TH1F*> EnergySpectra = GetChanESCoinc(coincName, 128);

    // Char Peaks
    vector<EnergyPeak> EnergyPeaks = CharEnergyPeaksExp(EnergySpectra, 128, 2, 30000, -1, 15);

    // Process Into Coincidences
    vector<TH1F*> CTs = GetChanCTCoinc(coincName, EnergyPeaks, 128, false);

    // Find The top 4 largest CT Spectra
    std::vector<size_t> idx(CTs.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(),[&](size_t i, size_t j){return CTs[i]->GetEntries() > CTs[j]->GetEntries();});
    size_t n = std::min<size_t>(4, idx.size());
    idx.resize(n);

    // Get Pixel Indixes
    vector<int> selPixels;
    for (size_t PairID : idx) {
        int pixID1, pixID2;
        GetPixelIDs(PairID, pixID1, pixID2);
        selPixels.push_back(pixID1);
        selPixels.push_back(pixID2);
    }

    for (int pixID : selPixels) {cout << pixID << "\n";}

    // // Fill Energy Spectra
    // c_iter.reset();
    // while (c_iter.next(coinc)) {
    //     if (!coinc.coinc1.empty() && !coinc.coinc2.empty()) {}
    // }
}