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

    // Get File Name
    const char* filePrefix = argv[1];
    char fileName[1024];
	sprintf(fileName, "%s.ldat", filePrefix);

    // Get Results Folder Name
    const char* resDir = argv[2];
    char dataResDir[1024];
    sprintf(dataResDir, "Experiments/MaxHitVSTime/%s", resDir);
    if (!filesystem::exists(string(dataResDir))){filesystem::create_directories(string(dataResDir));}

    // Get the Energy Calibration File
    int esMax = 35;
    int esBins = 140;
    int peakFitWidth = 2;
    pair<int,int> plotLim = {15,27};
    vector<vector<double>> chanFuncParams = {};
    string ecalFile = "";
    if (argc > 3) {
        ecalFile = string(argv[3]);
        esMax = 1500;
        esBins = 300;
        peakFitWidth = 20;
        plotLim = {200,650};
    }
    vector<vector<string>> strChanFuncParams = ReadCSV(ecalFile);
    chanFuncParams = StringDataToDouble(strChanFuncParams);

    // Get Summing
    vector<pair<int,int>> pixelMap = {};
    if (argc > 4) {
        if (string(argv[4]) == "--sum") {
            pixelMap = LoadPixelMapping();
        }
    }

    // Get Energy Spectra
    vector<TH1F*> EnergySpectra = GetChanESCoinc(fileName, 128, "", false, chanFuncParams, esMax, esBins, pixelMap);

    // Char Energy Spectra
    vector<EnergyPeak> EnergyPeaks = CharEnergyPeaksExp(EnergySpectra, 128, peakFitWidth, 2500);

    // Get Coincidence Timing SPectra
    vector<TH1F*> CTSpectra = GetChanCTCoinc(fileName, EnergyPeaks, 128, false, "", 1000, 100, chanFuncParams, pixelMap);

    // Characterize CT Spectra
    vector<CT> CTs = CharCTs(CTSpectra, 250);

    // Create CoincidenceIterator and Coincidence
    CoincidenceIterator c_iter(fileName);
    Coincidence coinc;

    // Initialize Scatter Plot
    TCanvas* cMaxHitEvsTime = new TCanvas("cERvsFit_PVal", "", 900, 600);
    TH2F* hMaxHitEvsTime = new TH2F("hMaxHitEvsTime",
    "Minimum MaxHit Energy vs Time Difference;Time Difference (|Channel Offset - (t1 - t2)|);Max Hit Energy (keV)",
    int(10000/4), 0, 10000, 
    int((plotLim.second - plotLim.first)/4), plotLim.first, plotLim.second);

    // Loop over every coincidence
    while (c_iter.next(coinc)) {
        
        // Get Max Hit ID
        int maxHitID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
        int maxHitID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);

        // Get Relavant Eneries
        float selE1;
        float selE2;
        float maxHitE1;
        float maxHitE2;
        if (!(chanFuncParams.empty())) {
            maxHitE1 = RealEnergy(coinc.coinc1.front().e, chanFuncParams[maxHitID1]);
            maxHitE2 = RealEnergy(coinc.coinc2.front().e, chanFuncParams[maxHitID2]);
            if (!(pixelMap.empty())) {

                // Summed Calibrated Energy
                selE1 = RealEnergy(coinc.coinc1.front().e, chanFuncParams[maxHitID1]);
                selE2 = RealEnergy(coinc.coinc2.front().e, chanFuncParams[maxHitID2]);
                SumSurrHits(coinc, selE1, selE2, chanFuncParams, pixelMap);

            } else {

                // Calibrated Energy
                selE1 = RealEnergy(coinc.coinc1.front().e, chanFuncParams[maxHitID1]);
                selE2 = RealEnergy(coinc.coinc2.front().e, chanFuncParams[maxHitID2]);

            }
        } else {

            // Uncalibrated Energy
            maxHitE1 = coinc.coinc1.front().e;
            maxHitE2 = coinc.coinc2.front().e;
            selE1 = coinc.coinc1.front().e;
            selE2 = coinc.coinc2.front().e;

        }

        // // Get Pair ID
        int pairID = GetPixelPairID(maxHitID1, maxHitE2);
        float ctOffset = CTs[pairID].mean;

        // Get Absolute Time Difference
        float AbsTD = abs(ctOffset - (coinc.coinc1.front().time - coinc.coinc2.front().time));

        // Check Valid Coincidence
        bool Valid = CheckValidCoinc(EnergyPeaks[maxHitID1], EnergyPeaks[maxHitID2], selE1, selE2);

        // Add Point To the Scatter Plot
        if (Valid) {
            hMaxHitEvsTime->Fill(AbsTD, min(maxHitE1, maxHitE2));
        }
    }


    // Set Title and Style
    hMaxHitEvsTime->SetTitle("Minimum MaxHit Energy vs Time Difference;Time Difference (| Channel Offset - (t1 - t2)|);Max Hit Energy (keV)");
    hMaxHitEvsTime->SetMarkerStyle(20);
    hMaxHitEvsTime->SetMarkerSize(1.2);

    // Plot
    cMaxHitEvsTime->cd();
    hMaxHitEvsTime->Draw("COLZ");

    // Save
    cMaxHitEvsTime->SaveAs((string(dataResDir) + "/MaxHitEvsTime.png").c_str());

}