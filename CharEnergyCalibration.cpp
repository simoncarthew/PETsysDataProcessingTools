#include "Tools/Iterators/CoincidenceIterator.h"
#include "Tools/Indexing.h"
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

    // Get Results folder directory
    const char* resDir = argv[1];
    char dataResDir[1024];
    sprintf(dataResDir, "Experiments/EnergyCalibration/%s", resDir);

    // Create Sub Folders
    if (!filesystem::exists(string(dataResDir) + "/CalSpectra/Max/UnCalibrated")){filesystem::create_directories(string(dataResDir) + "/CalSpectra/Max/UnCalibrated");}
    if (!filesystem::exists(string(dataResDir) + "/CalSpectra/Max/Calibrated")){filesystem::create_directories(string(dataResDir) + "/CalSpectra/Max/Calibrated");}
    if (!filesystem::exists(string(dataResDir) + "/CalFunctions/Max")){filesystem::create_directories(string(dataResDir) + "/CalFunctions/Max");}
    if (!filesystem::exists(string(dataResDir) + "/PeakPositions/Max")){filesystem::create_directories(string(dataResDir) + "/PeakPositions/Max");}

    // Source Names
    vector<string> Sources = {"L", "Na"};

    // Load all data Files
    vector<const char*> SourceFiles;
    for (int i = 2; i < Sources.size() + 2; i++) {
        const char* filePrefix = argv[i];
        SourceFiles.push_back(filePrefix);
    }

    // Get Summed Argument
    bool sumCalibration = false;
    if (argc > 4) {
        if (string(argv[4]) == "--sum") {
            sumCalibration = true;
        }
    }

    // Initialize Global and Channel Calibration Points
    vector<vector<pair<EnergyPeak,int>>> chanCalPoints(128);

    // Iterate over all Source Files
    for (int i = 0; i < Sources.size(); i++) {
        
        // Create FileName
        char fileName[1024];
	    sprintf(fileName, "%s.ldat", SourceFiles[i]);

        // Create Directories
        string spectraDir = string(dataResDir) + "/CalSpectra/Max/UnCalibrated/" + Sources[i];
        if (!filesystem::exists(spectraDir)){filesystem::create_directories(spectraDir);}

        // Get Energy Spectra
        vector<TH1F*> chanEnergySpectra = GetChanESCoinc(fileName, 128);
        
        // Get Calibration Points and EnergyPeaks
        vector<vector<EnergyPeak>> chanEnergyPeaks = GetCalPoints(chanEnergySpectra, chanCalPoints, Sources[i]);

        // Plot Energy Spectra
        PlotEnergySpectra(chanEnergySpectra, chanEnergyPeaks, spectraDir, "", "Energy (QDC Units)", 0, {}, false);
    }

    // Fit Energy Calibration Functions
    vector<vector<double>> chanFuncParams = FitEnergyCalFunctions(chanCalPoints, "", 1000);

    // Plot Energy Calibration Functions
    PlotCalibrationFunctions(chanFuncParams, chanCalPoints, "", string(dataResDir) + "/CalFunctions/Max");
    
    // Characterize Channel Calibrated Spectra
    for (int i = 0; i < Sources.size(); i++) {

        // Get Calibrated Energy Spectra
        char fileName[1024];
        sprintf(fileName, "%s.ldat", SourceFiles[i]);
        vector<TH1F*> CalEnergySpectra = GetChanESCoinc(fileName, 128, "", false, chanFuncParams, 1500, 300);

        // Characterize and Plot Calibrated Energy Spectra
        if (Sources[i] == "L") {

            // Characterize Energy SPectra
            vector<vector<EnergyPeak>> EnergyPeaks;
            for (TH1F* ES : CalEnergySpectra) {
                EnergyPeaks.push_back(CharEnergyPeaks(ES, 3, 10, 1000));
            }

            // Plot Calibrated EnergySpectra
            PlotEnergySpectra(CalEnergySpectra, EnergyPeaks,  string(dataResDir) + "/CalSpectra/Max/Calibrated/" + Sources[i], "", "Energy (keV)");

            // Plot Calibrated Peak Position Errors
            for (int i = 2; i >= 0 ; i--) {
                int peakEnergy = L_Peaks[i];
                TH1F* hPeakPositions = new TH1F("hPeakPositions", Form("Calibrated Energy Spectra Peak Position Error: %dkeV; %d - Peak Position (keV)); Counts", peakEnergy, peakEnergy), 100, -20, 20);
                TCanvas* cPeakPositions = new TCanvas("cPeakPositions", Form("Calibrated Energy Spectra Peak Position Error: %dkeV", peakEnergy), 800, 600);
                for (vector<EnergyPeak> peak : EnergyPeaks) {
                    hPeakPositions->Fill(peakEnergy - peak[i].peakPos);
                }
                cPeakPositions->cd(); hPeakPositions->Draw("HIST");
                cPeakPositions->Update();
                cPeakPositions->SaveAs((string(dataResDir) + "/PeakPositions/Max/PeakPositionError_" + to_string(peakEnergy) + ".png").c_str());
            }

        } else {

            // Characterize Energy SPectra
            vector<EnergyPeak> EnergyPeaks = CharEnergyPeaksExp(CalEnergySpectra, 128, 20, 2500, 511);
            
            // Plot Calibrated EnergySpectra
            PlotEnergySpectra(CalEnergySpectra, EnergyPeaks,  string(dataResDir) + "/CalSpectra/Max/Calibrated/" + Sources[i], "", "Energy (keV)");

            // Plot Calibrated Peak Position Errors
            TH1F* hPeakPositions = new TH1F("hPeakPositions", Form("Calibrated Spectra 511keV Peak Position Error; 511 - Peak Position (keV)); Counts"), 100, -50, 50);
            TCanvas* cPeakPositions = new TCanvas("cPeakPositions", "Calibrated Spectra 511keV Peak Position Error", 800, 600);
            for (EnergyPeak peak : EnergyPeaks) {
                hPeakPositions->Fill(511 - peak.peakPos);
            }
            cPeakPositions->cd(); hPeakPositions->Draw("HIST");
            cPeakPositions->Update();
            cPeakPositions->SaveAs((string(dataResDir) + "/PeakPositions/Max/PeakPositionError_511.png").c_str());
        }
    }

    // Write Energy Calibration Functions
    vector<vector<string>> strChanFuncParam = DoubleDataToString(chanFuncParams);
    WriteCSV(strChanFuncParam, string(dataResDir) + "/CalibrationParameters.csv");

    // Summed Energy Calibration
    if (sumCalibration) {

        // Create Sub Folders
        if (!filesystem::exists(string(dataResDir) + "/CalSpectra/Sum/UnCalibrated")){filesystem::create_directories(string(dataResDir) + "/CalSpectra/Sum/UnCalibrated");}
        if (!filesystem::exists(string(dataResDir) + "/CalSpectra/Sum/Calibrated")){filesystem::create_directories(string(dataResDir) + "/CalSpectra/Sum/Calibrated");}
        if (!filesystem::exists(string(dataResDir) + "/CalFunctions/Sum")){filesystem::create_directories(string(dataResDir) + "/CalFunctions/Sum");}
        if (!filesystem::exists(string(dataResDir) + "/PeakPositions/Sum")){filesystem::create_directories(string(dataResDir) + "/PeakPositions/Sum");}

        // Get module mapping tables
        vector<pair<int,int>> map_table_1 = LoadPixelMapping();
        vector<pair<int,int>> map_table_2 = FlipTable(map_table_1, 0);

        // Initialize Summed Calibration Points
        vector<vector<pair<EnergyPeak,int>>> sumCalPoints(128);

        // Iterate over all Source Files
        for (int i = 0; i < Sources.size(); i++) {

            // Create FileName
            char fileName[1024];
            sprintf(fileName, "%s.ldat", SourceFiles[i]);

            // Create Directories
            string spectraDir = string(dataResDir) + "/CalSpectra/Sum/UnCalibrated/" + Sources[i];
            if (!filesystem::exists(spectraDir)){filesystem::create_directories(spectraDir);}

            // Get Energy Spectra
            vector<TH1F*> sumEnergySpectra = GetChanESCoinc(fileName, 128, "Summed Energy Spectra", false, chanFuncParams, 1500, 200, map_table_1);
            
            // Get Calibration Points and EnergyPeaks
            vector<vector<EnergyPeak>> sumEnergyPeaks = GetCalPoints(sumEnergySpectra, sumCalPoints, Sources[i], false, 1000, 20, 1.0, 1.0, 0.08, " ");

            // Plot Energy Spectra
            PlotEnergySpectra(sumEnergySpectra, sumEnergyPeaks, spectraDir, "", "Energy (Summed Units)", 0, {}, false);
        }

        // Plot Summed Calibration Function
        for (int i = 0; i < sumCalPoints.size(); i++) {
            PlotSumCalibrationFunction(sumCalPoints[i], "", string(dataResDir) + "/CalFunctions/Sum/CalFunc_" + to_string(i) + ".png");
        }
        
    }
}