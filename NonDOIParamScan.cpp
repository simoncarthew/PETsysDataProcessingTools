#include "Tools/Iterators/CoincidenceIterator.h"
#include "Tools/Indexing.h"
#include "Tools/Plotting.h"
#include "Tools/Energy.h"
#include "Tools/Timing.h"
#include <filesystem>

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
#include <TLegend.h>

using namespace std;
namespace fs = std::filesystem;

int main(int argc, char** argv){

    // Create Results folder directory
    const char* resDir = argv[1];
    char dataResDir[1024];
    sprintf(dataResDir, "Experiments/NonDOIParamScan/%s", resDir);

    // Global Metrics
    vector<float> ERs_1;
    vector<float> ER_Sigmas_1;
    vector<float> ERs_2;
    vector<float> ER_Sigmas_2;
    vector<float> ED_Steps;

    // Loop Over All Run Files
    int argIndex = 2;
    while (argv[argIndex] != nullptr) {

        // Load Coincidence File
        const char* filePrefix = argv[argIndex];
        char fileName[1024];
        sprintf(fileName, "%s.ldat", filePrefix);

        // Create Index File
        char indexFile[1024];
        sprintf(indexFile, "%s.lidx", filePrefix);  

        // Create Coincidence iterator
        CoincidenceIterator c_iter(fileName, indexFile);

        // Create Results Folders
        vector<ScanStep> scanSteps = c_iter.GetScanSteps();
        vector<string> stepFolders;
        for (ScanStep step : scanSteps) {
            
            // Create Step Folder Path
            string step_folder = (string(dataResDir) + "/" + to_string(static_cast<int>(step.step1)) + "_" + to_string(static_cast<int>(step.step2)));
            stepFolders.push_back(step_folder);

            // Create Necessary Directories
            fs::create_directories(step_folder + string("/EnergySpectra"));
            fs::create_directories(step_folder + string("/CTSpectra"));

            // Save Step Valies
            ED_Steps.push_back(step.step1);
        }

        // Set Constants
        int minEnergyEntries = 2000;
        int minTimingEntries = 250;

        // Get module mapping tables
        vector<pair<int,int>> map_table_1 = LoadPixelMapping();
        vector<pair<int,int>> map_table_2 = FlipTable(map_table_1, 0);

        // Read All Energy Spectra
        vector<vector<TH1F*>> EnergySpectra = GetChanESCoincParam(fileName, indexFile, 128);
        vector<vector<TH1F*>> Module1ES;
        vector<vector<TH1F*>> Module2ES;

        // Characterize Energy Spectra
        vector<vector<EnergyPeak>> EnergyPeaks;
        vector<vector<EnergyPeak>> Module1Peaks;
        vector<vector<EnergyPeak>> Module2Peaks;
        for (const vector<TH1F*> &es : EnergySpectra) {

            // Split Energy Spectra Into Modules
            vector<TH1F*> es1(es.begin() + 0, es.begin() + 64);
            vector<TH1F*> es2(es.begin() + 64, es.begin() + 128);

            vector<EnergyPeak> ep1 = CharEnergyPeaksExp(es1, 64, 2, minEnergyEntries);
            vector<EnergyPeak> ep2 = CharEnergyPeaksMixGaus(es2, 64, 2, minEnergyEntries);

            // Append Module Energy Peaks and Spectra
            Module1Peaks.push_back(ep1);
            Module2Peaks.push_back(ep2);
            Module1ES.push_back(es1);
            Module2ES.push_back(es2);


            // Append global energy peaks
            ep1.insert(ep1.end(), ep2.begin(), ep2.end());
            EnergyPeaks.push_back(ep1);
        }

        // Read All Coincidence Timing Spectra
        vector<vector<TH1F*>> CoincTimingSpectra = GetChanCTCoincParam(fileName, indexFile, EnergyPeaks, 128, false);

        // Characterize Coincidence Timing Spectra
        vector<vector<CT>> CTs;
        for (const vector<TH1F*> &spectra : CoincTimingSpectra) {
            vector<CT> ct = CharCTs(spectra, minTimingEntries, 300);
            CTs.push_back(ct);
        }

        // Iterate Over All Parameters
        for (int i = 0 ; i < scanSteps.size(); i ++){
            
            // Plot Energy Spectra
            // PlotEnergySpectra(Module1ES[i], Module1Peaks[i], stepFolders[i] + "/EnergySpectra", "Energy Spectrum", "Energy (QDC Units)", 1, map_table_1);
            // PlotEnergySpectra(Module2ES[i], Module2Peaks[i], stepFolders[i] + "/EnergySpectra", "Energy Spectrum", "Energy (QDC Units)", 2, map_table_2);

            // Characterize Energy Resolutions
            pair<float, float> CharER_1 = CharEnergyResolution(Module1Peaks[i]);
            pair<float, float> CharER_2 = CharEnergyResolution(Module2Peaks[i]);

            // Plot Energy Resolution
            float ER1 = PlotEnergyResolution(Module1Peaks[i], "Distribution of Pixel Energy Resolutions: Module 1", stepFolders[i] + "/ER1.png", CharER_1.first, CharER_1.second);
            float ER2 = PlotEnergyResolution(Module2Peaks[i], "Distribution of Pixel Energy Resolutions: Module 2", stepFolders[i] + "/ER2.png", CharER_2.first, CharER_2.second);

            // Plot Energy Resolution Vs Position
            PlotEnergyResolutionPosition(Module1Peaks[i], map_table_1, 1, "", stepFolders[i] + "/ERvsPos1.png");
            PlotEnergyResolutionPosition(Module2Peaks[i], map_table_2, 2, "", stepFolders[i] + "/ERvsPos2.png");

            // Plot Coincidence Timing SPectra
            // PlotCTSpecta(CoincTimingSpectra[i], "Coincidence Timing Spectrum", stepFolders[i] + "/CTSpectra", minTimingEntries);

            // Plot Coincidence Timing Resolution
            PlotCTR(CTs[i], "Distributions of Coincidence Timing Resolutions", stepFolders[i] + "/CTR.png");

            // Plot CTR vs Position
            PlotCTRPosition(CTs[i], map_table_1, map_table_2, "", stepFolders[i] + "/CTRvsPos");

            // Fill Global Metrics
            ERs_1.push_back(CharER_1.first);
            ER_Sigmas_1.push_back(CharER_1.second);
            ERs_2.push_back(CharER_2.first);
            ER_Sigmas_2.push_back(CharER_2.second);
        }

        // Next Argument File
        argIndex += 1;
    }

    // Select Global Metric Range
    int start = 1;
    int end = ED_Steps.size() - 1;
    ERs_1 = vector<float>(ERs_1.begin() + start, ERs_1.begin() + end);
    ERs_2 = vector<float>(ERs_2.begin() + start, ERs_2.begin() + end);
    ER_Sigmas_1 = vector<float>(ER_Sigmas_1.begin() + start, ER_Sigmas_1.begin() + end);
    ER_Sigmas_2 = vector<float>(ER_Sigmas_2.begin() + start, ER_Sigmas_2.begin() + end);
    ED_Steps = vector<float>(ED_Steps.begin() + start, ED_Steps.begin() + end);

    // Plot ER vs Discriminator Threshold
    TCanvas *cERvsED = new TCanvas("c","Energy Resolution Vs Energy Discriminator Threshold",800,600);
    cERvsED->cd();

    // Create Graphs
    TGraphErrors *gER1 = new TGraphErrors(ED_Steps.size(), ED_Steps.data(), ERs_1.data(), nullptr, ER_Sigmas_1.data());
    TGraphErrors *gER2 = new TGraphErrors(ED_Steps.size(), ED_Steps.data(), ERs_2.data(), nullptr, ER_Sigmas_2.data());

    // Set Title
    gER1->SetTitle("Energy Resolution vs Energy Discriminator Threshold;Energy Discriminator Threshold (Arb Units);Energy Resolution (%)");

    // Customize Markers
    gER1->SetMarkerStyle(20);
    gER1->SetLineColor(kBlue);
    gER1->SetMarkerColor(kBlue);

    gER2->SetMarkerStyle(21);
    gER2->SetLineColor(kRed);
    gER2->SetMarkerColor(kRed);

    // Set Minimum and Maximum Y Value
    gER1->SetMinimum(5);
    gER1->SetMaximum(30);

    // Draw Module One
    gER1->Draw("APL");

    // Draw Module 2
    gER2->Draw("PL SAME");

    // Add Legend
    TLegend *leg = new TLegend(0.72, 0.72, 0.88, 0.88);
    leg->AddEntry(gER1, "Module 1: LYSO", "lp");
    leg->AddEntry(gER2, "Module 2: BGO", "lp");
    leg->Draw();

    // Save Plot
    cERvsED->Update();
    cERvsED->SaveAs(Form("%s/ERvsED.png", dataResDir));
}