#include "Tools/Iterators/CoincidenceIterator.h"
#include "Tools/Indexing.h"
#include "Tools/Plotting.h"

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

using namespace std;

int main(int argc, char** argv){
    
    // Load Coincidence File
    const char* filePrefix = argv[1];
    char fileName[1024];
	sprintf(fileName, "%s.ldat", filePrefix);

    // Create CoincidenceIterator and Coincidence
    CoincidenceIterator c_iter(fileName);
    Coincidence coinc;

    // Set Constants 
    int minEnergyEntries = 2500;
    int minTimingEntries = 500;

    // Load Mapping Tables
    vector<pair<int,int>> map_table_1 = LoadPixelMapping();
    vector<pair<int,int>> map_table_2 = FlipTable(map_table_1, 0);

    // Pixel Count Table
    vector<vector<int>> PairCount(128, vector<int>(128));

    // Get Energy Spectra
    vector<TH1F*> EnergySpectra = GetChanESCoinc(fileName, 128, "", false, {}, 50, 250);

    // Characterize Energy Spectra
    vector<EnergyPeak> EnergyPeaks = CharEnergyPeaksExp(EnergySpectra, 128, 2, minEnergyEntries);

    // Loop through all coincidences
    while (c_iter.next(coinc)) {

        // Get pixel IDs
        int pix_id1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
        int pix_id2 = ChannelToPixel2Mod(coinc.coinc2.front().id);

        // Energy Windowing
        if (CheckValidCoinc(EnergyPeaks[pix_id1], EnergyPeaks[pix_id2], coinc.coinc1.front().e, coinc.coinc2.front().e)){

            // Add coincidences to relative pair count
            PairCount[pix_id1][pix_id2] += 1;
            PairCount[pix_id2][pix_id1] += 1;

        }
    }

    // Create 2D flood maps
    TCanvas* cCPC1 = new TCanvas("cCPC1", "Coincidence Pair Count: Module 1", 600, 600);
    TH2F *hCPC1 = new TH2F("hCPC1", "Coincidence Pair Count: Module 1;Column;Row", 8, 0, 8, 8, 0, 8);
    TCanvas* cCPC2 = new TCanvas("cCPC2", "Coincidence Pair Count: Module 2", 600, 600);
    TH2F *hCPC2 = new TH2F("hCPC2", "Coincidence Pair Count: Module 2;Column;Row", 8, 0, 8, 8, 0, 8);

    // Fill Flood Maps
    int id = 0;
    for (vector<int> pairs : PairCount){
        for (int pair : pairs) {
            if (pair > minTimingEntries) {
                if (id < 64) {
                    hCPC1->Fill(map_table_1[id].first, map_table_1[id].second);
                }
                else {
                    hCPC2->Fill(map_table_2[id % 64].first, map_table_2[id % 64].second);
                }
            }
        }
        id += 1;
    }

    // Make space for colour Bar
    cCPC1->SetLeftMargin(0.10);
    cCPC1->SetRightMargin(0.15);
    cCPC1->SetBottomMargin(0.10);
    cCPC1->SetTopMargin(0.08);

    cCPC2->SetLeftMargin(0.10);
    cCPC2->SetRightMargin(0.15);
    cCPC2->SetBottomMargin(0.10);
    cCPC2->SetTopMargin(0.08);

    // Plot
    cCPC1->cd(); hCPC1->Draw("COLZ");
    cCPC1->Update();

    cCPC2->cd(); hCPC2->Draw("COLZ");
    cCPC2->Update();

    TPaveStats *st = (TPaveStats*)cCPC1->FindObject("stats");
    if (st) {
        st->SetX1NDC(0.12); // left
        st->SetX2NDC(0.32); // right
        st->SetY1NDC(0.75); // bottom
        st->SetY2NDC(0.90); // top
    }

    st = (TPaveStats*)cCPC2->FindObject("stats");
    if (st) {
        st->SetX1NDC(0.12); // left
        st->SetX2NDC(0.32); // right
        st->SetY1NDC(0.75); // bottom
        st->SetY2NDC(0.90); // top
    }

    // Save
    cCPC1->Update();
    cCPC1->SaveAs("Experiments/CoincPairCount/CoincPairCount1.png");

    cCPC2->Update();
    cCPC2->SaveAs("Experiments/CoincPairCount/CoincPairCount2.png");

    // Print Minimum
    cout << "Module 1 Minimum: " << hCPC1->GetMinimum() << "\n";
    cout << "Module 2 Minimum: " << hCPC2->GetMinimum() << "\n";
}