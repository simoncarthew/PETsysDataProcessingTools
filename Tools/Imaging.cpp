#include "Imaging.h"

float ComputeS(Position Pos1, Position Pos2)
{
    float ux = Pos2.x - Pos1.x;
    float uy = Pos2.y - Pos1.y;

    // Normal vector
    float nx =  uy;
    float ny = -ux;

    // Normalize normal vector
    float norm = std::sqrt(nx*nx + ny*ny);
    if (norm == 0.0f)
        return 0.0f;

    nx /= norm;
    ny /= norm;

    // Signed perpendicular distance
    float s = Pos1.x * nx + Pos1.y * ny;

    return s;
}

float ComputeTheta(Position Pos1, Position Pos2)
{
    float ux = Pos2.x - Pos1.x;
    float uy = Pos2.y - Pos1.y;

    // Normal vector to LOR
    float nx =  uy;
    float ny = -ux;

    // Compute Theta in Radians
    float theta = std::atan2(ny, nx);

    // Convert to degrees
    theta *= 180.0f / M_PI;

    // Force into [-90, 90)
    if (theta >= 90.0f)  theta -= 180.0f;
    if (theta < -90.0f)  theta += 180.0f;

    return theta;
}

// Get all LORs
vector<LOR> GetLORs(char filePath[1024], vector<Position> Mod1Pos, vector<Position> Mod2Pos, vector<EnergyPeak> EnergyWindows){

    // Initialize LORs
    vector<LOR> LORs;

    // Create coincidence iterator
    CoincidenceIterator c_iter(filePath);
    Coincidence coinc;

    // Fill Vector of LORs
    while (c_iter.next(coinc)) {
        if (!coinc.coinc1.empty() && !coinc.coinc2.empty()) {

            // Get Pixel IDs
            int pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
            int pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);

            // Check if Its a Valid Coincidence
            bool Valid = true;
            if (!EnergyWindows.empty()) {
                Valid = CheckValidCoinc(EnergyWindows[pixID1], EnergyWindows[pixID2], coinc.coinc1.front().e, coinc.coinc2.front().e);
            }   

            // Add LOR
            if (Valid) {
                Position Pos1 = Mod1Pos[pixID1];
                Position Pos2 = Mod2Pos[pixID2 % PixPerModule];
                int pairID = GetPixelPairID(pixID1, pixID2);
                LORs.push_back({Pos1, Pos2, ComputeS(Pos1, Pos2), ComputeTheta(Pos1, Pos2), pairID});
            }
        }
    }

    return LORs;
}

void SaveListMode(vector<LOR> LORs, string filePath) {
    
    // Create Output File Stream
    ofstream file(filePath);

    // Set precision
    file << fixed << setprecision(2);

    // Write Header
    file << "x1" << "," << "y1" << "," << "z1" << "," << "x2" << "," << "y2" << "," << "z2" << "\n";

    // Loop over all LORs
    for (LOR lor : LORs) {
        file << lor.p1.x << "," << lor.p1.y<< "," << lor.p1.z << "," << lor.p2.x << "," << lor.p2.y<< "," << lor.p2.z << "\n";
    }

    file.close();
}

void Plot3DLORs(vector<LOR> LORs, string filePath) {

    // Create Canvas
    TCanvas* cLORs = new TCanvas("cLORs","Line Of Responses",900,600);

    //  Create 3D Frame
    TH3F* frame = new TH3F("frame","3D View of Line of Responses",
                           10,-60,60,
                           10,-20,20,
                           10,-20,20);

    // Set Axis Titles
    frame->GetXaxis()->SetTitle("X (mm)");
    frame->GetYaxis()->SetTitle("Y (mm)");
    frame->GetZaxis()->SetTitle("Z (mm)");

    //  Draw Frame 
    frame->Draw();

    // Count Number of LORs per Pixel Pair
    vector<int> Counts(PixPerModule * PixPerModule, 0);
    for (LOR lor : LORs){
        Counts[lor.pairID] += 1;
    }

    // Normalize Counts
    int maxCount = *max_element(Counts.begin(), Counts.end());
    vector<float> PropCounts(Counts.size());
    transform(Counts.begin(), Counts.end(), PropCounts.begin(),
               [maxCount](int x){ return float(x) / float(maxCount); });

    // Plot All 3D lines
    TPolyLine3D* pl;
    vector<bool> drawnLOR(PixPerModule * PixPerModule, false);
    for (LOR lor : LORs)
    {
        // Check if the LOR has been drawn
        if (!drawnLOR[lor.pairID]) {
            pl = new TPolyLine3D(2);

            pl->SetPoint(0,
                        lor.p1.x,
                        lor.p1.y,
                        lor.p1.z);

            pl->SetPoint(1,
                        lor.p2.x,
                        lor.p2.y,
                        lor.p2.z);
            
            // Set Colour
            pl->SetLineColor(kBlue);

            // Set Weight Line Thickness
            int lw = 0 + int(PropCounts[lor.pairID] * 7);
            pl->SetLineWidth(lw);

            pl->Draw("same");
            
            // Mark LOR as Drawn
            drawnLOR[lor.pairID] = true;
        }
    }

    // Remove stats summary bar
    frame->SetStats(0);

    // Create legend
    TLegend *legend = new TLegend(0.7, 0.83, 0.88, 0.88);
    pl->SetLineWidth(2);
    legend->AddEntry(pl, "LOR", "l");
    legend->Draw();

    cLORs->Update();
    if (filePath != "") {
        cLORs->SaveAs(filePath.c_str());
    }
}

void Plot2DLORs(vector<LOR> LORs, string filePath, float radius, float sipmPitch, float pixelLength, int arraySize)
{

    // Create Canvas
    TCanvas* cLORs = new TCanvas("cLORs","Line of Responses in XY Plane",900,600);

    // Create 2D Frame
    TH2F* frame = new TH2F("frame","2D LOR View",
                           10,-75,75,   // X range
                           10,-15,15);  // Y range
    
    // Set Frame Axis
    frame->GetXaxis()->SetTitle("X (mm)");
    frame->GetYaxis()->SetTitle("Y (mm)");

    // Draw Frame
    frame->Draw();

    // Count Number of LORs per Pixel Pair
    vector<int> Counts(PixPerModule * PixPerModule, 0);
    for (LOR lor : LORs){
        Counts[lor.pairID] += 1;
    }

    // Normalize Counts
    int maxCount = *max_element(Counts.begin(), Counts.end());
    vector<float> PropCounts(Counts.size());
    transform(Counts.begin(), Counts.end(), PropCounts.begin(),
               [maxCount](int x){ return float(x) / float(maxCount); });

    // Draw Scintillator Pixels
    TBox* pbox;
    TBox* nbox;
    for (int i = 0; i < arraySize; i ++) {

        // Create Positive Pixel Co-Ords
        float x1 = radius;
        float y1 = -(sipmPitch * arraySize / 2) + sipmPitch * i;
        float x2 = x1 + pixelLength;
        float y2 = y1 + sipmPitch;

        //  Draw Positive Pixel
        pbox = new TBox(x1, y1, x2, y2);
        pbox->SetLineColor(kRed);
        pbox->SetLineWidth(2);
        pbox->SetFillStyle(0);
        pbox->Draw("same");

        // Create Negative Pixel Co-Ords
        x1 -= 2 * radius;
        x2 = x1 - pixelLength;

        //  Draw Negative Pixel
        nbox = new TBox(x1, y1, x2, y2);
        nbox->SetLineColor(kRed);
        nbox->SetLineWidth(2);
        nbox->SetFillStyle(0);
        nbox->Draw("same");
    }

    // Plot 2D LORs
    vector<bool> drawnLOR(PixPerModule * PixPerModule, false);
    TLine* l;
    for (LOR lor : LORs)
    {
        // Check if the LOR has been drawn
        if (!drawnLOR[lor.pairID]) {

            // Create Line Object
            l = new TLine(lor.p1.x, lor.p1.y,
                                lor.p2.x, lor.p2.y);
            
            // Set Colour
            l->SetLineColor(kBlue);

            // Set Weight Line Thickness
            int lw = 0 + int(PropCounts[lor.pairID] * 7);
            l->SetLineWidth(lw);

            l->Draw("same");

            drawnLOR[lor.pairID] = true;
        }
    }

    // Remove stats summary bar
    frame->SetStats(0);

    // Create legend
    TLegend *legend = new TLegend(0.7, 0.80, 0.88, 0.88); // (x1,y1,x2,y2)
    l->SetLineWidth(2);
    pbox->SetLineWidth(2);
    legend->AddEntry(pbox, "Scintillator Pixel", "l");
    legend->AddEntry(l, "LOR", "l");
    legend->Draw();

    // Finalize
    cLORs->SetGrid();
    cLORs->Update();

    // Save
    if (!filePath.empty())
        cLORs->SaveAs(filePath.c_str());
}

// Plot Distribution of LOR S's
void PlotS(vector<LOR> LORs, string filePath, int cWidth, int cHeight) {

    //  Distributions
    TH1F* hS = new TH1F("hS", Form("Distribution of S; s(mm); Counts"), 15, -15, 15);

    // Create Canvases
    TCanvas* cS = new TCanvas("cS", "", cWidth, cHeight);

    // Fill Histogram
    for (LOR lor : LORs) {
        hS->Fill(lor.s);
    }

    // Add space around plot
    cS->SetLeftMargin(0.12);
    cS->SetRightMargin(0.05);
    cS->SetBottomMargin(0.12);
    cS->SetTopMargin(0.08);

    // Increase Axis Title Sizes
    hS->SetTitleSize(0.06,"t");
    hS->GetXaxis()->SetTitleSize(0.045);
    hS->GetYaxis()->SetTitleSize(0.045);

    // Plot
    cS->cd();
    hS->Draw("Hist");

    // Save
    if (filePath != "") {cS->SaveAs((filePath).c_str());}
}

// Plot Distribution of LOR Theta's
void PlotTheta(vector<LOR> LORs, string filePath, int cWidth, int cHeight) {

    //  Distributions
    TH1F* hTheta = new TH1F("hS", Form("Distribution of Theta; theta(^{#circ}); Counts"), 90, -90, 90);

    // Create Canvases
    TCanvas* cTheta = new TCanvas("cTheta", "", cWidth, cHeight);

    // Fill Histogram
    for (LOR lor : LORs) {
        hTheta->Fill(lor.theta);
    }

    // Add space around plot
    cTheta->SetLeftMargin(0.12);
    cTheta->SetRightMargin(0.05);
    cTheta->SetBottomMargin(0.12);
    cTheta->SetTopMargin(0.08);

    // Increase Axis Title Sizes
    hTheta->SetTitleSize(0.06,"t");
    hTheta->GetXaxis()->SetTitleSize(0.045);
    hTheta->GetYaxis()->SetTitleSize(0.045);

    // Plot
    cTheta->cd();
    hTheta->Draw("Hist");

    // Save
    if (filePath != "") {cTheta->SaveAs((filePath).c_str());}
}

void PlotSinogram(const std::vector<LOR>& LORs, std::string filePath)
{
    TCanvas* cSin = new TCanvas("cSin","Sinogram",900,600);

    int nThetaBins = 90;
    int nSBins     = 15;

    float thetaMin = -90.0f;
    float thetaMax = 90.0f;

    float sMax = 15.0f;
    float sMin = -sMax;

    TH2F* hSino = new TH2F("hSino",
                           "Two Module Sinogram; #theta (deg); s (mm)",
                           nThetaBins, thetaMin, thetaMax,
                           nSBins,     sMin,     sMax);

    for (const auto& lor : LORs)
    {
        hSino->Fill(lor.theta, lor.s);
    }

    hSino->Draw("COLZ");

    if (!filePath.empty())
        cSin->SaveAs(filePath.c_str());
}