#include "Plotting.h"

#include <TLegend.h>

void PlotChannelCounts(vector<TH1F*> hCounts, string filePath, int cWidth, int cHeight) {

    // Create Canvas
    TCanvas* cCounts = new TCanvas("cCount", "", cWidth, cHeight);

    // Margins
    cCounts->SetLeftMargin(0.15);
    cCounts->SetRightMargin(0.05);
    cCounts->SetBottomMargin(0.12);
    cCounts->SetTopMargin(0.08);

    // Remove summary stats
    hCounts[0]->SetStats(0);
    hCounts[1]->SetStats(0);

    // Axis formatting (only need to set once)
    hCounts[0]->SetTitleSize(0.06,"t");
    hCounts[0]->GetXaxis()->SetTitleSize(0.045);
    hCounts[0]->GetYaxis()->SetTitleSize(0.045);

    // Give each module a colour
    hCounts[0]->SetLineColor(kBlue+1);
    hCounts[1]->SetLineColor(kRed+1);

    hCounts[0]->SetLineWidth(2);
    hCounts[1]->SetLineWidth(2);

    // Draw histograms
    cCounts->cd();
    hCounts[0]->Draw("HIST");
    hCounts[1]->Draw("HIST SAME");

    // Create legend
    TLegend* leg = new TLegend(0.75, 0.75, 0.9, 0.9);
    leg->SetBorderSize(1);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.04);
    leg->AddEntry(hCounts[0], "Module 1", "l");
    leg->AddEntry(hCounts[1], "Module 2", "l");
    leg->Draw();

    // Save if requested
    if (filePath != "") {
        cCounts->SaveAs(filePath.c_str());
    }
}

void PlotEnergySpectrum(TH1F*hES, vector<EnergyPeak> peaks, string Title, string filePath, int cWidth, int cHeight, string xAxis, pair<int,int> pix_pos, bool statsBar){
    // Set TitleS
    if (Title == "") {Title = "Energy Spectrum";}
    hES->GetXaxis()->SetTitle(xAxis.c_str());

    // Create Canvas
    TCanvas* cESpec = new TCanvas("cES", "Energy Spectrum", cWidth, cHeight);

    // Remove summary stats
    hES->SetStats(0);

    // Add space around plot
    cESpec->SetLeftMargin(0.15);
    cESpec->SetRightMargin(0.05);
    cESpec->SetBottomMargin(0.12);
    cESpec->SetTopMargin(0.08);

    // Increase Axis Title Sizes
    hES->SetTitleSize(0.06,"t");
    hES->GetXaxis()->SetTitleSize(0.045);
    hES->GetYaxis()->SetTitleSize(0.045);

    // Plot
    cESpec->cd();
    hES->Draw("Hist");

    // Remove summary stats
    hES->SetStats(0);

    if (peaks[0].er != -1) {

        // Draw Peaks
        for (EnergyPeak peak : peaks){
            drawPeak(hES, &peak);
        }

        if (statsBar) {
            // Custom Stats Bar
            TPaveStats* stats = new TPaveStats(0.70, 0.75, 0.90, 0.90, "NDC");
            stats->SetBorderSize(1);
            stats->SetFillStyle(0);
            stats->SetTextColor(kBlack);
            stats->SetTextSize(0.03);
            stats->AddText(Form("Stats"));
            stats->AddText(Form("FWHM = %.2f", peaks[0].fwhm));
            stats->AddText(Form("PeakPos = %.2f", peaks[0].peakPos));
            stats->AddText(Form("ER(%%) = %.2f", peaks[0].er));
            // stats->AddText(Form("Reduced Chi2 = %.2f", peaks[0].redChi));
            // stats->AddText(Form("P-Value = %.5f", peaks[0].pVal));
            stats->AddText(Form("Pixel Position = (%d,%d)", pix_pos.first, pix_pos.second));
            stats->Draw();
            cESpec->Modified();
            cESpec->Update();
        }

    }

    // Save
    if (filePath != "") {cESpec->SaveAs(filePath.c_str());}
}

// Draw the fitted peak
void drawPeak(TH1F*hES, EnergyPeak* peak) {

    // Get peak height
    double count = hES->GetBinContent(hES->FindBin(peak->peakPos));

    // Draw peak position mark
    TMarker* mark;
    mark = new TMarker(peak->peakPos, count, 23);
    mark->SetMarkerColor(kRed);
    mark->SetMarkerSize(1.0);
    mark->Draw("SAME");

    if (peak->fitType == "Gaus"){ // Draw Fit guassian

        // Compute appropriate Min and Max
        double x_min = peak->peakPos - 2 * peak->sigma;
        double x_max = peak->peakPos + 2 * peak->sigma;

        // Create Gaussian Function
        TF1* gaus = new TF1(
            Form("gaus_%f", peak->peakPos),
            "gaus",
            x_min,
            x_max
        );
        gaus->SetParameter(0, count);
        gaus->SetParameter(1, peak->peakPos);
        gaus->SetParameter(2, peak->sigma);

        // Draw Gause
        gaus->Draw("SAME");

    } else if (peak->fitType == "ExpGaus"){ // Draw Fit Exponential Guassian

        // Compute appropriate Min and Max
        double x_min = peak->peakPos - 5 * peak->sigma;
        double x_max = peak->peakPos + 5 * peak->sigma;

        // Gaussian
        TF1 *f_gauss = new TF1("f_gauss", "gaus(0)",
            x_min, x_max);
        f_gauss->SetParameters(peak->fitParams[0], peak->fitParams[1], peak->fitParams[2]);

        // Exponential
        TF1 *f_exp = new TF1("f_exp", "expo(0)", x_min, x_max);
        f_exp->SetParameters(peak->fitParams[3], peak->fitParams[4]);

        // Combined
        TF1 *f_sum = new TF1("f_sum",
            "gaus(0) + expo(3)",
            x_min, x_max);
        f_sum->SetParameters(peak->fitParams[0], peak->fitParams[1], peak->fitParams[2], peak->fitParams[3], peak->fitParams[4]);

        // Style Each Fit
        f_exp->SetLineColor(kOrange);
        f_exp->SetLineStyle(2);
        f_exp->SetNpx(2000);

        f_gauss->SetLineColor(kRed);
        f_gauss->SetLineStyle(2);
        f_gauss->SetNpx(2000);

        f_sum->SetLineColor(kGreen + 1);
        f_sum->SetLineWidth(3);
        f_sum->SetNpx(2000);

        // Draw
        f_sum->Draw("same");
        f_exp->Draw("same");
        f_gauss->Draw("same");

    } else if (peak->fitType == "MixGaus"){ // Draw Fit Exponential Guassian

        // Compute appropriate Min and Max
        double x_min = peak->peakPos - 6 * peak->sigma;
        double x_max = peak->peakPos + 6 * peak->sigma;

        // Main Gaussian
        TF1 *f_gauss1 = new TF1("f_gauss1", "gaus(0)",
            x_min, x_max);
        f_gauss1->SetParameters(peak->fitParams[0], peak->fitParams[1], peak->fitParams[2]);

        // Escape Gaussian
        TF1 *f_gauss2 = new TF1("f_gauss2", "gaus(0)",
            x_min, x_max);
        f_gauss2->SetParameters(peak->fitParams[3], peak->fitParams[4], peak->fitParams[5]);

        // Mixed Gaussian
        TF1 *f_sum = new TF1("f_sum",
            "gaus(0) + gaus(3)",
            x_min, x_max);
        f_sum->SetParameters(peak->fitParams[0], peak->fitParams[1], peak->fitParams[2], peak->fitParams[3], peak->fitParams[4], peak->fitParams[5]);

        // Style Each Fit
        f_gauss1->SetLineColor(kOrange);
        f_gauss1->SetLineStyle(2);
        f_gauss1->SetNpx(2000);

        f_gauss2->SetLineColor(kRed);
        f_gauss2->SetLineStyle(2);
        f_gauss2->SetNpx(2000);

        f_sum->SetLineColor(kGreen + 1);
        f_sum->SetLineWidth(3);
        f_sum->SetNpx(2000);

        // Draw
        f_sum->Draw("same");
        f_gauss1->Draw("same");
        f_gauss2->Draw("same");
    }
        
}

// Plot the distribution of Fit Qualities
void PlotCharPeakFitQuality(vector<EnergyPeak> EnergyPeaks, string filePath, int cWidth, int cHeight){

    //  Distributions
    TH1F* hPVal = new TH1F("hPVal", "Distribution of Reduced P-Values; P-Value; Counts", 50, -0.001, 0.001);
    TH1F* hRedChi2 = new TH1F("hRedChi2", "Distribution of Reduced #chi^{2} Values; Reduced #chi^{2}; Counts", 50, 0, 20);

    // Create Canvases
    TCanvas* cPVal = new TCanvas("cPVal", "", cWidth, cHeight);
    TCanvas* cRedChi2 = new TCanvas("cRedChi2", "", cWidth, cHeight);

    // Fill Distributions
    for (EnergyPeak peak : EnergyPeaks) {
        hPVal->Fill(peak.pVal);
        hRedChi2->Fill(peak.redChi);
    }

    // Change Axis Limits
    hPVal->GetXaxis()->SetRangeUser(hPVal->GetXaxis()->GetXmin(), hPVal->GetXaxis()->GetXmax());
    hRedChi2->GetXaxis()->SetRangeUser(hRedChi2->GetXaxis()->GetXmin(), hRedChi2->GetXaxis()->GetXmax());

    // Add space around plot
    cPVal->SetLeftMargin(0.15);
    cPVal->SetRightMargin(0.05);
    cPVal->SetBottomMargin(0.12);
    cPVal->SetTopMargin(0.08);

    cRedChi2->SetLeftMargin(0.15);
    cRedChi2->SetRightMargin(0.05);
    cRedChi2->SetBottomMargin(0.12);
    cRedChi2->SetTopMargin(0.08);

    // Increase Axis Title Sizes
    hPVal->SetTitleSize(0.06,"t");
    hPVal->GetXaxis()->SetTitleSize(0.045);
    hPVal->GetYaxis()->SetTitleSize(0.045);

    hRedChi2->SetTitleSize(0.06,"t");
    hRedChi2->GetXaxis()->SetTitleSize(0.045);
    hRedChi2->GetYaxis()->SetTitleSize(0.045);

    // Plot
    cPVal->cd();
    hPVal->Draw("Hist");
    cRedChi2->cd();
    hRedChi2->Draw("Hist");

    // Save
    if (filePath != "") {cPVal->SaveAs((filePath + "_PVal.png").c_str());}
    if (filePath != "") {cRedChi2->SaveAs((filePath + "_RedChi2.png").c_str());}
}

void PlotERvsFitQuality(vector<EnergyPeak> EnergyPeaks, string filePath, int cWidth, int cHeight) {

    // Create Canvases
    TCanvas* cERvsFit_PVal = new TCanvas("cERvsFit_PVal", "", cWidth, cHeight);
    TCanvas* cERvsFit_redChi = new TCanvas("cERvsFit_redChi", "", cWidth, cHeight);

    // Create Scatter Plot
    TGraph* gERvsFit_PVal = new TGraph();
    TGraph* gERvsFit_redChi = new TGraph();

    // Fill Scatter Plot
    int i = 0;
    for (const EnergyPeak& peak : EnergyPeaks) {
        gERvsFit_PVal->SetPoint(i, peak.er, peak.pVal);
        gERvsFit_redChi->SetPoint(i, peak.er, peak.redChi);
        i++;
    }

    // Set Title and Style
    gERvsFit_PVal->SetTitle("P-Value vs Energy Resolution;Energy Resolution;P-Value");
    gERvsFit_PVal->SetMarkerStyle(20);
    gERvsFit_PVal->SetMarkerSize(1.2);

    gERvsFit_redChi->SetTitle("Reduced #chi^{2} vs Energy Resolution;Energy Resolution;Reduced #chi^{2}");
    gERvsFit_redChi->SetMarkerStyle(20);
    gERvsFit_redChi->SetMarkerSize(1.2);

    // Plot
    cERvsFit_PVal->cd();
    gERvsFit_PVal->Draw("AP");

    cERvsFit_redChi->cd();
    gERvsFit_redChi->Draw("AP");

    // Save
    if (filePath != "") {cERvsFit_PVal->SaveAs((filePath + "_PVal.png").c_str());}
    if (filePath != "") {cERvsFit_redChi->SaveAs((filePath + "_redChi2.png").c_str());}

}

// Plot many Energy Spectra
void PlotEnergySpectra(vector<TH1F*> EnergySpectra, vector<EnergyPeak> EnergyPeaks, string folderPath, string hTitles, string xAxis, int module_no, vector<pair<int,int>> map_table, bool statsBar){

    // Create Folder if it deosnt exist
    if (!filesystem::exists(folderPath)){
        filesystem::create_directories(folderPath);
    }

    // Make Module String
    string mod_string = to_string(module_no) + "_";
    if (module_no == -1) mod_string = "";

    // Iterate over all Energy Spectra
    for (int i = 0; i < EnergySpectra.size(); i++){

        // Set Title
        if (hTitles == ""){
            hTitles = "Energy Spectrum";
        }

        // Get Pixel Position
        pair<int,int> pix_pos = {-1,-1};
        if (!map_table.empty()){pix_pos = map_table[i];}

        // Plot
        PlotEnergySpectrum(EnergySpectra[i], {EnergyPeaks[i]}, hTitles + ": Pix " + to_string(i), folderPath + "/ES_" + mod_string + to_string(i) + ".png",900, 600, xAxis, pix_pos, statsBar);
    }

}

// Plot many Energy Spectra with many Energy Peaks
void PlotEnergySpectra(vector<TH1F*> EnergySpectra, vector<vector<EnergyPeak>> EnergyPeaks, string folderPath, string hTitles, string xAxis, int module_no, vector<pair<int,int>> map_table, bool statsBar){

    // Create Folder if it deosnt exist
    if (!filesystem::exists(folderPath)){
        filesystem::create_directories(folderPath);
    }

    // Iterate over all Energy Spectra
    for (int i = 0; i < EnergySpectra.size(); i++){

        // Set Title
        if (hTitles == ""){
            hTitles = "Energy Spectrum";
        }

        // Get Pixel Position
        pair<int,int> pix_pos = {-1,-1};
        if (!map_table.empty()){pix_pos = map_table[i];}

        // Plot
        PlotEnergySpectrum(EnergySpectra[i], EnergyPeaks[i], hTitles + ": Pix " + to_string(i), folderPath + "/ES_" + to_string(module_no) + "_" + to_string(i) + ".png",900, 600, xAxis, pix_pos, statsBar);
    }

}

// Plot the Energy calibration Function
void PlotCalibrationFunction(vector<double> params, vector<pair<EnergyPeak,int>> calPoints, string Title, string filePath){

    // Set Title
    if (Title == "") {"Calibration Energy Function";}
    
    // Extract Cal Point Values
    vector<double> qdcUnits;
    vector<double> Energies;
    vector<double> qdcErr;
    vector<double> eErr;
    for (int i = 0; i < calPoints.size(); i++){
        qdcUnits.push_back(calPoints[i].first.peakPos);
        Energies.push_back(calPoints[i].second);
        qdcErr.push_back(calPoints[i].first.sigma);
        eErr.push_back(0);
    }

    // // Initialize Graph
    TGraphErrors *gCalFunc = new TGraphErrors(calPoints.size(), Energies.data(), qdcUnits.data(), eErr.data(), qdcErr.data());
    gCalFunc->SetTitle(Title.c_str());
    gCalFunc->GetYaxis()->SetTitle("Energy (ADC Units)");
    gCalFunc->GetXaxis()->SetTitle("Energy (keV)");
    gCalFunc->SetMarkerStyle(21);
    gCalFunc->SetMarkerColor(kBlue);
    gCalFunc->GetXaxis()->SetLimits(0,800);

    // Create Calibration function
    TF1 *func = new TF1("func", QExpr, 0, 800);
    func->SetParameter(0, params[0]);
    func->SetParameter(1, params[1]);
    func->SetParameter(2, params[2]);

    // Plot
    TCanvas* cCalFunc = new TCanvas("cCalFunc", Title.c_str(), 900, 600);
    cCalFunc->cd();
    gCalFunc->Draw("AP");
    func->Draw("SAME");

    // Save
    if (filePath != "") {cCalFunc->SaveAs(filePath.c_str());}

    // Clear memory
    delete gCalFunc;
    delete func;
    delete cCalFunc;
}

// Plot All Energy Calibration Functions
void PlotCalibrationFunctions(vector<vector<double>> params, vector<vector<pair<EnergyPeak,int>>> calPoints, string Title, string folderPath) {

    // Set Title
    if (Title == "") {
        Title = "Energy Calibration Function : Pix ";
    }
    
    // Loop over All Channels
    for (int i = 0; i < params.size(); i++) {
        PlotCalibrationFunction(params[i], calPoints[i], Title + to_string(i), folderPath + "/CalFunc_" + to_string(i) + ".png");
    }
}

// Plot the Summed Calibration Functions
void PlotSumCalibrationFunction(vector<pair<EnergyPeak,int>> calPoints, string Title, string filePath) {
    
    // Set Title
    if (Title == "") {"Summed Energy Calibration Function";}
    
    // Extract Cal Point Values
    vector<double> qdcUnits;
    vector<double> Energies;
    for (int i = 0; i < calPoints.size(); i++){
        qdcUnits.push_back(calPoints[i].first.peakPos);
        Energies.push_back(calPoints[i].second);
    }

    // // Initialize Graph
    TGraph *gCalFunc = new TGraph(calPoints.size(), qdcUnits.data(), Energies.data());
    gCalFunc->SetTitle(Title.c_str());
    gCalFunc->GetXaxis()->SetTitle("Summed Peak Positions");
    gCalFunc->GetYaxis()->SetTitle("Energy (keV)");
    gCalFunc->SetMarkerStyle(21);
    gCalFunc->SetMarkerColor(kBlue);
    gCalFunc->GetXaxis()->SetLimits(0,1000);

    // Plot
    TCanvas* cCalFunc = new TCanvas("cCalFunc", Title.c_str(), 900, 600);
    cCalFunc->cd();
    gCalFunc->Draw("AP");

    // Save
    if (filePath != "") {cCalFunc->SaveAs(filePath.c_str());}

    // Clear memory
    delete gCalFunc;
    delete cCalFunc;
}

/**
 * @brief Plot the distribution of Energy Resolutions for a single detector module
 * 
 * @param EnergyPeaks Vector of EnergyPeaks
 * @param Title Plot title. Default title "Distribution of Pixel Energy Resolutions" if set to "".
 * @param filePath File path to dsaved plot.
 * @param ER Mean energy resolution
 * @param sigma Standard deviation
 * @param drawGaus Boolean to draw the gaussian
 * @param erLimits X-axis limits 
*/
float PlotEnergyResolution(vector<EnergyPeak> EnergyPeaks, string Title, string filePath, float ER, float sigma, bool drawGaus, pair<int,int> erLimits){

    // Set Titles
    if (Title == "") {
        Title = "Distribution of Pixel Energy Resolutions";
    }

    // Create Canvas
    TCanvas* cER = new TCanvas("cER", Title.c_str(), 800, 600);
    TH1F* hERs = new TH1F("hERs", Form("%s; Energy Resolution (%%); Counts", Title.c_str()), (erLimits.second - erLimits.first), erLimits.first, erLimits.second);

    // Fill ER Histogram
    for (int i = 0; i < EnergyPeaks.size(); i++){
        if (EnergyPeaks[i].peakPos != -1){
            hERs->Fill(EnergyPeaks[i].er);
        }
    }

    // Plot
    cER->cd(); hERs->Draw("HIST");
    cER->Update();

    if (ER != -1 && sigma != -1){
        // Draw Fit guassian
        if (drawGaus) {
            double peakHeight = hERs->GetBinContent(hERs->FindBin(ER));
            double x_min = ER - 5 * sigma;
            double x_max = ER + 5 * sigma;
            TF1* gaus = new TF1(
                Form("gaus_%f", ER),
                "gaus",
                x_min,
                x_max
            );
            gaus->SetParameter(0, peakHeight);
            gaus->SetParameter(1, ER);
            gaus->SetParameter(2, sigma);
            gaus->Draw("SAME");
        }

        // Remove summary stats
        hERs->SetStats(0);

        // Custom Stats Bar
        TPaveStats* stats = new TPaveStats(0.68, 0.75, 0.90, 0.90, "NDC");
        stats->SetBorderSize(1);
        stats->SetFillStyle(0);
        stats->SetTextColor(kBlack);
        stats->SetTextSize(0.03);
        stats->AddText(Form("Stats"));
        stats->AddText(Form("Entries = %.2f", hERs->GetEntries()));
        stats->AddText(Form("Average ER(%%) = %.2f", ER));
        stats->AddText(Form("Sigma = %.2f", sigma));
        stats->Draw();
        cER->Modified();
        cER->Update();

    } else {
        ER = hERs->GetMean();
    }

    // Save
    if (filePath != ""){
        cER->SaveAs((filePath.c_str()));
    }

    return ER;
}

/**
 * @brief Plot the distribution of Energy Resolutions of for two Detector Modules
 * 
 * @param Mod1EnergyPeaks Vector of EnergyPeaks from detector module 1
 * @param Mod2EnergyPeaks Vector of EnergyPeaks from detector module 2
 * @param Title Plot title. Default title "Distribution of Pixel Energy Resolutions" if set to "".
 * @param filePath File path to dsaved plot.
 * @param ER1 Mean energy resolution for detector module 1
 * @param sigma1 Standard deviation for detector module 1
 * @param ER2 Mean energy resolution for detector module 2
 * @param sigma2 Standard deviation for detector module 2
 * @param drawGaus Boolean to draw the gaussian
 * @param erLimits X-axis limits
 */
void PlotEnergyResolution(vector<EnergyPeak> Mod1EnergyPeaks, vector<EnergyPeak> Mod2EnergyPeaks, string Title, string filePath, float ER1, float sigma1, float ER2, float sigma2, bool drawGaus, pair<int,int> erLimits){

    // Set Titles
    if (Title == "") {
        Title = "Distribution of Detector Module Pixel Energy Resolutions";
    }

    // Create Canvas and Histograms
    TCanvas* cER = new TCanvas("cER", Title.c_str(), 800, 600);
    TH1F* h1ERs = new TH1F("hERs", Form("%s; Energy Resolution (%%); Counts", Title.c_str()), (erLimits.second - erLimits.first), erLimits.first, erLimits.second);
    TH1F* h2ERs = new TH1F("hERs", Form("%s; Energy Resolution (%%); Counts", Title.c_str()), (erLimits.second - erLimits.first), erLimits.first, erLimits.second);

    // File Detector Module 1 Histograms
    for (EnergyPeak peak : Mod1EnergyPeaks) {
        if (peak.er != -1){h1ERs->Fill(peak.er);}
    }

    // File Detector Module 2 Histograms
    for (EnergyPeak peak : Mod2EnergyPeaks) {
        if (peak.er != -1){h2ERs->Fill(peak.er);}
    }

    // Change Distribution Colour
    h2ERs->SetLineColor(kRed + 1);

    // Plot Detector Module 1 Distribution
    cER->cd(); 
    h1ERs->SetLineColor(kBlue + 1);
    h1ERs->Draw("HIST");

    // Plot Detector Module 2 Gaussian
    if (ER1 != -1 && sigma1 != -1){
        // Draw Fit guassian
        if (drawGaus) {
            double peakHeight = h1ERs->GetBinContent(h1ERs->FindBin(ER1));
            TF1* gaus = new TF1(
                Form("gaus_%f", ER1),
                "gaus",
                erLimits.first,
                erLimits.second
            );
            gaus->SetParameter(0, peakHeight);
            gaus->SetParameter(1, ER1);
            gaus->SetParameter(2, sigma1);
            gaus->SetLineColor(kBlue + 2);
            gaus->Draw("SAME");
        }
    }

    // Plot Detector Module 2 Distribution
    h2ERs->SetLineColor(kGreen + 1);
    h2ERs->Draw("HIST SAME");

    // Plot Detector Module 2 Gaussian
    if (ER2 != -1 && sigma2 != -1){
        if (drawGaus) {
            double peakHeight = h2ERs->GetBinContent(h2ERs->FindBin(ER2));
            TF1* gaus = new TF1(
                Form("gaus_%f", ER2),
                "gaus",
                erLimits.first,
                erLimits.second
            );
            gaus->SetParameter(0, peakHeight);
            gaus->SetParameter(1, ER2);
            gaus->SetParameter(2, sigma2);
            gaus->SetLineColor(kGreen + 2);
            gaus->Draw("SAME");
        }
    }

    // Remove summary stats
    h1ERs->SetStats(0);
    h2ERs->SetStats(0);

    // Custom Stats Bar
    TPaveStats* stats = new TPaveStats(0.65, 0.75, 0.90, 0.90, "NDC");
    stats->SetBorderSize(1);
    stats->SetFillStyle(0);
    stats->SetTextColor(kBlack);
    stats->SetTextSize(0.03);
    stats->AddText(Form("Stats"));
    stats->AddText(Form("Module 1 Average ER(%%) = %.2f", ER1));
    stats->AddText(Form("Module 1 Sigma = %.2f", sigma1));
    stats->AddText(Form("Module 2 Average ER(%%) = %.2f", ER2));
    stats->AddText(Form("Module 2 Sigma = %.2f", sigma2));
    stats->Draw();

    // Update Canvas
    cER->Modified();
    cER->Update();

    // Save
    if (filePath != ""){
        cER->SaveAs((filePath.c_str()));
    }
}

void PlotEnergyResolutionPosition(vector<EnergyPeak> EnergyPeaks, vector<pair<int, int>> position_table, int module_no, string Title, string filePath){
    // Set Titles
    if (Title == "") {
        Title = "Energy Resolutions vs Position: Module " + to_string(module_no);
    }

    // Create Canvas
    TCanvas* cER = new TCanvas("cER", "Energy Resolution vs Position", 600, 600);
    TH2F *hERs = new TH2F("hER", (Title + ";Column;Row; Energy Resolution (%)").c_str(), 8, 0, 8, 8, 0, 8);

    // Fill ER Histogram
    for (int i = 0; i < EnergyPeaks.size(); i++){
        if (EnergyPeaks[i].peakPos != -1){
            int x = position_table[i].first;
            int y = position_table[i].second;
            if (EnergyPeaks[i].er < 30 && EnergyPeaks[i].er > 0) {hERs->SetBinContent(x+1, y+1, EnergyPeaks[i].er);}
        }
    }

    // Set minimum and Maximum
    // hERs->SetMinimum(6);
    // hERs->GetMaximum(12);

    // Remove stats summary bar
    hERs->SetStats(0);

    // Set canvas margins
    cER->SetBottomMargin(0.12);
    cER->SetLeftMargin(0.13);
    cER->SetRightMargin(0.12);

    // Plot
    cER->cd(); 
    hERs->Draw("COLZ");
    cER->Update();

    // Set axis title and label sizes
    hERs->GetXaxis()->SetLabelSize(AXIS_TITLE_SIZE);
    hERs->GetXaxis()->SetTitleOffset(1.4);

    hERs->GetYaxis()->SetTitleSize(AXIS_TITLE_SIZE);
    hERs->GetYaxis()->SetTitleOffset(1.4);

    hERs->GetZaxis()->SetTitleSize(AXIS_TITLE_SIZE);
    hERs->GetZaxis()->SetTitleOffset(1.4);

    ChangeTitleSize(cER, TITLE_SIZE);

    // Save Changes
    cER->Modified();
    cER->Update();

    // Save
    if (filePath != ""){
        cER->SaveAs((filePath.c_str()));
    }
}

/**
 * @brief Plot the distribution of peak positions
 * 
 * @param EnergyPeaks Vector of EnergyPeak structures
 * @param eUnits Energy units used. Used for X-Axis title
 * @param eUnits Maximum and minimum peak values in histogram.
 * @param Title Plot title. Default title "Distribution of Peak  Positions" if set to "".
 * @param filePath File Path. File is not saved if not set.
 * @param canvasSize Canvas width and height. Default values used if not set
*/
void PlotPeakPosition(vector<EnergyPeak> EnergyPeaks, string eUnits, pair<int, int> peakLimits, string Title, string filePath, pair<int,int> canvasSize) {

    // Set Titles
    if (Title == "") {
        Title = "Distribution of Peak  Positions";
    }

    // Create Canvas
    TCanvas* cPP = new TCanvas("cPP", Title.c_str(), canvasSize.first, canvasSize.second);
    TH1F* hPP = new TH1F("hPP", Form("%s; PeakPosition (%s); Counts", Title.c_str(), eUnits.c_str()), (peakLimits.second - peakLimits.first) * 1.5, peakLimits.first, peakLimits.second);

    // Fill Histogram
    for (EnergyPeak peak : EnergyPeaks) {
        if (peak.er != -1) {hPP->Fill(peak.peakPos);}
    }

    // Plot
    cPP->cd();
    hPP->Draw("HIST");

    // Fit and Draw Gaussian
    vector<double> gausParams = fitGaus(hPP, (peakLimits.second - peakLimits.first)/2);
    drawGaus(gausParams, peakLimits);

    // Format Plot
    FormatPlot1D(cPP, hPP);

    // Save Plot
    cPP->SaveAs((filePath).c_str());
}

void PlotPeakPosition2D(vector<EnergyPeak> EnergyPeaks, vector<pair<int, int>> position_table, string eUnits, string Title, string filePath, pair<int,int> canvasSize){
    // Set Titles
    if (Title == "") {
        Title = "511keV Peak Position vs Pixel Position";
    }

    // Create Canvas
    TCanvas* cPeakPos = new TCanvas("cPeakPos", "511keV Peak Position vs Pixel Position", canvasSize.first, canvasSize.second);
    TH2F *hPeakPos = new TH2F("hPeakPos", (Title + ";Column;Row; Peak Position (" + eUnits + ")").c_str(), 8, 0, 8, 8, 0, 8);

    // Fill ER Histogram
    for (int i = 0; i < EnergyPeaks.size(); i++){
        if (EnergyPeaks[i].peakPos != -1){
            int x = position_table[i].first;
            int y = position_table[i].second;
            hPeakPos->SetBinContent(x+1, y+1, EnergyPeaks[i].peakPos);
        }
    }

    // Plot and Format
    cPeakPos->cd(); hPeakPos->Draw("COLZ");
    cPeakPos->Update();
    FormatPlot2D(cPeakPos, hPeakPos);

    // Save
    cPeakPos->Update();
    if (filePath != ""){
        cPeakPos->SaveAs((filePath.c_str()));
    }
}

// Plot a Coincidence Timing Spectrum
void PlotCTSpectrum(TH1F* hCT, CT ct, string Title, string filePath){

    // Set Title
    if (Title == "") {
        Title = "Coincidence Timing Spectrum";
    }

    // Create Canvas
    TCanvas* cCT = new TCanvas("cCT", Title.c_str(), 800, 600);

    // Remove summary stats
    hCT->SetStats(0);

    // Add space around plot
    cCT->SetLeftMargin(0.15);
    cCT->SetRightMargin(0.05);
    cCT->SetBottomMargin(0.12);
    cCT->SetTopMargin(0.08);

    // Increase Axis Title Sizes
    hCT->SetTitleSize(0.06,"t");
    hCT->GetXaxis()->SetTitleSize(0.045);
    hCT->GetYaxis()->SetTitleSize(0.045);

    // Plot
    cCT->cd(); 
    hCT->Draw("HIST");
    cCT->Update();

    // Get peak height
    double count = hCT->GetBinContent(hCT->FindBin(ct.mean));

    // Compute appropriate Min and Max
    double x_min = ct.mean - 5 * ct.sigma;
    double x_max = ct.mean + 5 * ct.sigma;

    // Create Gaussian Function
    TF1* drawGaus = new TF1(
        Form("gaus_%f", ct.mean),
        "gaus",
        x_min,
        x_max
    );
    drawGaus->SetParameter(0, count);
    drawGaus->SetParameter(1, ct.mean);
    drawGaus->SetParameter(2, ct.sigma);

    // Draw Gause
    drawGaus->Draw("SAME");

    // GetFWHM from previous fit
    TF1* gaus = hCT->GetFunction("gaus");
    double sigma = gaus->GetParameter(2);
    double fwhm = 2.355 * sigma;

    // Custom Stats Bar
    TPaveStats* stats = new TPaveStats(0.70, 0.75, 0.90, 0.90, "NDC");
    stats->SetBorderSize(1);
    stats->SetFillStyle(0);
    stats->SetTextColor(kBlack);
    stats->SetTextSize(0.03);
    stats->AddText(Form("Stats"));
    stats->AddText(Form("FWHM (ps) = %.2f", fwhm));
    stats->AddText(Form("Mean (ps) = %.2f", gaus->GetParameter(1)));
    stats->Draw();
    cCT->Modified();
    cCT->Update();

    // Save
    if (filePath != "") {
        cCT->SaveAs((filePath).c_str());
    }
}

// Plot All Coincidence Timing Spectra
void PlotCTSpecta(vector<TH1F*> CoincTimingSpectra, vector<CT> CTs, string Titles, string folderPath, int minEntries){

    // Create Folder if it deosnt exist
    if (!filesystem::exists(folderPath)){
        filesystem::create_directories(folderPath);
    }

    // Iterate over all Coincidence Timing Spectra
    for (int i = 0; i < CoincTimingSpectra.size(); i++){

        // Set Title
        if (Titles == ""){
            Titles = "Coincidence Timing Spectra";
        }

        // Plot
        if ((minEntries == -1) || CoincTimingSpectra[i]->GetEntries() > minEntries){
            PlotCTSpectrum(CoincTimingSpectra[i], CTs[i], Titles + ": Pix Pair " + to_string(i), folderPath + "/CTS_" + to_string(i) + ".png");
        }
    }
}

// Plot Distribution of Pair Offsets
void PlotPairOffsets(vector<CT> CharCTs, string Title, string filePath, int cWidth, int cHeight, int hMin, int hMax , string xAxisTitle) {

    // Set Title
    if (Title == "") {
        Title = "Distribution of Pixel Pair Coincidence Timing Spectrum Means";
    }

    //  Set xAxis Title
    if (xAxisTitle == "") {
        xAxisTitle = "#mu_{ij} (ps)";
    }

    //  Distributions
    TH1F* hOffsets = new TH1F("hOffsets", Form(("%s;" + xAxisTitle + "; Counts").c_str(), Title.c_str()), 80, hMin, hMax);

    // Create Canvases
    TCanvas* cOffsets = new TCanvas("hOffsets", "", cWidth, cHeight);

    // Fill Histogram
    for (CT ct : CharCTs) {
        if (ct.mean != -1){
            hOffsets->Fill(ct.mean);
        }
    }

    // Remove summary stats
    hOffsets->SetStats(0);

    // Add space around plot
    cOffsets->SetLeftMargin(0.12);
    cOffsets->SetRightMargin(0.05);
    cOffsets->SetBottomMargin(0.12);
    cOffsets->SetTopMargin(0.08);

    // Increase Axis Title Sizes
    hOffsets->SetTitleSize(0.06,"t");
    hOffsets->GetXaxis()->SetTitleSize(0.045);
    hOffsets->GetYaxis()->SetTitleSize(0.045);

    // Plot
    cOffsets->cd();
    hOffsets->Draw("Hist");

    // Fit and Plot Gaussian function
    TF1* gausFit = new TF1("gausFit", "gaus", hMin, hMax);
    hOffsets->Fit(gausFit, "R");
    gausFit->SetLineColor(kRed);
    gausFit->SetLineWidth(2);
    gausFit->Draw("same");

    // Custom Stats Bar
    TPaveStats* stats = new TPaveStats(0.75, 0.75, 0.93, 0.90, "NDC");
    stats->SetBorderSize(1);
    stats->SetFillStyle(0);
    stats->SetTextColor(kBlack);
    stats->SetTextSize(0.03);
    stats->AddText(Form("Stats"));
    stats->AddText(Form("Mean (ps) = %.2f", hOffsets->GetMean()));
    stats->AddText(Form("FWHM (ps) = %.2f", hOffsets->GetStdDev() * 2.355));
    stats->Draw();
    cOffsets->Modified();
    cOffsets->Update();

    // Save
    if (filePath != "") {cOffsets->SaveAs((filePath).c_str());}
}

// Plot DIstribution of Pair Offsets
void PlotPixelOffset(Eigen::VectorXd Offsets, string Title, string filePath, int cWidth, int cHeight){

    // Set the Title
    if (Title == ""){
        Title = "Distribution of Measured Channel Time Offsets";
    }

    //  Distributions
    TH1F* hOffsets = new TH1F("hOffsets", Form("%s; #delta_{i} (ps); Frequency", Title.c_str()), 100, 0, 1500);

    // Create Canvases
    TCanvas* cOffsets = new TCanvas("hOffsets", "", cWidth, cHeight);

    // Fill Histogram
    for (float offset : Offsets) {
        hOffsets->Fill(offset);
    }

    // Remove summary stats
    hOffsets->SetStats(0);

    // Add space around plot
    cOffsets->SetLeftMargin(0.12);
    cOffsets->SetRightMargin(0.05);
    cOffsets->SetBottomMargin(0.12);
    cOffsets->SetTopMargin(0.08);

    // Increase Axis Title Sizes
    hOffsets->SetTitleSize(0.06,"t");
    hOffsets->GetXaxis()->SetTitleSize(0.045);
    hOffsets->GetYaxis()->SetTitleSize(0.045);

    // Plot
    cOffsets->cd();
    hOffsets->Draw("Hist");

    // Save
    if (filePath != "") {cOffsets->SaveAs((filePath).c_str());}
}

// Plot the Coincidence Timing Resolutions
float PlotCTR(vector<CT> CTs, string Title, string filePath){

    // Set Titles
    if (Title == "") {
        Title = "Distribution of Coincidence Timing Resolutions";
    }

    // Create Canvas
    TCanvas* cCTR = new TCanvas("cCTR", Title.c_str(), 800, 600);
    TH1F* hCTRs = new TH1F("hCTRs", Form("%s; Coincidence Timing Resolution (ps); Counts", Title.c_str()), 50, 0, 600);

    // Fill CTR Histogram
    for (int i = 0; i < CTs.size(); i++){
        if (CTs[i].sigma != -1){
            hCTRs->Fill(CTs[i].fwhm);
        }
    }

    // Plot
    cCTR->cd(); hCTRs->Draw("HIST");
    cCTR->Update();

    // Get Mean Coincidence Timing Resolution
    float CTR = hCTRs->GetMean();

    // Save
    if (filePath != ""){
        cCTR->SaveAs((filePath.c_str()));
    }

    return CTR;
}

// Plot the Coincidence Timing Resolution vs Position
void PlotCTRPosition(vector<CT> CTs, vector<pair<int, int>> position_table_1, vector<pair<int, int>> position_table_2, string Title, string filePath){
    // Set Titles
    if (Title == "") {
        Title = "Distribution of Coincidence Timing Resolutions vs Position";
    }

    // Create Canvas
    TCanvas* cCTR1 = new TCanvas("cCTR1", "Coincidence Timing Resolution vs Position", 600, 600);
    TH2F *hCTR1s = new TH2F("hCTR1s", "Coincidence Timing Resolution vs Position: Module 1;Column;Row", 8, 0, 8, 8, 0, 8);
    TCanvas* cCTR2 = new TCanvas("cCTR2", "Coincidence Timing Resolution vs Position", 600, 600);
    TH2F *hCTR2s = new TH2F("hCTR2s", "Coincidence Timing Resolution vs Position: Module 2;Column;Row", 8, 0, 8, 8, 0, 8);

    // CTR Entries
    vector<vector<vector<double>>> CTR_Entries_1(8, vector<vector<double>>(8, vector<double>()));
    vector<vector<vector<double>>> CTR_Entries_2(8, vector<vector<double>>(8, vector<double>()));

    // Get CTR Entries
    for (int i = 0; i < CTs.size(); i++){
        if (CTs[i].mean != -1){

            // Get Pixel IDs
            int pixID1 = -1;
            int pixID2 = -1;
            GetPixelIDs(i, pixID1, pixID2);

            // Add Module 1 CTR
            int x = position_table_1[pixID1 % 64].first;
            int y = position_table_1[pixID1 % 64].second;
            CTR_Entries_1[x][y].push_back(CTs[i].fwhm);


            // Add Module 2 CTR
            x = position_table_2[pixID2 % 64].first;
            y = position_table_2[pixID2 % 64].second;
            CTR_Entries_2[x][y].push_back(CTs[i].fwhm);

        }
    }

    // Fill CTR Histograms
    for (int x = 0; x < 8; x++) {
        for (int y = 0; y < 8; y++) {
            // Fill module 1 histogram
            if (CTR_Entries_1[x][y].size() != 0 ){
                hCTR1s->SetBinContent(x+1, y+1, reduce(CTR_Entries_1[x][y].begin(), CTR_Entries_1[x][y].end(), 0.0) / CTR_Entries_1[x][y].size());
            } else {hCTR1s->SetBinContent(x+1, y+1, 0);}
            
            // Fill module 2 histogram
            if (CTR_Entries_2[x][y].size() != 0 ){
                hCTR2s->SetBinContent(x+1, y+1, reduce(CTR_Entries_2[x][y].begin(), CTR_Entries_2[x][y].end(), 0.0) / CTR_Entries_2[x][y].size());
            } else {hCTR2s->SetBinContent(x+1, y+1, 0);}
        }
    }

    PlotCTRPositionInd(1, CTR_Entries_1, position_table_1, Title, filePath);
    PlotCTRPositionInd(2, CTR_Entries_2, position_table_2, Title, filePath);
}

// Plot individual module from PlotCTRPosition
void PlotCTRPositionInd(int module_no, vector<vector<vector<double>>> entries, vector<pair<int, int>> position_table, string Title, string filePath){
    
    // Create Canvas and Histogram
    TCanvas* cCTR = new TCanvas("cCTR", "Coincidence Timing Resolution vs Position", 600, 600);
    TH2F *hCTRs = new TH2F("hCTRs", ("Coincidence Timing Resolution vs Position: Module " + to_string(module_no) + ";Column;Row;CTR (ps)").c_str(), 8, 0, 8, 8, 0, 8);
    
    // Fill CTR Histogram
    for (int x = 0; x < 8; x++) {
        for (int y = 0; y < 8; y++) {
            if (entries[x][y].size() != 0 ){
                hCTRs->SetBinContent(x+1, y+1, reduce(entries[x][y].begin(), entries[x][y].end(), 0.0) / entries[x][y].size());
            } else {hCTRs->SetBinContent(x+1, y+1, 0);}
        }
    }

    // Remove stats summary bar
    hCTRs->SetStats(0);

    // Set canvas margins
    cCTR->SetBottomMargin(0.12);
    cCTR->SetLeftMargin(0.13);
    cCTR->SetRightMargin(0.15);

    // Plot Module 1 Histogram
    cCTR->cd(); 
    hCTRs->Draw("COLZ");
    cCTR->Update();

    // Set axis title and label sizes
    hCTRs->GetXaxis()->SetLabelSize(AXIS_TITLE_SIZE);
    hCTRs->GetXaxis()->SetTitleOffset(1.4);

    hCTRs->GetYaxis()->SetTitleSize(AXIS_TITLE_SIZE);
    hCTRs->GetYaxis()->SetTitleOffset(1.4);

    hCTRs->GetZaxis()->SetTitleSize(AXIS_TITLE_SIZE);
    hCTRs->GetZaxis()->SetTitleOffset(1.4);

    ChangeTitleSize(cCTR, TITLE_SIZE);

    // Save Changes
    cCTR->Modified();
    cCTR->Update();

    // Save
    if (filePath != ""){
        cCTR->SaveAs((filePath + to_string(module_no) + ".png").c_str());
    }

}

// Plot Flood Map
void PlotPixelCounts2D(vector<vector<int>> pixelCounts, string Title, string filePath, string xTitle, string yTitle){

    // Set Titles
    if (Title == "") {
        Title = "Flood Map";
    }

    // Create Canvas
    int array_size = static_cast<int>(sqrt(PixPerModule));
    TCanvas* cFM = new TCanvas("cFM", Title.c_str(), CANVAS_WIDTH, CANVAS_WIDTH);
    TH2F *hFM = new TH2F("hFM", (Title + ";" + xTitle + ";" + yTitle).c_str(), array_size, 0, array_size, array_size, 0, array_size);

    // Fill FM Histogram
    for (int x = 0; x < array_size; x++){
        for (int y = 0; y < array_size; y++){
            hFM->SetBinContent(x+1, y+1, pixelCounts[x][y]);

        }
    }

    // Plot
    cFM->cd(); hFM->Draw("COLZ");
    cFM->Update();

    // Format Plot
    FormatPlot2D(cFM, hFM);

    // Save
    cFM->Update();
    if (filePath != ""){
        cFM->SaveAs((filePath.c_str()));
    }
}

void PlotHitDistances1D(vector<vector<pair<int,int>>> hitDistances, string filePath, string Title, int cWidth, int cHeight){

    // Set 
    if (Title == "") {
        Title = "Distance from Max Hit ";
    }

    // Create Histograms
    TH1F* xHitsDist = new TH1F("xHitsDist", Form("%s; Distance From Max Hit (SiPMs); Counts", Title.c_str()), 15, -8, 8);
    TH1F* yHitsDist = new TH1F("yHitsDist", Form("%s; Distance From Max Hit (SiPMs); Counts", Title.c_str()), 15, -8, 8);

    // Create Canvas
    TCanvas* cHitsDist = new TCanvas("cHitsDist", "", cWidth, cHeight);

    // Fill Histograms
    for (vector<pair<int,int>> group : hitDistances){
        for (pair<int,int> hit : group) {
            xHitsDist->Fill(hit.first - 0.5);
            yHitsDist->Fill(hit.second - 0.5);
        }
    }

    // Appearance
    xHitsDist->SetLineColor(kBlue + 1);
    xHitsDist->SetLineWidth(2);
    yHitsDist->SetLineColor(kRed + 1);
    yHitsDist->SetLineWidth(2);
    xHitsDist->SetStats(false);
    yHitsDist->SetStats(false); 

    // Plot
    cHitsDist->cd();
    xHitsDist->Draw("HIST");
    yHitsDist->Draw("HIST SAME");

    // Legend
    TLegend* legend = new TLegend(0.72, 0.75, 0.88, 0.88);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->AddEntry(xHitsDist, "X Distribution", "l");
    legend->AddEntry(yHitsDist, "Y Distribution", "l");
    legend->Draw();

    // Format Plot
    FormatPlot1D(cHitsDist, xHitsDist);
    FormatPlot1D(cHitsDist, yHitsDist);

    // Save
    cHitsDist->Modified();
    cHitsDist->Update();    
    cHitsDist->SaveAs((filePath).c_str());
}

void PlotHitDistances1D(vector<vector<vector<pair<int,int>>>> hitDistances, string folderPath, string Title, int cWidth, int cHeight) {
    
    // Set Title
    if (Title == "") {
        Title = "Distance from Max Hit";
    }

    // Loop Over All Pixels
    for (int i = 0; i < hitDistances.size(); i++) {
        PlotHitDistances1D(hitDistances[i], folderPath + "/HitDist_" + to_string(i), Title + " : Pix " + to_string(i), cWidth, cHeight);
    }

}

void PlotHitDistances2D(vector<vector<pair<int,int>>> hitDistances, string filePath, string Title, int cWidth, int cHeight) {

    // Set Titles
    if (Title == "") {
        Title = "Distance from Max Hit";
    }

    // Create Canvas
    TCanvas* cHitDist = new TCanvas("cHitDist", Title.c_str(), 600, 600);
    TH2F *hHitDist = new TH2F("hHitDist", (Title + ";X;Y").c_str(), 7, -3.5, 3.5, 7, -3.5, 3.5);
    hHitDist->GetZaxis()->SetTitle("Counts");

    // Fill Histpgram
    for (vector<pair<int,int>> group : hitDistances){
        for (pair<int,int> hit : group) {
            hHitDist->Fill(hit.first, hit.second);
        }
    }

    // Plot
    cHitDist->cd(); hHitDist->Draw("COLZ");
    cHitDist->Update();

    // Format Plot
    FormatPlot2D(cHitDist, hHitDist);

    // Save
    cHitDist->Update();
    if (filePath != ""){
        cHitDist->SaveAs((filePath.c_str()));
    }
}

void PlotHitDistances2D(vector<vector<vector<pair<int,int>>>> hitDistances, string folderPath, string Title, int cWidth, int cHeight) {

    // Set Title
    if (Title == "") {
        Title = "Distance from Max Hit";
    }

    // Loop Over All Pixels
    for (int i = 0; i < hitDistances.size(); i++) {
        PlotHitDistances2D(hitDistances[i], folderPath + "/HitDist_" + to_string(i) + ".png", Title + " : Pix " + to_string(i), cWidth, cHeight);
    }
}

void PlotRMSHitDistances(vector<vector<pair<int,int>>> hitDistances, string filePath, string Title, int cWidth, int cHeight) {

    // Set Title
    if (Title == "") {
        Title = "RMS Distance from Max Hit";
    }

    // Create Histograms
    TH1F* xRmsDist = new TH1F("xRmsDist", Form("%s; RMS Distance From Max Hit (SiPM Indices); Counts", Title.c_str()), 9, -0.5, 8.5);
    TH1F* yRmsDist = new TH1F("yRmsDist", Form("%s; RMS Distance From Max Hit (SiPM Indices); Counts", Title.c_str()), 9, -0.5, 8.5);

    // Create Canvas
    TCanvas* cRmsDist = new TCanvas("cRmsDist", "", cWidth, cHeight);

    // Fill Histograms
    for (vector<pair<int,int>> group : hitDistances) {
        int xSqrSum = 0;
        int ySqrSum = 0;
        for (pair<int,int> hitDist : group) {
            xSqrSum += pow(hitDist.first, 2);
            ySqrSum += pow(hitDist.second, 2);
        }
        xRmsDist->Fill(sqrt(xSqrSum / group.size()));
        yRmsDist->Fill(sqrt(ySqrSum / group.size()));
    }

    // Appearance
    yRmsDist->SetLineColor(kRed + 1);
    yRmsDist->SetLineWidth(2);
    yRmsDist->SetStats(false); 
    xRmsDist->SetLineColor(kBlue + 1);
    xRmsDist->SetLineWidth(2);
    xRmsDist->SetStats(false);

    // Plot
    cRmsDist->cd();
    xRmsDist->Draw("HIST");
    yRmsDist->Draw("HIST SAME");

    // FormatPlot
    FormatPlot1D(cRmsDist, yRmsDist);
    FormatPlot1D(cRmsDist, xRmsDist);

    // Legend
    TLegend* legend = new TLegend(0.72, 0.75, 0.80, 0.88);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->AddEntry(xRmsDist, "X Distribution", "l");
    legend->AddEntry(yRmsDist, "Y Distribution", "l");
    legend->SetTextSize(AXIS_TITLE_SIZE);
    legend->Draw();

    // Save
    cRmsDist->SaveAs((filePath).c_str());
}

void PlotNumHitsPerGroup(vector<vector<pair<int,int>>> hitDistances, string filePath, string Title, int cWidth, int cHeight) {

    // Set Title
    if (Title == "") {
        Title = "Number of Hits Per Group";
    }
    // Create Histogram
    TH1F* hNumHits = new TH1F("hNumHits", Form("%s; Number of Hits Per Group; Counts", Title.c_str()), 65, -0.5, 64.5);

    // Create Canvas
    TCanvas* cNumHits = new TCanvas("cNumHits", "", cWidth, cHeight);

    // Fill Histogram
    for (vector<pair<int,int>> group : hitDistances) {hNumHits->Fill(group.size());}

    // Plot
    cNumHits->cd();
    hNumHits->Draw("HIST");

    // Format Plot
    FormatPlot1D(cNumHits, hNumHits);

    // Save
    cNumHits->SaveAs((filePath).c_str());
}

/**
 * @brief Plot A Single Flood Map
 * 
 * @param hFM Flood map to be plotted
 * @param Title Set Title. Default Title = "Flood Map"
 * @param filePath Set file path. Does not save if "".
 * @param canvasSize Set canvas size
*/
void PlotFloodMap(TH2F* hFM, string filePath, pair<int,int> canvasSize) {

    // Create Canvas
    TCanvas* cFM = new TCanvas("cFM", "", canvasSize.first, canvasSize.second);

    // Plot and Format
    cFM->cd(); hFM->Draw("COLZ");
    cFM->Update();
    FormatPlot2D(cFM, hFM);

    // Save
    cFM->Update();
    if (filePath != ""){
        cFM->SaveAs((filePath.c_str()));
    }

}

void PlotFloodMap(const vector<FloodMapPoint3D>& FloodMap3DPoints, float moduleWidth, float binWidth, string filePath, string Title, int cWidth, int cHeight){

    // Inititialize Title
    if (Title == "") {"Flood Map";}

    // Create Hitsograms
    int numBins = static_cast<int>(moduleWidth / binWidth);
    TH2F* hFM = new TH2F("hFM", (Title + ";U (mm); V (mm); Counts").c_str(), numBins, -moduleWidth/2, moduleWidth/2, numBins, -moduleWidth/2, moduleWidth/2);

    // Fill The Histogram
    for (int i = 0; i < FloodMap3DPoints.size(); i++){
        hFM->Fill(FloodMap3DPoints[i].u, FloodMap3DPoints[i].v);
    }

    // Create Canvas
    TCanvas* cFM = new TCanvas("cFM", "", cWidth, cHeight);

    // Plot and Format
    cFM->cd(); hFM->Draw("COLZ");
    cFM->Update();
    FormatPlot2D(cFM, hFM);

    // Save
    cFM->Update();
    if (filePath != ""){
        cFM->SaveAs((filePath.c_str()));
    }
}

/**
 * @brief Plot A 3D Flood Map
 * 
 * @param FloodMap Raw 3D flood map data to be plotted
 * @param filePath Set file path. Does not save if "".
 * @param Title Set Title. Default Title = "Flood Map"
 * @param cWidth Width of Canvas
 * @param cWidth Height of Canvas
*/
void Plot3DFloodMap(const vector<FloodMapPoint3D>& FloodMap, string filePath, string Title, int cWidth, int cHeight) {

    // Set Title
    if (Title == "") {Title = "3D Flood Map";}

    // Use OpenGL for Plotting
    gStyle->SetCanvasPreferGL(kTRUE);

    // Create Canvas
    TCanvas *cFM = new TCanvas("cFM", Title.c_str(), cWidth, cHeight);

    // Create Graph
    TGraph2D *dFM = new TGraph2D(FloodMap.size());
    dFM->SetTitle((Title + ";U (mm);V (mm); W").c_str());

    // Fill Graph
    for(int i = 0; i < FloodMap.size(); i++){dFM->SetPoint(i, FloodMap[i].u, FloodMap[i].v, FloodMap[i].w);}

    // Set Visual Properties
    dFM->SetMarkerStyle(20);
    dFM->SetMarkerSize(0.4);

    // Draw
    cFM->cd();
    dFM->Draw("GLPCOL");
    cFM->Update();

    // Save
    if (filePath != "") {cFM->SaveAs((filePath.c_str()));}

}

/**
 * @brief Plot the 1D distributions of the measured W variable for all pixels
 * 
 * @param WDistributions A 1D vector of the collected W distributions
 * @param folderPath The absolute path to the folder where the distributions are to be saved
 * @param cWidth The width of the Canvas
 * @param cHeight The height of the Canvas
*/
void PlotWDistributions(vector<TH1F*> WDistributions, string folderPath, int cWidth, int cHeight) {

    for (int i = 0; i < WDistributions.size(); i++) {

        // Create Canvas
        TCanvas* cW = new TCanvas(Form("cW_%d",i), Form("Distribution of W : Pixel %d", i), cWidth, cHeight);

        // Plot
        WDistributions[i]->Draw("HIST");
        cW->Modified();
        cW->Update();

        // Format
        FormatPlot1D(cW, WDistributions[i]);

        // Save
        if (folderPath != "" && WDistributions[i]->GetEntries() != 0) {
            cW->SaveAs((folderPath + "/W_" + to_string(i) + ".png").c_str());
        }

    }

}

/**
 * @brief Plot the 1D distribution of the known DOI vs the measured W variable for all pixels with enough stats
 * 
 * @param DOIData A 3D vector of the collected DOI Data
 * @param folderPath The absolute path to the folder where the distributions are to be saved
 * @param cWidth The width of the Canvas
 * @param cHeight The height of the Canvas
*/
void PlotTrueDOIvsW_1D(vector<vector<DOIBin>> DOIPixelBins, string folderPath, string hTitles, int cWidth, int cHeight){

    // Set Titles
    if (hTitles == "") {hTitles = "Distribution of W Seperated by True DOI";}

    // Loop Over All Pixels
    for (int pixel = 0; pixel < DOIPixelBins.size(); pixel++){

        if (DOIPixelBins[pixel].size() > 0) {

            // Create Canvas
            TCanvas* cW = new TCanvas(Form("cW_%d",pixel), Form("Distribution of W Split by True DOI: Pixel %d", pixel), cWidth, cHeight);

            // Create Legend
            TLegend* leg = new TLegend(0.15, 0.60, 0.29, 0.88);
            leg->SetBorderSize(1);
            leg->SetFillStyle(1001);
            leg->SetTextSize(0.025);

            // Loop Over All Bins
            DOIPixelBins[pixel][0].hist->Draw("HIST");
            for (int bin = 0; bin < DOIPixelBins[pixel].size(); bin++){

                // Turn Off Stats Bar
                DOIPixelBins[pixel][bin].hist->SetStats(0);

                // Set Colour of Histogram
                DOIPixelBins[pixel][bin].hist->SetLineColor(bin + 2);
                DOIPixelBins[pixel][bin].hist->SetFillColorAlpha(bin + 2, 0.5f);

                // Set Colour of Fitted Gaussian
                TF1* gausFit = DOIPixelBins[pixel][bin].hist->GetFunction("gaus");
                if (gausFit != nullptr) {gausFit->SetLineColor(bin + 2);}

                // Plot Histogram
                if (bin == 0) {
                    DOIPixelBins[pixel][bin].hist->Draw("HIST");
                } else {
                    DOIPixelBins[pixel][bin].hist->Draw("SAME");
                }
                cW->Modified();
                cW->Update();

                // Add Legend Entry
                leg->AddEntry(DOIPixelBins[pixel][bin].hist, Form("z = %.2f mm", DOIPixelBins[pixel][bin].trueDOI), "f");

            }

            // Draw Legend
            leg->Draw();

            // Save
            if (folderPath != "") {
                cW->SaveAs((folderPath + "/TrueDOIvsW_" + to_string(64 + pixel) + ".png").c_str());
            }


        }
    }

}

/**
 * @brief Plot the 2D distribution of the known DOI vs the measured W variable for all pixels with enough stats
 * 
 * @param DOIData A 3D vector of the collected DOI Data
 * @param folderPath The absolute path to the folder where the distributions are to be saved
 * @param minEntriesThe minimum number of entries per plot
 * @param cWidth The width of the Canvas
 * @param cHeight The height of the Canvas
*/
void PlotTrueDOIvsW_2D(vector<vector<vector<float>>> DOIData, string folderPath, int minEntries, int cWidth, int cHeight)
{
    for (int pixel = 0; pixel < DOIData.size(); pixel++)
    {
        if (DOIData[pixel][0].size() > minEntries){

            // Create A Canvas
            TCanvas *cDOIW2D = new TCanvas(
                Form("cDOIW2D_%d", pixel),
                Form("Measured W vs True DOI 2D Distribution : Pixel %d", pixel),
                cWidth,
                cHeight
                );

            // Create 2D Histogram
            float min_w = *min_element(DOIData[pixel][1].begin(), DOIData[pixel][1].end());
            float max_w = *max_element(DOIData[pixel][1].begin(), DOIData[pixel][1].end());
            int no_bins_w = (max_w - min_w ) / 0.01;
            TH2F *hDOIW2D = new TH2F(
                Form("hDOIvsW_%d", pixel),
                Form("Measured W vs True DOI 2D Distribution : Pixel %d;True DOI;W", pixel + 64),
                45, -7.5, 7.5,
                no_bins_w,  min_w, max_w
            );

            // Fill Histogram
            for (int i = 0; i < DOIData[pixel][0].size(); i++)
            {
                float trueZ = DOIData[pixel][0][i];
                float W = DOIData[pixel][1][i];
                hDOIW2D->Fill(trueZ, W);
            }

            // Draw Plot
            hDOIW2D->Draw("COLZ");
            cDOIW2D->Modified();
            cDOIW2D->Update();

            // Format Plot
            FormatPlot2D(cDOIW2D, hDOIW2D);

            // Save Plot
            if (folderPath != "")
            {
                cDOIW2D->SaveAs((folderPath + "/TrueDOIvsW_" + to_string(64 + pixel) + ".png").c_str());
            }
        }
    }
}

void PlotDOIFunction(vector<vector<DOIBin>> DOIPixelBins, vector<pair<float,float>> DOIFunctionParameters, string folderPath, int cWidth, int cHeight) {

    // Loop Over All Pixels
    for (size_t pixel = 0; pixel < DOIPixelBins.size(); pixel++) {
        
        // Check if There was enough Data
        if (!DOIPixelBins[pixel].empty()) {

            // Extract the Data
            vector<double> TrueDOIs;
            vector<double> WMeans;
            vector<double> WStdDev;
            
            TrueDOIs.reserve(DOIPixelBins[pixel].size());
            WMeans.reserve(DOIPixelBins[pixel].size());
            WStdDev.reserve(DOIPixelBins[pixel].size());

            for (const DOIBin& Bin : DOIPixelBins[pixel]) {
                if (Bin.mean != -1) {
                TrueDOIs.push_back(static_cast<double>(Bin.trueDOI));
                WMeans.push_back(static_cast<double>(Bin.mean));
                WStdDev.push_back(static_cast<double>(Bin.stddev));
                }
            }
            
            // Check That enough Points were acquired
            if (TrueDOIs.size() > 5) {

                // Create Graph
                TGraphErrors *funcGraph = new TGraphErrors(static_cast<int>(TrueDOIs.size()), TrueDOIs.data(), WMeans.data(), nullptr, WStdDev.data());
                funcGraph->SetTitle(("DOI Calibration Curve : Pixel " + to_string(64 + pixel) + ";True DOI (mm);W").c_str());
                funcGraph->SetMarkerStyle(20);
                funcGraph->SetMarkerSize(0.8);
                funcGraph->SetMarkerColor(kBlue + 1);
                funcGraph->SetLineColor(kBlue + 1);

                // Create Linear Function
                string funcName = "f_doi_pixel_" + to_string(pixel);
                TF1 *fitFunc = new TF1(funcName.c_str(), "[0] + [1]*x", TrueDOIs.front(), TrueDOIs.back());
                
                // Extract parameters (pair: first = intercept [0], second = slope [1])
                float intercept = DOIFunctionParameters[pixel].first;
                float slope     = DOIFunctionParameters[pixel].second;

                fitFunc->SetParameter(0, intercept);
                fitFunc->SetParameter(1, slope);
                fitFunc->SetLineColor(kRed + 1);
                fitFunc->SetLineWidth(2);

                // Create Canvas
                string canvasName = "c_doi_" + to_string(pixel);
                TCanvas *c = new TCanvas(canvasName.c_str(), "DOI Function Canvas", cWidth, cHeight);
                c->SetGrid();

                // Draw Graph and Function
                funcGraph->Draw("AP");
                fitFunc->Draw("SAME");

                // Add Legend
                TLegend *leg = new TLegend(0.15, 0.75, 0.45, 0.88);
                leg->SetBorderSize(1);
                leg->SetFillStyle(1001);
                leg->AddEntry(funcGraph, "DOI Bins", "pe");
                leg->AddEntry(fitFunc, Form("Fit: w = %.3f + %.3fz", intercept, slope), "l");
                leg->Draw();

                c->Update();

                // Save Plot
                if (!folderPath.empty()) {
                    string filename = folderPath + "/DOIFunction_" + to_string(64 + pixel) + ".png";
                    c->SaveAs(filename.c_str());
                }

            }
        }
    }
}

void PlotDOIResolutions(vector<DOIRes> DOIResolutions, string folderPath, int cWidth, int cHeight){

    for (int pixel = 0; pixel < DOIResolutions.size(); pixel++){

        if (DOIResolutions[pixel].hist->GetEntries() > 0) {

            // Create Canvas
            TCanvas *cDOIRes = new TCanvas(
            Form("cDOIRes_%d", pixel),
            Form("Measured W vs True DOI 2D Distribution : Pixel %d", pixel),
            cWidth,
            cHeight
            );

            // Set Stats to Off
            DOIResolutions[pixel].hist->SetStats(0);

            // Plot
            DOIResolutions[pixel].hist->Draw("HIST");
            cDOIRes->Modified();
            cDOIRes->Update();
            FormatPlot1D(cDOIRes, DOIResolutions[pixel].hist);

            // Get Minimum and Maximum
            double xMin = DOIResolutions[pixel].hist->GetXaxis()->GetXmin();
            double xMax = DOIResolutions[pixel].hist->GetXaxis()->GetXmax();

            // Create Gaussian Function
            TF1 *fGaus = new TF1(
                Form("fGaus_%d", pixel),
                "gaus",
                xMin,
                xMax
            );
            fGaus->SetParameter(0, DOIResolutions[pixel].amplitude);
            fGaus->SetParameter(1, DOIResolutions[pixel].mean);
            fGaus->SetParameter(2, DOIResolutions[pixel].stddev);

            // Draw Gaussian on top of the histogram
            fGaus->Draw("SAME");

            // Create Custom Stats Bar (NDC coordinates: x1, y1, x2, y2)
            TPaveStats* stats = new TPaveStats(0.68, 0.72, 0.90, 0.90, "NDC");
            stats->SetBorderSize(1);
            stats->SetFillStyle(0);
            stats->SetTextColor(kBlack);
            stats->SetTextSize(0.03);

            // Extract values and calculate FWHM
            double entries = DOIResolutions[pixel].hist->GetEntries();
            double mean    = DOIResolutions[pixel].mean;
            double fwhm    = 2.355 * DOIResolutions[pixel].stddev;

            // Add text lines
            stats->AddText("Stats");
            stats->AddText(Form("Entries = %.0f", entries));
            stats->AddText(Form("Mean = %.3f", mean));
            stats->AddText(Form("FWHM = %.3f", fwhm));
            
            // Draw custom stats box
            stats->Draw();

            if (!folderPath.empty()) {
                cDOIRes->SaveAs((folderPath + "/DOIError_" + to_string(64 + pixel) + ".png").c_str());
            }
        }

    }
}

void PlotDOIResPosition(vector<DOIRes> DOIResolutions, vector<pair<int, int>> sipm_map, string filePath, string Title, int cWidth, int cHeight){

    // Set Titles
    if (Title == "") {
        Title = "511keV Peak Position vs Pixel Position";
    }

    // Create Canvas
    TCanvas* cDR = new TCanvas("cDR", Title.c_str(), cWidth, cHeight);
    TH2F *hDR = new TH2F("hDR", (Title + ";Column;Row; DOI Resolution (mm)").c_str(), 8, 0, 8, 8, 0, 8);

    // Fill DR Histogram
    for (int i = 0; i < DOIResolutions.size(); i++){
        if (DOIResolutions[i].stddev != -1){
            int x = sipm_map[i].first;
            int y = sipm_map[i].second;
            hDR->SetBinContent(x+1, y+1, DOIResolutions[i].stddev * 2.355);
        }
    }

    // Plot and Format
    cDR->cd(); hDR->Draw("COLZ");
    cDR->Update();
    FormatPlot2D(cDR, hDR);

    // Save
    cDR->Update();
    if (filePath != ""){
        cDR->SaveAs((filePath.c_str()));
    }

}

void PlotDOIResVSCounts(vector<DOIRes> DOIResolutions, string filePath, string Title, int cWidth, int cHeight){

    if (Title == "") {
        Title = "DOI Resolution VS Counts";
    }

    // Get the Data
    vector<float> Counts;
    vector<float> Resolutions;
    int n = 0;
    for (DOIRes res: DOIResolutions) {
        if (res.stddev != -1){
            Counts.push_back(res.hist->GetEntries());
            Resolutions.push_back(res.stddev * 2.355);
            n = n+1;
        }
    }

    // Make Graph and Canvas
    TCanvas *cDRC = new TCanvas("cDRC", Title.c_str(), cWidth, cHeight);
    TGraph *gDRC = new TGraph(n, Resolutions.data(), Counts.data());
    gDRC->SetTitle((Title + ";DOI Resolution (mm); Counts").c_str());
    gDRC->SetMarkerStyle(20);
    gDRC->SetMarkerSize(1.2);
    gDRC->SetMarkerColor(kBlue + 1);

    // Plot and Format
    cDRC->cd(); gDRC->Draw("AP");
    cDRC->Update();

    // Save
    if (filePath != ""){
        cDRC->SaveAs((filePath.c_str()));
    }
}

void PlotDOIResVSER(vector<DOIRes> DOIResolutions, vector<EnergyPeak> EnergyPeaks, string filePath, string Title, int cWidth, int cHeight) {

    if (Title == "") {
        Title = "DOI Resolution VS Energy Resolution";
    }

    // Get the Data
    vector<float> ER;
    vector<float> DR;
    int n = 0;
    for (int i = 0; i < DOIResolutions.size(); i++) {
        if (DOIResolutions[i].stddev != -1){
            ER.push_back(EnergyPeaks[i].er);
            DR.push_back(DOIResolutions[i].stddev * 2.355);
            n = n+1;
        }
    }

    // Make Graph and Canvas
    TCanvas *cDRER = new TCanvas("cDRC", Title.c_str(), cWidth, cHeight);
    TGraph *gDRER = new TGraph(n, DR.data(), ER.data());
    gDRER->SetTitle((Title + ";DOI Resolution (mm); Energy Resolution (%)").c_str());
    gDRER->SetMarkerStyle(20);
    gDRER->SetMarkerSize(1.2);
    gDRER->SetMarkerColor(kBlue + 1);

    // Plot and Format
    cDRER->cd(); gDRER->Draw("AP");
    cDRER->Update();

    // Save
    if (filePath != ""){
        cDRER->SaveAs((filePath.c_str()));
    }

}

void PlotDOIResBins(vector<vector<pair<float,DOIRes>>> DOIResBins, string folderPath, string Title, int cWidth, int cHeight) {

    if (Title == "") {
        Title = "DOI Resolution VS True DOI Bin Position";
    }

    // Loop Over All Pixels
    for (int pixel = 0; pixel < DOIResBins.size(); pixel++){

        // Get the Data
        vector<float> TrueDOI;
        vector<float> DR;
        int n = 0;
        for (int i = 0; i < DOIResBins[pixel].size(); i++) {
            if (DOIResBins[pixel][i].second.stddev != -1){
                TrueDOI.push_back(DOIResBins[pixel][i].first);
                DR.push_back(DOIResBins[pixel][i].second.stddev * 2.355);
                n = n+1;
            }
        }
        
        if (n > 2) {
            // Make Graph and Canvas
            TCanvas *cDRBin = new TCanvas("cDRBin", Title.c_str(), cWidth, cHeight);
            TGraph *gDRBin = new TGraph(n, TrueDOI.data(), DR.data());
            gDRBin->SetTitle((Title + ";True DOI Bin (mm); DOI Resolution (mm)").c_str());
            gDRBin->SetMarkerStyle(20);
            gDRBin->SetMarkerSize(1.2);
            gDRBin->SetMarkerColor(kBlue + 1);

            // Plot and Format
            cDRBin->cd(); gDRBin->Draw("AP");
            cDRBin->Update();

            // Save
            if (folderPath != ""){
                cDRBin->SaveAs((folderPath + "/DOIErrorBins_" + to_string(64 + pixel) + ".png").c_str());
            }
        }

    }

}

void Plot1DisDOIResolutions(vector<DOIRes> DOIResolutions, string filePath, string Title, int cWidth, int cHeight){
    
    if (Title == ""){
        Title = "1D Distribution of DOI Resolutions";
    }

    // Create Canvas
    TCanvas* cDR = new TCanvas("cDR", Title.c_str(), cWidth, cHeight);
    TH1F* hDR = new TH1F("hDR", Form("%s; DOI Resolution (%%); Counts", Title.c_str()), 25, 0, 50);

    // Fill Histogram
    for (DOIRes res : DOIResolutions) {
        if (res.stddev != -1) {hDR->Fill(res.stddev * 2.355);}
    }

    // Plot
    cDR->cd();
    hDR->Draw("HIST");

    // Fit and Draw Gaussian
    // vector<double> gausParams = fitGaus(hDR, 15);
    // drawGaus(gausParams, {0,30});

    // Format Plot
    FormatPlot1D(cDR, hDR);

    // Save Plot
    cDR->SaveAs((filePath).c_str());
}

void PlotDOIResVSGradient(vector<DOIRes> DOIResolutions, vector<pair<float,float>> DOIFunctionParameters, string filePath, string Title, int cWidth, int cHeight) {

    if (Title == ""){
        Title = "DOI Resolution VS Gradient";
    }

    // Get the Data
    vector<float> Gradient;
    vector<float> DR;
    int n = 0;
    for (int i = 0; i < DOIResolutions.size(); i++) {
        if (DOIResolutions[i].stddev != -1){
            Gradient.push_back(DOIFunctionParameters[i].second);
            DR.push_back(DOIResolutions[i].stddev * 2.355);
            n = n+1;
        }
    }

    // Make Graph and Canvas
    TCanvas *cDRGrad = new TCanvas("cDRGrad", Title.c_str(), cWidth, cHeight);
    TGraph *gDRGrad = new TGraph(n, DR.data(), Gradient.data());
    gDRGrad->SetTitle((Title + ";DOI Resolution (mm); DOI Function Gradient").c_str());
    gDRGrad->SetMarkerStyle(20);
    gDRGrad->SetMarkerSize(1.2);
    gDRGrad->SetMarkerColor(kBlue + 1);

    // Plot and Format
    cDRGrad->cd(); gDRGrad->Draw("AP");
    cDRGrad->Update();

    // Save
    if (filePath != ""){
        cDRGrad->SaveAs((filePath.c_str()));
    }

}

/**
 * @brief Fit a Gaussian to a 1D histogram.
 * 
 * @param hist Histrogram to be fitted to.
 * @param fitWidth The width around the peak fitted to
*/
vector<double> fitGaus(TH1F* hist, double fitWidth) {

    // Eastimate mean as the Maximum bin count
    int maxBin = hist->GetMaximumBin();
    double mean = hist->GetBinCenter(maxBin);

    // Fit gaussian around peak
    hist->Fit("gaus", "Q", "", mean - fitWidth/2, mean + fitWidth/2);

    // Check if the fit was successful
    if(hist->GetFunction("gaus") == nullptr) {
        cout << "Failed Gaussian Fit\n";
        return {-1, -1, -1};
    }

    // Get Gaus Parameters
    double amplitide = hist->GetFunction("gaus")->GetParameter(0);
    mean = hist->GetFunction("gaus")->GetParameter(1);
    double sigma = hist->GetFunction("gaus")->GetParameter(2);

    return {amplitide, mean, sigma};
}

/**
 * @brief Draw a fitted gaussian. Must be run after canvas is set.
 * 
 * @param gausParams Fitetd gaussian function parameters.
 * @param drawLimits Minimum and maximum hstogram limits to draw across.
*/
void drawGaus(vector<double> gausParams, pair<double,double> drawLimits){

    // Check if Gaus fitted successfully
    if (gausParams[0] != -1) {

        // Create Function object
        TF1* gaus = new TF1(
            Form("gaus_%f", gausParams[1]),
            "gaus",
            drawLimits.first,
            drawLimits.second
        );

        // Set Parameters
        gaus->SetParameter(0, gausParams[0]);
        gaus->SetParameter(1, gausParams[1]);
        gaus->SetParameter(2, gausParams[2]);

        //  Draw
        gaus->Draw("SAME");

    }
}

// Move Z Bar
void MoveZBar(TH2F* hist, float x1, float x2){
    gPad->Update();
    TPaletteAxis *palette = (TPaletteAxis*)hist->GetListOfFunctions()->FindObject("palette");
    if(palette){
        palette->SetX1NDC(x1);
        palette->SetX2NDC(x2);
    }
}

// Change Title Size
void ChangeTitleSize(TCanvas* canvas, double size){
    canvas->Update();
    TPaveText *pt = (TPaveText*)canvas->GetPrimitive("title");
    if (pt) {
        pt->SetTextSize(size);
        canvas->Modified();
    }
}

/**
 * @brief Format a 1D plot to a generic style. Run after drawing the histograms
 * 
 * Change the axis title font size. Change the title font size. Change left margin size. Run after drawing the histograms.
 * 
 * @param canvas
 * @param hist 1D Histogram
 * @param aSize Font size of axis titles
 * @param tSize Font size of title
 * @param leftMargin Size of left margin
*/
void FormatPlot1D(TCanvas* canvas, TH1F* hist, double aSize, double tSize, double leftMargin) {

    // Set Axis Title Sizes
    hist->GetXaxis()->SetTitleSize(aSize);
    hist->GetYaxis()->SetTitleSize(aSize);

    // Set Left Margin
    canvas->SetLeftMargin(0.15);

    // Change Title Size
    canvas->Update();
    TPaveText *pt = (TPaveText*)canvas->GetPrimitive("title");
    if (pt) {
        pt->SetTextSize(tSize);
        canvas->Modified();
    }

    // Save Changes to Canvas
    canvas->Modified();
    canvas->Update();
}

/**
 * @brief Format a 2D plot to a generic style.
 * 
 * Change the axis title font size. Change the title font size. Change left margin size. Run after drawing the histograms.
 * 
 * @param canvas
 * @param hist 2D Histogram
 * @param aSize Font size of axis titles
 * @param tSize Font size of title
 * @param leftMargin Size of left margin
*/
void FormatPlot2D(TCanvas* canvas, TH2F* hist, double aSize, double tSize, double leftMargin) {

    // Set Axis Title Sizes
    hist->GetXaxis()->SetTitleSize(aSize);
    hist->GetYaxis()->SetTitleSize(aSize);
    hist->GetZaxis()->SetTitleSize(aSize);

    // Set Margins
    canvas->SetLeftMargin(0.1);
    canvas->SetRightMargin(0.15);
    canvas->SetBottomMargin(0.10);
    canvas->SetTopMargin(0.08);

    // Change Title Size
    canvas->Update();
    TPaveText *pt = (TPaveText*)canvas->GetPrimitive("title");
    if (pt) {
        pt->SetTextSize(tSize);
        canvas->Modified();
    }

    // Move Colour Pallete and Z Axis Tit;e
    hist->GetZaxis()->SetTitleOffset(1.3);
    TPaletteAxis* palette = (TPaletteAxis*)hist->GetListOfFunctions()->FindObject("palette");
    if (palette) {
        palette->SetX1NDC(0.87);
        palette->SetX2NDC(0.89);
    }

    // Change Stats Bar Placement
    TPaveStats *st = (TPaveStats*)
    hist->FindObject("stats");
    if (st) {
        st->SetX1NDC(0.12); // left
        st->SetX2NDC(0.32); // right
        st->SetY1NDC(0.75); // bottom
        st->SetY2NDC(0.90); // top
    }

    // Save Changes to Canvas
    canvas->Modified();
    canvas->Update();
}