#include "Timing.h"

// Get coincidence Time spectrums
vector<TH1F*> GetChanCTCoinc(char filePath[1024], vector<EnergyPeak> EnergyPeaks, int NumPixels, bool multiplex, string hTitles, int histLim, int noBins, vector<vector<double>> calFuncParams, vector<pair<int,int>> pixelMap){

    // Set hTitles
    if (hTitles == ""){
        hTitles = "Coincidence Timing Spectrum";
    }

    // Create Coincidence Iterator
    CoincidenceIterator c_iter(filePath);
    Coincidence coinc;

    // Initialize Coincidence Time Spectra
    std::vector<TH1F*> CoincTimingSpectra;
    int nCoinc = PixPerModule * PixPerModule;
    for (int i = 0; i < nCoinc; i++) {
        CoincTimingSpectra.push_back(new TH1F(Form("hCT_%d", i), Form("%s: %d; #Delta t = t_{1} - t_{2} (ps); Counts", hTitles.c_str(), i), noBins, -histLim, histLim));
    }

    // Iterate over all Coincidences
    c_iter.reset();
    while (c_iter.next(coinc)) {
        // Check that coincidence groups arent empty
        if (!coinc.coinc1.empty() && !coinc.coinc2.empty()) {
            
            // Initialize Pixel IDs
            int pixID1 = -1;
            int pixID2 = -1;

            // Get Pixel ID
            if (multiplex){
                if (coinc.coinc1.size() >= 2 && coinc.coinc2.size() >= 2){
                    pixID1 = ChannelToPixelMultiplex2Mod(coinc.coinc1[0].id, coinc.coinc1[1].id);
                    pixID2 = ChannelToPixelMultiplex2Mod(coinc.coinc2[0].id, coinc.coinc2[1].id);
                }
            }else{
                pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
                pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);
            }

            // Check if pixelID's are valid
            if (pixID1 == -1 || pixID2 == -1) continue;

            // Find the CT histogram index
            int pairID = GetPixelPairID(pixID1, pixID2);

            // Check that peak has bean characterized for both pixels
            if (EnergyPeaks[pixID1].peakPos != -1 && EnergyPeaks[pixID2].peakPos != -1){

                // Get the energies
                float e1, e2;
                if (multiplex){
                    GetMultiplexedEnergy(coinc, e1, e2);
                }else{
                    if (calFuncParams.empty()) {
                        e1 = coinc.coinc1.front().e;
                        e2 = coinc.coinc2.front().e;
                    } else {
                        e1 = RealEnergy(coinc.coinc1.front().e, calFuncParams[pixID1]);
                        e2 = RealEnergy(coinc.coinc2.front().e, calFuncParams[pixID2]);
                    }
                }

                // Sum surrounding Pixels if pixelMapping provided
                if (!(pixelMap.empty())) {
                    SumSurrHits(coinc, e1, e2, calFuncParams, pixelMap);
                }

                // Check that the coincidence is within valid energy range
                bool valid_coinc = CheckValidCoinc(EnergyPeaks[pixID1], EnergyPeaks[pixID2], e1, e2);

                // Check its a valid CT
                if (valid_coinc){
                    
                    // Get coincidence time
                    long long ct;
                    if (multiplex){
                        long long ct1;
                        long long ct2;
                        GetMultiplexedTime(coinc, ct1, ct2);
                        ct = ct1 - ct2;
                    }else{
                        ct = coinc.coinc1.front().time - coinc.coinc2.front().time;
                    }

                    // Fill the CT histogram
                    CoincTimingSpectra[pairID]->Fill(ct);
                }
            }
        }
    }

    return CoincTimingSpectra;
}

vector<vector<TH1F*>> GetChanCTCoincParam(char filePath[1024], char indexFile[1024], vector<vector<EnergyPeak>> EnergyPeaks, int NumPixels, bool multiplex, string hTitles, int histLim, int noBins) {

    // Set hTitles
    if (hTitles == ""){
        hTitles = "Coincidence Timing Spectrum";
    }

    // Create Coincidence Iterator
    CoincidenceIterator c_iter(filePath, indexFile);
    Coincidence coinc;

    // Initialize Coincidence Time Spectra
    int nSteps = c_iter.GetScanSteps().size();
    vector<vector<TH1F*>> CoincTimingSpectra(nSteps);
    int nCoinc = PixPerModule * PixPerModule;
    for (int k = 0; k < nSteps; k++) {
        for (int i = 0; i < nCoinc; i++) {
            CoincTimingSpectra[k].push_back(new TH1F(Form("hCT_%d_%d", k, i), Form("%s: %d; Time Difference (ps); Counts", hTitles.c_str(), i), noBins, -histLim, histLim));
        }
    }

    // Iterate over all Coincidences
    c_iter.reset();
    int stepIndex = 0;
    while (c_iter.next(coinc)) {
        // Check that coincidence groups arent empty
        if (!coinc.coinc1.empty() && !coinc.coinc2.empty()) {
            
            // Initialize Pixel IDs
            int pixID1 = -1;
            int pixID2 = -1;

            // Get Pixel ID
            if (multiplex){
                if (coinc.coinc1.size() >= 2 && coinc.coinc2.size() >= 2){
                    pixID1 = ChannelToPixelMultiplex2Mod(coinc.coinc1[0].id, coinc.coinc1[1].id);
                    pixID2 = ChannelToPixelMultiplex2Mod(coinc.coinc2[0].id, coinc.coinc2[1].id);
                }
            }else{
                pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
                pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);
            }

            // Check if pixelID's are valid
            if (pixID1 == -1 || pixID2 == -1) continue;

            // Find the CT histogram index
            int pairID = GetPixelPairID(pixID1, pixID2);

            // Check that peak has bean characterized for both pixels
            if (EnergyPeaks[stepIndex][pixID1].peakPos != -1 && EnergyPeaks[stepIndex][pixID2].peakPos != -1){

                // Get the energies
                float e1, e2;
                if (multiplex){
                    GetMultiplexedEnergy(coinc, e1, e2);
                }else{
                    e1 = coinc.coinc1.front().e;
                    e2 = coinc.coinc2.front().e;
                }

                // Check that the coincidence is within valid energy range
                bool valid_coinc = CheckValidCoinc(EnergyPeaks[stepIndex][pixID1], EnergyPeaks[stepIndex][pixID2], e1, e2);

                // Check its a valid CT
                if (valid_coinc){
                    
                    // Get coincidence time
                    long long ct;
                    if (multiplex){
                        long long ct1;
                        long long ct2;
                        GetMultiplexedTime(coinc, ct1, ct2);
                        ct = ct1 - ct2;
                    }else{
                        ct = coinc.coinc1.front().time - coinc.coinc2.front().time;
                    }

                    // Fill the CT histogram
                    CoincTimingSpectra[stepIndex][pairID]->Fill(ct);
                }
            }
        }
        stepIndex = c_iter.GetCurrentStepIndex();
    }

    return CoincTimingSpectra;
}

// Get Multiplexed tIME
void GetMultiplexedTime(const Coincidence &coinc, long long &time1, long long &time2){
    // Calculate Time 1
    time1 = 0;
    for (int i = 0; i < coinc.header.n1; i++){
        time1 += coinc.coinc1[i].time;
    }
    if (coinc.header.n1 > 0) time1 /= coinc.header.n1;

    // Calculate Time 2
    time2 = 0;
    for (int i = 0; i < coinc.header.n2; i++){
        time2 += coinc.coinc2[i].time;
    }
    if (coinc.header.n2 > 0) time2 /= coinc.header.n2;
}

// Characterize the coincidence time spectrum
CT CharCT(TH1F *hCT, int fitWidth){
    // Find CT with the maximum bin
    int maxBin = hCT->GetMaximumBin();
    Float_t hMax= hCT->GetXaxis()->GetBinCenter(maxBin);
        
    // Fit a guassian
    hCT->Fit("gaus", "Q+", "", hMax-fitWidth, hMax+fitWidth);

    // Return -1 if the fit was unsucusessful
    if(hCT->GetFunction("gaus") == NULL) {return {-1,-1,-1};}

    // Extract parameters
    float mean = hCT->GetFunction("gaus")->GetParameter(1);
    float sigma = hCT->GetFunction("gaus")->GetParameter(2);
    float fwhm = 2.355 * sigma;

    // Return parameters
    return {fwhm, mean, sigma};
}

// Characterize all Coincidence Timing Spectra
vector<CT> CharCTs(vector<TH1F*> CoincTimingSpectra, int minEntries, int fitWidth) {

    // Initialize the Char vector
    vector<CT> CTs;
    CTs.resize(CoincTimingSpectra.size());

    // Characterize Coincidence Time Spectrums
    for (size_t i = 0; i < CoincTimingSpectra.size(); ++i) {
        if (CoincTimingSpectra[i]->GetEntries() > minEntries) {
            CTs[i] = CharCT(CoincTimingSpectra[i], fitWidth);
        } else {
            CTs[i] = {-1, -1, -1};
        }
    }

    return CTs;
}

// Time Offset Calibration
Eigen::VectorXd ComputeTimeOffsets(vector<CT> CTs, int numChannels) {

    // Get Number of Valid Pairs
    int numPairs = 0;
    for (CT  ct : CTs) {if (ct.mean != -1) numPairs += 1;}

    // Create Solution Matrices (Inizialize with Zeros)
    Eigen::MatrixXd A = Eigen::MatrixXd::Zero(numPairs + 1, numChannels);
    Eigen::MatrixXd b = Eigen::VectorXd::Zero(numPairs + 1);

    // Fill Equations
    int matrixPairID = 0;
    for (int i = 0; i < CTs.size(); i++) {
        if (CTs[i].mean != -1) {

            // Get Pixel IDs
            int pix_id1;
            int pix_id2;
            GetPixelIDs(i, pix_id1, pix_id2);
            pix_id2 += 64;

            // Add Values to Matrices (Add 1 for )
            A(matrixPairID, pix_id1) = 1.0;
            A(matrixPairID, pix_id2) = -1.0;
            b(matrixPairID) = CTs[i].mean;

            // Increase Matrix Pair ID
            matrixPairID += 1;
        }

    }

    // Constrain first channel to 0
    A(numPairs, 0) = 1.0;
    b(numPairs) = 0;

    // Solve 
    Eigen::VectorXd Offsets = A.bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(b);

    // Make All Offsets Positive
    double minOffset = Offsets.minCoeff();
    Offsets.array() -= minOffset;

    return Offsets;
}

// Save Offsets
void SaveOffsets(Eigen::VectorXd Offsets, string saveFile, int Mod1Num, int Mod2Num) {

    // Create file stream
    ofstream offsetFile(saveFile); 

    // Write Header
    offsetFile << "#portID\tslaveID\tchipID\tchannelID\ttOffset(ps)\n";

    // Set Precision
    offsetFile << std::scientific << std::setprecision(7);

    // Write Offsets
    for (int i = 0; i < Offsets.size(); i++) {

        // Set Chip and Chan ID
        int chipID;
        if (i < 64) {
            chipID = Mod1Num;
        } else {
            chipID = Mod2Num;
        } 
        int chanID = i % 64;

        // Write Result
        offsetFile << 0 << "\t" << 0 << "\t" << chipID << "\t" << chanID << "\t" << Offsets[i] << "\n";
    }

    // Close Files
    offsetFile.close();
}