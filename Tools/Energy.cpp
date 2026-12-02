#include "Energy.h"
#include "Position.h"

////// LOAD ENERGY SPECTRA //////

// Group Global Spectrum
 TH1F* GetGlobESGroup(char filePath[1024], string hTitle){

    // Set hTitle
    if (hTitle == ""){
        hTitle = "Global Energy Spectrum";
    }

    // Create global energy spectrum
    TH1F* hES = new TH1F("hES", Form("%s; Energy (ADC Units); Counts", hTitle.c_str()), 50*4, 0, 50);

    // Group Iterator
    GroupIterator g_iter(filePath);
    Group group;

    // Iterate over groups
    int i = 0;
    while (g_iter.next(group)){
        hES->Fill(group.singles.front().e);
    }

    return hES;
 }

// Group Channel Spectra
vector<TH1F*> GetChanESGroup(char filePath[1024], int numPixels, bool multiplex, vector<vector<double>> calParams, string hTitles, int histMax, int noBins){

    // Set hTitles
    if (hTitles == ""){
        hTitles = "Pixel Energy Spectrum";
    }

    // Energy Spectra Histograms
    vector<TH1F*> EnergySpectra;
    EnergySpectra.reserve(numPixels);
    for (int i = 0; i < numPixels; i++) {
        // Create Enery Spectra
        EnergySpectra.push_back(new TH1F(Form("hE_%d", i), Form("%s: ID %d; Energy (ADC Units); Counts", hTitles.c_str(), i), noBins, 0, histMax));
    }

    // Group Iterator
    GroupIterator g_iter(filePath);
    Group group;

    // Fill Energy Histograms
    while (g_iter.next(group)){
        // Get Pixel ID
        int pixID = -1;
        float e = -1;

        // Get Energy
        if (multiplex){

            // Convert multiplexed channels to pixel ID
            if (group.singles.size() >= 2){
                pixID = ChannelToPixelMultiplex2Mod(group.singles[0].id, group.singles[1].id);
            }

            // Check if pixelID is valid
            if (pixID == -1) continue;

            // Calculate energies
            e = GetMultiplexedEnergy(group);

        }else{
            // Get Pixel IDs
            pixID = ChannelToPixel2Mod(group.singles.front().id);

            // Check if pixelID's are valid
            if (pixID == -1) continue;

            // Calculate energies
            e = group.singles.front().e;
        }

        // Calibrate
        if (calParams.size() > 0) {
            if (calParams.size() == 1) { 
                e = RealEnergy(group.singles.front().e, calParams.front());
            }
            else {
                e = RealEnergy(group.singles.front().e, calParams[pixID]);
            }
        } else {
            e = group.singles.front().e;
        }

        // Fill pixel ES
        EnergySpectra[pixID]->Fill(e);
    }

    return EnergySpectra;
 }

// Group Multiplexed Channel Spectra
vector<TH1F*> GetMultChanESGroup(char filePath[1024], int numPixels, string hTitles, int histMax, int noBins){

    // Set hTitles
    if (hTitles == ""){
        hTitles = "Pixel Energy Spectrum";
    }

    // Energy Spectra Histograms
    vector<TH1F*> EnergySpectra;
    EnergySpectra.reserve(numPixels);
    for (int i = 0; i < numPixels; i++) {
        // Create Enery Spectra
        EnergySpectra.push_back(new TH1F(Form("hE_%d", i), Form("%s: ID %d; Energy (ADC Units); Counts", hTitles.c_str(), i), noBins, 0, histMax));
    }

    // Group Iterator
    GroupIterator g_iter(filePath);
    Group group;

    // Fill Energy Histograms
    while (g_iter.next(group)){
        // Get Pixel ID
        int pixID1 = -1;
        float e1 = -1;
        int pixID2 = -1;
        float e2 = -1;

        // Convert multiplexed channels to pixel ID
        if (group.singles.size() >= 2){

            // Get Pixel IDs
            pixID1 = ChannelToPixel2Mod(group.singles[0].id);
            pixID2 = ChannelToPixel2Mod(group.singles[1].id);

            // Check if pixelID's are valid
            if (pixID1 == -1 || pixID2 == -1) continue;

            // Calculate energies
            e1 = group.singles[0].e;
            e2 = group.singles[1].e;

            // Fill pixel ES
            EnergySpectra[pixID1]->Fill(e1);
            EnergySpectra[pixID2]->Fill(e2);
        }
    }

    return EnergySpectra;
 }

// Global and Group Spectra
pair<TH1F*, vector<TH1F*>> GetAllESGroup(char filePath[1024], int numPixels, bool multiplex, string hGlobTitle, string hChanTitles, int histMax, int noBins){

    // Set Titles
    if (hGlobTitle == ""){
        hGlobTitle = "Global Energy Spectrum";
    }
    if (hChanTitles == ""){
        hGlobTitle = "Pixel Energy Spectrum";
    }

    // Energy Energy Spectra
    TH1F* hGlobES= new TH1F("hES", Form("%s; Energy (ADC Units); Counts", hGlobTitle.c_str()), noBins, 0, histMax);
    vector<TH1F*> ChanES;
    ChanES.reserve(numPixels);
    for (int i = 0; i < numPixels; i++) {
        ChanES.push_back(new TH1F(Form("hE_%d", i), Form("%s: ID %d; Energy (ADC Units); Counts", hChanTitles.c_str(), i), noBins, 0, histMax));
    }

    // Group Iterator
    GroupIterator g_iter(filePath);
    Group group;

    // Fill Energy Histograms
    while (g_iter.next(group)){

        // Get Pixel ID (this needs to be updated for more than 2 modules)
        int pixID = -1;
        float e = -1;

        // Get Energies
        if (multiplex){

            // Convert multiplexed channels to pixel ID
            if (group.singles.size() >= 2){
                pixID = ChannelToPixelMultiplex2Mod(group.singles[0].id, group.singles[1].id);
            }

            // Check if pixelID is valid
            if (pixID == -1) continue;

            // Calculate energies
            e = GetMultiplexedEnergy(group);

        }else{
            // Get Pixel IDs
            pixID = ChannelToPixel2Mod(group.singles.front().id);

            // Check if pixelID's are valid
            if (pixID == -1) continue;

            // Calculate energies
            e = group.singles.front().e;
        }

        // Fill Pixel Energy Spectrum
        ChanES[pixID]->Fill(e);

        // Fill Global Energy SPectrum
        hGlobES->Fill(e);
    }

    return {hGlobES, ChanES};
}

// Coincidence Channel Spectra
vector<TH1F*> GetChanESCoinc(char filePath[1024], int numPixels, string hTitles, bool multiplex, vector<vector<double>> calParams, int histMax, int noBins, vector<pair<int, int>> pixelMap, float eCut) {
    
    // Set Titles
    if (hTitles == ""){
        hTitles = "Pixel Energy Spectrum";
    }

    // Create CoincidenceIterator and Coincidence
    CoincidenceIterator c_iter(filePath);
    Coincidence coinc;

    // Create Energy Spectra Histograms
    vector<TH1F*> EnergySpectra;
    EnergySpectra.reserve(numPixels);
    for (int i = 0; i < numPixels; i++) {
        EnergySpectra.push_back(new TH1F(Form("hE_%d", i), Form("%s: ID %d; Energy (keV); Counts", hTitles.c_str(), i), noBins, 0, histMax));
    }

    // Fill Energy Spectra
    c_iter.reset();
    while (c_iter.next(coinc)) {
        if (coinc.coinc1.size() > 0 && coinc.coinc2.size() > 0) {

            // Initilialize pixel IDs and energies
            int pixID1 = -1;
            int pixID2 = -1;
            float e1;
            float e2;

            // Get Pixel IDs
            pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
            pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);

            // Check if pixelID's are valid
            if (pixID1 == -1 || pixID2 == -1) continue;

            // Set Energy to energy of Max Hit
            e1 = coinc.coinc1.front().e;
            e2 = coinc.coinc2.front().e;

            // Initialize Valid Coincidence
            bool ValidCoinc = true;

            // Calibrate
            if (calParams.size() > 0) {
                if (calParams.size() == 1) { 
                    e1 = RealEnergy(e1, calParams.front());
                    e2 = RealEnergy(e2, calParams.front());
                }
                else {
                    e1 = RealEnergy(e1, calParams[pixID1]);
                    e2 = RealEnergy(e2, calParams[pixID2]);
                }

            }

            // Sum surrounding Pixels if pixelMapping provided
            if (!(pixelMap.empty())) {
                SumSurrHits(coinc, e1, e2, calParams, pixelMap, eCut);
            }
            
            // Fill Energy Histograms
            EnergySpectra[pixID1]->Fill(e1);
            EnergySpectra[pixID2]->Fill(e2);
        }
    }

    return EnergySpectra;
}

// Coincidence Channel Spectra
vector<TH1F*> GetChanESCoinc(char filePath[1024], int numPixels, const vector<const FloodMapClusters*>& fmClusters, string hTitles, vector<vector<double>> calParams, int histMax, int noBins, float eCut, const vector<vector<Position>>& pixelPositions, float sumDistance, float Epsilon){
    
    // Set Titles
    if (hTitles == ""){
        hTitles = "Pixel Energy Spectrum";
    }

    // Create CoincidenceIterator and Coincidence
    CoincidenceIterator c_iter(filePath);
    Coincidence coinc;

    // Create Energy Spectra Histograms
    vector<TH1F*> EnergySpectra;
    EnergySpectra.reserve(numPixels);
    for (int i = 0; i < numPixels; i++) {
        EnergySpectra.push_back(new TH1F(Form("hE_%d", i), Form("%s: ID %d; Energy (keV); Counts", hTitles.c_str(), i), noBins, 0, histMax));
    }

    // Fill Energy Spectra
    c_iter.reset();
    while (c_iter.next(coinc)) {
        if (coinc.coinc1.size() > 0 && coinc.coinc2.size() > 0) {

            // Initilialize pixel IDs and energies
            int pixID1 = -1;
            int pixID2 = -1;
            float e1;
            float e2;

            // Get Pixel IDs
            pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
            pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);

            // Check if pixelID's are valid
            if (pixID1 == -1 || pixID2 == -1) continue;

            // Set Energy to energy of Max Hit
            e1 = coinc.coinc1.front().e;
            e2 = coinc.coinc2.front().e;

            // Initialize Valid Coincidence
            bool ValidCoinc = true;

            // Calibrate
            if (calParams.size() > 0) {
                if (calParams.size() == 1) { 
                    e1 = RealEnergy(e1, calParams.front());
                    e2 = RealEnergy(e2, calParams.front());
                }
                else {
                    e1 = RealEnergy(e1, calParams[pixID1]);
                    e2 = RealEnergy(e2, calParams[pixID2]);
                }

                // Filter for Clusters
                if (fmClusters.size() > 0){

                    // Compute 3D Flood Map Points
                    vector<float> UVW1 = ComputeUVW(coinc.coinc1, pixelPositions[0], calParams, pixID1, sumDistance);
                    vector<float> UVW2 = ComputeUVW(coinc.coinc2, pixelPositions[1], calParams, pixID2, sumDistance);

                    // Check Cluster 
                    bool inCluster1 = inCluster(*fmClusters[0], {UVW1[0], UVW1[1], UVW1[2]}, Epsilon);
                    bool inCluster2 = inCluster(*fmClusters[1], {UVW2[0], UVW2[1], UVW2[2]}, Epsilon);

                    // Decide If Valid
                    if (!inCluster1 || !inCluster2) {ValidCoinc = false;}
                }

            }
            
            // Fill Energy Histograms
            if (ValidCoinc){
                EnergySpectra[pixID1]->Fill(e1);
                EnergySpectra[pixID2]->Fill(e2);
            }
        }
    }

    return EnergySpectra;
}

/**
 * @brief Get all Pixel Energy Spectra from coincindeces collected without a source present
 * 
 * @param filePath Absoulte Path to Coincindece File
 * @param numPixels Total number of pixels between all detector modules
 * @param hTitles Base title of the energy spectra
 * @param calParams Energy calibration parameters
 * @param histMax Maximum energy value in the energy spectra
 * @param noBins Total number of bins in the energy spectra
 * @param pixelMap Map pixel ID to the pixels physical location
 * @param eCut Minimum energy cut used for summing surrounding group energies
 * @param LaterTime Enter only the later time into the energy spectra
 * @param TDvsMinECut Minimum energy time difference cut bias and fitted lines
 * @param edgeOnly Apply the minimum energy time difference cut to only the pixels on the edge of teh detector module
 */
vector<TH1F*> GetChanESCoincNoSource(char filePath[1024], int numPixels, string hTitles, vector<vector<double>> calParams, int histMax, int noBins, vector<pair<int, int>> pixelMap, float eCut, bool LaterTime, pair<float,vector<TF1*>> TDvsMinECut, bool edgeOnly) {
    // Set Titles
    if (hTitles == ""){
        hTitles = "Pixel Energy Spectrum";
    }

    // Create CoincidenceIterator and Coincidence
    CoincidenceIterator c_iter(filePath);
    Coincidence coinc;

    // Create Energy Spectra Histograms
    vector<TH1F*> EnergySpectra;
    EnergySpectra.reserve(numPixels);
    for (int i = 0; i < numPixels; i++) {
        EnergySpectra.push_back(new TH1F(Form("hE_%d", i), Form("%s: ID %d; Energy (keV); Counts", hTitles.c_str(), i), noBins, 0, histMax));
    }

    // Fill Energy Spectra
    c_iter.reset();
    while (c_iter.next(coinc)) {
        if (coinc.coinc1.size() > 0 && coinc.coinc2.size() > 0) {

            // Get Pixel IDs
            int pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
            int pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);

            // Check if pixelID's are valid
            if (pixID1 == -1 || pixID2 == -1) continue;

            // Set Energy to energy of Max Hit
            float e1 = coinc.coinc1.front().e;
            float e2 = coinc.coinc2.front().e;

            // Calibrate
            if (calParams.size() > 0) {
                if (calParams.size() == 1) { 
                    e1 = RealEnergy(e1, calParams.front());
                    e2 = RealEnergy(e2, calParams.front());
                }
                else {
                    e1 = RealEnergy(e1, calParams[pixID1]);
                    e2 = RealEnergy(e2, calParams[pixID2]);
                }
            }

            // Sum surrounding Pixels if pixelMapping provided
            // if (!(pixelMap.empty())) {
            //     SumSurrHits(coinc, e1, e2, calParams, pixelMap, eCut);
            // }
            
            // Fill Energy Spectra with Relevant Cuts

            if (LaterTime && TDvsMinECut.first == -1){ // Later Time Cut Only

                if (coinc.coinc1.front().time > coinc.coinc2.front().time) {
                    EnergySpectra[pixID1]->Fill(e1);
                } else {
                    EnergySpectra[pixID2]->Fill(e2);
                }

            } else if (TDvsMinECut.first != -1) { // Minimum Time Difference Cut and Later Time Cut

                // Get Minimum Energy Time Difference Line
                TF1* minLine;
                if (coinc.coinc1.front().e < coinc.coinc2.front().e) { 
                    minLine = TDvsMinECut.second[pixID1];
                } else {
                    minLine = TDvsMinECut.second[pixID2];;
                }

                // Get Minimum Energy Time Difference
                float TD;
                if (coinc.coinc1.front().e < coinc.coinc2.front().e) {
                    TD = coinc.coinc2.front().time - coinc.coinc1.front().time;
                } else {
                    TD = coinc.coinc1.front().time - coinc.coinc2.front().time;
                }

                // Get Minimum Energy and PixelID
                float minE ;
                int pixIDminE;
                if (coinc.coinc1.front().e < coinc.coinc2.front().e) {
                    minE = coinc.coinc1.front().e;
                    pixIDminE = pixID1;
                } else {
                    minE = coinc.coinc2.front().e;
                    pixIDminE = pixID2;
                }

                // Check Minimum Energy TD Validity
                bool ValidMinETD = TD > minLine->Eval(minE) - TDvsMinECut.first;
                if (edgeOnly && !pixelMap.empty()) {
                    if (!(pixelMap[pixIDminE].first == 0 || pixelMap[pixIDminE].first == 7 || pixelMap[pixIDminE].second == 0 || pixelMap[pixIDminE].second == 7)){
                        ValidMinETD = true;
                    }
                }

                // Add Energy To Energy Spectra
                if (ValidMinETD) {
                    if (!LaterTime) {
                        EnergySpectra[pixID1]->Fill(e1); 
                        EnergySpectra[pixID2]->Fill(e2);
                    } else if (coinc.coinc1.front().time > coinc.coinc2.front().time) {
                         EnergySpectra[pixID1]->Fill(e1);
                    } else {
                        EnergySpectra[pixID2]->Fill(e2);
                    }
                }

            } else { // No Cuts
                EnergySpectra[pixID1]->Fill(e1);
                EnergySpectra[pixID2]->Fill(e2);
            }
        }
    }

    return EnergySpectra;
}

TH1F* GetGlobESCoinc(char filePath[1024], string hTitle, bool multiplex, vector<vector<double>> calParams, int histMax, int noBins) {
    
    // Set Title
    if (hTitle == ""){
        hTitle = "Global Energy Spectra";
    }

    // Create CoincidenceIterator and Coincidence
    CoincidenceIterator c_iter(filePath);
    Coincidence coinc;

    // Create Energy Spectra Histograms
    TH1F* EnergySpectrum = new TH1F(Form("hE_Glob"), Form("%s; Energy (QDC Units); Counts", hTitle.c_str()), noBins, 0, histMax);

    // Fill Energy Spectra
    c_iter.reset();
    while (c_iter.next(coinc)) {
        if (!coinc.coinc1.empty() && !coinc.coinc2.empty()) {

            // Initilialize pixel IDs and energies
            int pixID1 = -1;
            int pixID2 = -1;
            float e1;
            float e2;

            // Get Energies
            if (multiplex){
                // Convert multiplexed channels to pixel ID
                if (coinc.coinc1.size() >= 2 && coinc.coinc2.size() >= 2){
                    pixID1 = ChannelToPixelMultiplex2Mod(coinc.coinc1[0].id, coinc.coinc1[1].id);
                    pixID2 = ChannelToPixelMultiplex2Mod(coinc.coinc2[0].id, coinc.coinc2[1].id);
                }

                // Check if pixelID's are valid
                if (pixID1 == -1 || pixID2 == -1) continue;

                // Calculate energies
                GetMultiplexedEnergy(coinc, e1, e2);
                
            }else{
                // Get Pixel IDs
                pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
                pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);

                // Check if pixelID's are valid
                if (pixID1 == -1 || pixID2 == -1) continue;

                // Set Energy to energy of Max Hit
                e1 = coinc.coinc1.front().e;
                e2 = coinc.coinc2.front().e;

                // Calibrate
                if (calParams.size() > 0) {
                    if (calParams.size() == 1) { 
                        e1 = RealEnergy(e1, calParams.front());
                        e2 = RealEnergy(e2, calParams.front());
                    }
                    else {
                        e1 = RealEnergy(e1, calParams[pixID1]);
                        e2 = RealEnergy(e2, calParams[pixID2]);
                    }
                }
            }
            
            // Fill Energy Histograms
            EnergySpectrum->Fill(e1);
            EnergySpectrum->Fill(e2);
        }
    }

    return EnergySpectrum;
}

// Sum the energy of the Surrounding Hits
void SumSurrHits(Coincidence coinc, float& e1, float& e2, vector<vector<double>>& calFuncParam, vector<pair<int,int>>& pixelMap, float eCut) {
    
    // Get Main Pixel IDs
    int pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
    int pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);

    // Loop over pixel1 hits
    if (coinc.coinc1.size() > 1) {

        // Get Max Hit Position
        pair<int,int> maxHitPos = pixelMap[pixID1 % PixPerModule];

        for (int i = 1; i < coinc.coinc1.size(); i++){

            // Get Max Hit Positions
            pair<int,int> hitPos = pixelMap[coinc.coinc1[i].id % PixPerModule];

            // Get Hit Pixel ID
            int hitPixID = ChannelToPixel2Mod(coinc.coinc1[i].id);

            // Compute Pixel Offset
            int dx = abs(maxHitPos.first - hitPos.first);
            int dy = abs(maxHitPos.second - hitPos.second);

            // Add to energy if neighbouring pixel & Energy Cut
            if ((dx == 1 && dy == 0) || (dx == 0 && dy == 1)) {
                float hitE = 0;
                if (calFuncParam.size() > 0) {
                    if (calFuncParam.size() == 1) {
                        hitE = RealEnergy(coinc.coinc1[i].e, calFuncParam.front());
                    }
                    else {
                        hitE = RealEnergy(coinc.coinc1[i].e, calFuncParam[hitPixID]);
                    }
                } else {
                    hitE = coinc.coinc1[i].e;
                }
                if (hitE > eCut) {
                    e1 = e1 + hitE;
                }
            }
        }
    }

    // Loop over pixel1 hits
    if (coinc.coinc2.size() > 1) {
        
        // Get Max Hit Position
        pair<int,int> maxHitPos = pixelMap[pixID2 % PixPerModule];

        for (int i = 1; i < coinc.coinc2.size(); i++){

            // Get Hit Position
            pair<int,int> hitPos = pixelMap[coinc.coinc2[i].id % PixPerModule];

            // Get Hit Pixel ID
            int hitPixID = ChannelToPixel2Mod(coinc.coinc2[i].id);

            // Compute Pixel Offset
            int dx = abs(maxHitPos.first - hitPos.first);
            int dy = abs(maxHitPos.second - hitPos.second);

            // Add to energy if neighbouring pixel
            if ((dx == 1 && dy == 0) || (dx == 0 && dy == 1)) {
                float hitE = 0;
                if (calFuncParam.size() > 0) {
                    if (calFuncParam.size() == 1) { 
                        hitE = RealEnergy(coinc.coinc2[i].e, calFuncParam.front());
                    }
                    else {
                        hitE = RealEnergy(coinc.coinc2[i].e, calFuncParam[hitPixID]);
                    }
                } else {
                    hitE = coinc.coinc2[i].e;
                }
                if (hitE > eCut) {
                    e2 = e2 + hitE;
                }
            }
        }
    }
}

// Coincidence Channel Spectra from Parameter Sweep
vector<vector<TH1F*>> GetChanESCoincParam(char filePath[1024], char indexPath[1024], int numPixels, string hTitles, bool multiplex, int histMax, int noBins){
    // Set Titles
    if (hTitles == ""){
        hTitles = "Pixel Energy Spectrum";
    }

    // Create CoincidenceIterator and Coincidence
    CoincidenceIterator c_iter(filePath, indexPath);
    Coincidence coinc;

    // Create Energy Spectra Histograms
    int nSteps = c_iter.GetScanSteps().size();
    vector<vector<TH1F*>> EnergySpectra(nSteps);
    for (int k = 0; k < nSteps; k++){
        for (int i = 0; i < numPixels; i++) {
            EnergySpectra[k].push_back(new TH1F(Form("hE_%d_%d", k, i), Form("%s: ID %d; Energy (keV); Counts", hTitles.c_str(), i), noBins, 0, histMax));
        }
    }

    // Fill Energy Spectra
    c_iter.reset();
    int stepIndex = 0;
    while (c_iter.next(coinc)) {
        if (!coinc.coinc1.empty() && !coinc.coinc2.empty()) {

            // Initilialize pixel IDs and energies
            int pixID1 = -1;
            int pixID2 = -1;
            float e1;
            float e2;

            // Get Energies
            if (multiplex){
                // Convert multiplexed channels to pixel ID
                if (coinc.coinc1.size() >= 2 && coinc.coinc2.size() >= 2){
                    pixID1 = ChannelToPixelMultiplex2Mod(coinc.coinc1[0].id, coinc.coinc1[1].id);
                    pixID2 = ChannelToPixelMultiplex2Mod(coinc.coinc2[0].id, coinc.coinc2[1].id);
                }

                // Check if pixelID's are valid
                if (pixID1 == -1 || pixID2 == -1) continue;

                // Calculate energies
                GetMultiplexedEnergy(coinc, e1, e2);
            }else{
                // Get Pixel IDs
                pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
                pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);

                // Check if pixelID's are valid
                if (pixID1 == -1 || pixID2 == -1) continue;

                // Calculate energies
                e1 = coinc.coinc1.front().e;
                e2 = coinc.coinc2.front().e;
            }
            
            // Fill Energy Histograms
            EnergySpectra[stepIndex][pixID1]->Fill(e1);
            EnergySpectra[stepIndex][pixID2]->Fill(e2);
        }

        // Update Step Index
        stepIndex = c_iter.GetCurrentStepIndex();
    }

    return EnergySpectra;
}

////// CHARACTERIZE ENERGY SPECTRA //////

/**
 * @brief Find a set number of photopeaks in an energy spectra and fit a gussian to these peaks and return teh peak information as a vector of EnergyPeak's
 * 
 * @param hE Histogram containing energy spectra
 * @param numPeaks Number of photopeaks to search for
 * @param fitWidth Distance on either side of peak position to fit gaussian function.
 * @param minEntries Minimum number of entries in energy spectra
 * @param resolution Minimum seperation distance between found peaks. Set as a percentage of histogram max x value.
 * @param sigma The estimated standard deviation of the peaks to be searched for in the units of the histogram.
 * @param searchType The type of searching to be done. Sets what is plotted on canvas after conducting peak search (Default does nothing)
 * @param estPeakPositions Estimated peak position used in place of the searched peak positions are known.
 */
vector<EnergyPeak> CharEnergyPeaks(TH1F *hE, int numPeaks, int fitWidth, int minEntries, float resolution, float sigma, float minheight, string searchType, vector<Double_t> estPeakPositions){

    // Initialize Peaks
    vector<EnergyPeak> Peaks;
    Peaks.resize(numPeaks);
    for (EnergyPeak &peak : Peaks){
        peak = {-1, -1, -1, -1, -1, -1, {}, ""};
    }
    vector<Double_t> peakVals;

    // Check Entries Size
    if (hE->GetEntries() < minEntries) { 
        cout << "Not Enough entries energy char: " << hE->GetEntries() << "\n";
        return Peaks; 
    }

    if (!estPeakPositions.empty() && estPeakPositions.size() == numPeaks) { // Use Peak Estimated Positions

        peakVals = estPeakPositions;

    } else { // Search For the Peaks

        // Create Spectrum
        TSpectrum eSpec(numPeaks, resolution);

        // Search for peaks
        eSpec.Search(hE, sigma, searchType.c_str(), minheight);
        Int_t nPeaks = eSpec.GetNPeaks();

        // No peaks found
        if(nPeaks == 0) {
            cout << "No Peaks Found\n";
            return Peaks;
        }

        // Copy peaks to vector and sort
        Double_t *peakPositions = eSpec.GetPositionX();
        peakVals.assign(peakPositions, peakPositions + nPeaks);
        sort(peakVals.begin(), peakVals.end(), greater<Double_t>());

    }
    
    // Characterize each Peak
    int i = 0;
    for (EnergyPeak &peak : Peaks){

        // Set peak to max peak
        peak.peakPos = peakVals[i];

        // Fit histogram around peak
        hE->Fit("gaus", "Q", "", peak.peakPos - fitWidth, peak.peakPos + fitWidth);

        // Check if the fit was successful
        if(hE->GetFunction("gaus") == nullptr) {
            cout << "Failed Fit\n";
            return Peaks;
        }

        // Get mean and sigma from fit
        peak.peakPos = hE->GetFunction("gaus")->GetParameter(1);
        peak.sigma = hE->GetFunction("gaus")->GetParameter(2);

        // Get Mean Error
        peak.ppUncert = hE->GetFunction("gaus")->GetParError(1);

        // Calculate the FWHM
        peak.fwhm = 2.355 * peak.sigma;

        // Get Energy Resolution
        peak.er = (peak.fwhm / peak.peakPos) * 100;

        // Get fit Quality
        peak.redChi = hE->GetFunction("gaus")->GetChisquare()/hE->GetFunction("gaus")->GetNDF();
        peak.pVal = hE->GetFunction("gaus")->GetProb();

        // Get the number of entries in the histogram
        int binLow  = hE->FindBin(peak.peakPos - 2 * peak.sigma);
        int binHigh = hE->FindBin(peak.peakPos + 2 * peak.sigma);
        peak.nEntries = 0;
        for(int b = binLow; b <= binHigh; ++b){
            peak.nEntries += hE->GetBinContent(b);
        }

        // Set Fit Type
        peak.fitType = "Gaus";

        i++;
    }

    return Peaks;
}

// Characterize one peak in a set of Energy Spectra
vector<EnergyPeak> CharEnergyPeaks(vector<TH1F*> EnergySpectra, int numPixels, int fitWidth, int minEntries) {

    // Initialize All Energy Peaks
    vector<EnergyPeak> EnergyPeaks;
    EnergyPeaks.resize(numPixels);

    // Iterarte over all Pixels
    for (int i = 0; i < numPixels; i++){

        // Characterize Energy Peak
        EnergyPeaks[i] = CharEnergyPeaks(EnergySpectra[i], 1, fitWidth, minEntries).front();
    }

    return EnergyPeaks;
}

// Find and characterize a set number of peaks in spectrum
EnergyPeak CharEnergyPeakExp(TH1F *hE, int fitWidth, int minEntries, bool multiplex, float estPeakPos, float minPeakPos){

    // Initialize Peaks
    EnergyPeak peak = {-1, -1, -1, -1, -1, -1, {}, "", -1, -1};

    // Check Entries Size
    if (hE->GetEntries() < minEntries) { 
        cout << "Not Enough entries energy char: " << hE->GetEntries() << "\n";
        return peak; 
    }

    if (estPeakPos == -1){
        // Create Spectrum
        TSpectrum eSpec(1, 2);

        // Search For Peak
        if (minPeakPos != -1) {
            TH1F* hMinE = new TH1F(*hE);
            hMinE->GetXaxis()->SetRangeUser(minPeakPos,hE->GetXaxis()->GetXmax());
            eSpec.Search(hMinE, 1.5, " ", 0.08);
        } else {
            eSpec.Search(hE, 1.5, " ", 0.08);
        }
        
        Int_t nPeaks = eSpec.GetNPeaks();

        // No peaks found
        if(nPeaks == 0) {
            cout << "No Peaks Found\n";
            return peak;
        }

        // Get Peak Position
        peak.peakPos = eSpec.GetPositionX()[0];
    } else {
        peak.peakPos = estPeakPos;
    }

    // Fit gaussian around peak
    hE->Fit("gaus", "Q", "", peak.peakPos - fitWidth, peak.peakPos + fitWidth);

    // Check if the fit was successful
    if(hE->GetFunction("gaus") == nullptr) {
        cout << "Failed Fit\n";
        return peak;
    }

    // Get mean and sigma from fit
    peak.peakPos = hE->GetFunction("gaus")->GetParameter(1);
    peak.sigma = hE->GetFunction("gaus")->GetParameter(2);

    // Get minimum and maximum fit
    double fitMin = peak.peakPos - 4.0 * peak.sigma;
    double fitMax = peak.peakPos + 4.0 * peak.sigma;

    // Exponential fit function
    TF1 *fGausExp = new TF1(
        "gausExp",
        "gaus(0) + expo(3)",
        fitMin,
        fitMax
    );

    // Set initial Parameters
    fGausExp->SetParameter(0, hE->GetMaximum());    // Gaus Amplitude
    fGausExp->SetParameter(1, peak.peakPos);        // Gaus Mean
    fGausExp->SetParameter(2, peak.sigma);          // Gaus sigma
    fGausExp->SetParameter(3, 0);                   // Exp Amplitide
    fGausExp->SetParameter(4, -0.01);               // Exp Slope

    // Fit Exponential Gaus
    hE->Fit(fGausExp, "QR");

    // Extract Parameters
    peak.peakPos = fGausExp->GetParameter(1);
    peak.sigma   = fGausExp->GetParameter(2);
    peak.fwhm = 2.355 * peak.sigma;
    peak.er = (peak.fwhm / peak.peakPos) * 100;

    // Set Fit Type and Save fit Parameters
    peak.fitType = "ExpGaus";
    for (int i = 0; i < 5; i++) peak.fitParams.push_back(fGausExp->GetParameter(i));

    // Get fit Quality
    peak.redChi = fGausExp->GetChisquare()/fGausExp->GetNDF();
    peak.pVal = fGausExp->GetProb();

    // Get the number of entries in the histogram
    int binLow  = hE->FindBin(peak.peakPos - 2*peak.sigma);
    int binHigh = hE->FindBin(peak.peakPos + 2*peak.sigma);
    peak.nEntries = 0;
    for(int b = binLow; b <= binHigh; ++b){
        peak.nEntries += hE->GetBinContent(b);
    }

    return peak;
}

vector<EnergyPeak> CharEnergyPeaksExp(vector<TH1F*> EnergySpectra, int numPixels, int fitWidth, int minEntries, float estPeakPos, float minPeakPos) {
    // Initialize All Energy Peaks
    vector<EnergyPeak> EnergyPeaks;
    EnergyPeaks.resize(numPixels);

    // Iterarte over all Pixels
    for (int i = 0; i < numPixels; i++){

        // Characterize Energy Peak
        EnergyPeaks[i] = CharEnergyPeakExp(EnergySpectra[i], fitWidth, minEntries, false, estPeakPos, minPeakPos);
    }

    return EnergyPeaks;
}

// Find and characterize a set number of peaks in spectrum
EnergyPeak CharEnergyPeakMixGaus(TH1F *hE, int fitWidth, int minEntries, bool multiplex){

    // Initialize Peaks
    EnergyPeak peak = {-1,-1, -1, -1, -1, -1, {}, "", -1, -1};

    // Check Entries Size
    if (hE->GetEntries() < minEntries) { 
        cout << "Not Enough entries energy char: " << hE->GetEntries() << "\n";
        return peak; 
    }

    // Create Spectrum
    TSpectrum eSpec(1, 3);

    // Search for peaks
    eSpec.Search(hE, 1.5, " ", 0.08);
    Int_t nPeaks = eSpec.GetNPeaks();

    // No peaks found
    if(nPeaks == 0) {
        cout << "No Peaks Found\n";
        return peak;
    }

    // Get Peak Position
    peak.peakPos = eSpec.GetPositionX()[0];

    // Fit gaussian around peak
    hE->Fit("gaus", "Q", "", peak.peakPos - fitWidth, peak.peakPos + fitWidth);

    // Check if the fit was successful
    if(hE->GetFunction("gaus") == nullptr) {
        cout << "Failed Fit\n";
        return peak;
    }

    // Get mean and sigma from fit
    peak.peakPos = hE->GetFunction("gaus")->GetParameter(1);
    peak.sigma = hE->GetFunction("gaus")->GetParameter(2);

    // Get minimum and maximum fit
    double fitMin = peak.peakPos - 2.0 * peak.sigma;
    double fitMax = peak.peakPos + 2.0 * peak.sigma;

    // Mixed Gaussian fit function
    TF1 *fMixGaus = new TF1(
        "gaus2",
        "gaus(0) + gaus(3)",
        fitMin,
        fitMax
    );

    // Set initial Parameters
    fMixGaus->SetParameter(0, hE->GetMaximum());                    // Gaus 1 Amplitude
    fMixGaus->SetParameter(1, peak.peakPos);                        // Gaus 1 Mean
    fMixGaus->SetParameter(2, peak.sigma * 0.8);                    // Gaus 1 sigma
    fMixGaus->SetParameter(3, hE->GetMaximum() * 0.5);              // Gaus 2 Amplitude
    fMixGaus->SetParameter(4, peak.peakPos - peak.peakPos * 0.15);  // Gaus 2 Mean
    fMixGaus->SetParameter(5, peak.sigma * 0.5);                    // Gaus 2 sigma

    // Fit Mixed Gaus
    hE->Fit(fMixGaus, "QR");

    // Extract Parameters
    peak.peakPos = fMixGaus->GetParameter(1);
    peak.sigma   = fMixGaus->GetParameter(2);
    peak.fwhm = 2.355 * peak.sigma;
    peak.er = (peak.fwhm / peak.peakPos) * 100;

    // Set Fit Type and Save fit Parameters
    peak.fitType = "MixGaus";
    for (int i = 0; i < 6; i++) peak.fitParams.push_back(fMixGaus->GetParameter(i));

    // Get fit Quality
    peak.redChi = fMixGaus->GetChisquare()/fMixGaus->GetNDF();
    peak.pVal = fMixGaus->GetProb();

    // Get the number of entries in the histogram
    int binLow  = hE->FindBin(peak.peakPos - 2*peak.sigma);
    int binHigh = hE->FindBin(peak.peakPos + 2*peak.sigma);
    peak.nEntries = 0;
    for(int b = binLow; b <= binHigh; ++b){
        peak.nEntries += hE->GetBinContent(b);
    }

    return peak;
}

vector<EnergyPeak> CharEnergyPeaksMixGaus(vector<TH1F*> EnergySpectra, int numPixels, int fitWidth, int minEntries) {
    // Initialize All Energy Peaks
    vector<EnergyPeak> EnergyPeaks;
    EnergyPeaks.resize(numPixels);

    // Iterarte over all Pixels
    for (int i = 0; i < numPixels; i++){

        // Characterize Energy Peak
        EnergyPeaks[i] = CharEnergyPeakMixGaus(EnergySpectra[i], fitWidth, minEntries);
    }

    return EnergyPeaks;
}

// Characterize Energy Resolution
pair<float, float> CharEnergyResolution(vector<EnergyPeak> EnergyPeaks, int nBins, int fitWidth, pair<int,int> erLimits){

    // Create Distribution
    TH1F* hERs = new TH1F("hERs", Form("%s; Energy Resolution (%%); Counts", "Energy Resolution Distribution"), nBins, erLimits.first, erLimits.second);
    for (int i = 0; i < EnergyPeaks.size(); i++){
        if (EnergyPeaks[i].peakPos != -1){
            hERs->Fill(EnergyPeaks[i].er);
        }
    }

    // Create Spectrum
    TSpectrum eSpec(1, 3);

    // Search for Peak in Distribu
    eSpec.Search(hERs, 1.5, " ", 0.08);
    Int_t nPeaks = eSpec.GetNPeaks();

    // No peaks found
    if(nPeaks == 0) {
        cout << "No Peaks Found\n";
        return {-1, -1};
    }

    // Get Peak Position
    float peakPos = eSpec.GetPositionX()[0];

    // Fit gaussian around peak
    hERs->Fit("gaus", "Q", "", peakPos - fitWidth, peakPos + fitWidth);

    // Check if the fit was successful
    if(hERs->GetFunction("gaus") == nullptr) {
        cout << "Failed Fit\n";
        return {-1, -1};
    }

    // Get mean and sigma from fit
    peakPos = hERs->GetFunction("gaus")->GetParameter(1);
    float sigma = hERs->GetFunction("gaus")->GetParameter(2);

    return {peakPos, sigma};
}

////// ENERGY SELECTION //////

// Select only the coincidences in the 511keV peakd
void SelectPeakCoinc(vector<Coincidence>* coincs, float peakPos1, float window1, float peakPos2, float window2) {
    coincs->erase(
        remove_if(coincs->begin(), coincs->end(),
            [peakPos1, window1, peakPos2, window2](const Coincidence& coinc) {
                float e1 = coinc.coinc1.front().e;
                float e2 = coinc.coinc2.front().e;
                return abs(e1 - peakPos1) > window1 || abs(e2 - peakPos2) > window2;
            }),
        coincs->end()
    );
}

bool CheckValidCoinc(EnergyPeak peak1, EnergyPeak peak2, float e1, float e2){
    return (abs(e1 - peak1.peakPos) <= 1.5 * peak1.sigma) && (abs(e2 - peak2.peakPos) <= 1.5 * peak2.sigma);
}

bool CheckValidGroup(EnergyPeak peak, float e){
    return (abs(e - peak.peakPos) <= 2 * peak.sigma);
}

////// MULTIPLEXING ENERGY //////

// Calculate the multiplexed energy of a coincidene (This is assuming only 2 hits are saved to group file)
void GetMultiplexedEnergy(const Coincidence &coinc, float &e1, float &e2){
    // Calculate Energy 1
    e1 = 0;
    for (int i = 0; i < coinc.header.n1; i++){
        e1 += coinc.coinc1[i].e;
    }
    if (coinc.header.n1 > 0) e1 /= coinc.header.n1;

    // Calculate Energy 2
    e2 = 0;
    for (int i = 0; i < coinc.header.n2; i++){
        e2 += coinc.coinc2[i].e;
    }
    if (coinc.header.n2 > 0) e2 /= coinc.header.n2;
}

// Calculate the multiplexed energy of a group (This is assuming only 2 hits are saved to group file)
float GetMultiplexedEnergy(const Group &group){

    // Sum All hit energies
    float e = 0;
    for (int i = 0; i < group.n; i++){
        e += group.singles[i].e;
    }

    // Divide by number of hits
    if (group.n > 0) e /= group.n;

    return e;
}


////// ENERGY CALIBRATION //////

// Get the Calibration Points from a single Energy Spectrum
vector<EnergyPeak> GetCalPoints(TH1F* EnergySpectrum, vector<pair<EnergyPeak, int>>& calPoints, string Source, int minEnergyEntries, int fitWidth, float resolution, float sigma, float minheight, string type) {

    // Set Appropriate Known Energy Peaks
    vector<int> knownPeaks;
    if (Source == "Ba"){
        knownPeaks = vector<int>(begin(Ba_Peaks), end(Ba_Peaks));
    } else if (Source == "Cs"){
        knownPeaks = vector<int>(begin(Cs_Peaks), end(Cs_Peaks));
    } else if (Source == "Na"){
        knownPeaks = vector<int>(begin(Na_Peaks), end(Na_Peaks));
    } else if (Source == "L"){
        knownPeaks = vector<int>(begin(L_Peaks), end(L_Peaks));
    }

    // Characterize Energy Spectra
    vector<EnergyPeak> Peaks = CharEnergyPeaks(EnergySpectrum, knownPeaks.size(), fitWidth, minEnergyEntries, resolution, sigma, minheight, type);

    // Add Peaks to Calibration Points
    for (int i = 0; i < Peaks.size(); i++){
        calPoints.push_back({Peaks[i], knownPeaks[i]});
    }

    // Return Peaks
    return Peaks;
}

// Get Calibration Points from a set of Energy Spectra
vector<vector<EnergyPeak>> GetCalPoints(vector<TH1F*> EnergySpectra, vector<vector<pair<EnergyPeak, int>>>& calPoints, string Source, int minEnergyEntries, int fitWidth, float resolution, float sigma, float minheight, string type) {

    // Initialize Energy Peaks
    vector<vector<EnergyPeak>> EnergyPeaks(EnergySpectra.size());

    // Iterate Over Energy Spectra
    for (int i = 0; i < EnergySpectra.size(); i++) {
        
        // Get Calibration Points
        EnergyPeaks[i] = GetCalPoints(EnergySpectra[i], calPoints[i], Source, minEnergyEntries, fitWidth, resolution, sigma, minheight, type);;
    }

    return EnergyPeaks;
}

// Fit the energy calibration func to calibration points
vector<double> FitEnergyCalFunction(vector<pair<EnergyPeak,int>> const calPoints, string gTitle, int chi2Thresh){

    // Set Title
    if (gTitle == "") {gTitle = "Energy Calibration Function";}

    // Extract Cal Point Values
    vector<double> qdcUnits;
    vector<double> Energy;
    vector<double> qdcErr;
    vector<double> eErr;
    for (int i = 0; i < calPoints.size(); i++){
        qdcUnits.push_back(calPoints[i].first.peakPos);
        Energy.push_back(calPoints[i].second);
        qdcErr.push_back(calPoints[i].first.sigma);
        eErr.push_back(0);
    }

    // Initialize XY Plane
    TGraphErrors *gCalFunc = new TGraphErrors(qdcUnits.size(), Energy.data(), qdcUnits.data(), eErr.data(), qdcErr.data());
    // TGraph *gCalFunc = new TGraphErrors(qdcUnits.size(), Energy.data(), qdcUnits.data());
    gCalFunc->SetTitle(gTitle.c_str());
    gCalFunc->GetYaxis()->SetTitle("Energy (QDC Units)");
    gCalFunc->GetXaxis()->SetTitle("Energy (keV)");
    gCalFunc->SetMarkerStyle(21);
    gCalFunc->SetMarkerColor(kBlue);
    gCalFunc->GetXaxis()->SetLimits(0, 800);

    // Create the Fit Function
    TF1 *func = new TF1("func", QExpr, 0, 800);

    // Estimated starting point
    func->SetParameter(0, CalEst[0]);
    func->SetParameter(1, CalEst[1]);
    func->SetParameter(2, CalEst[2]);

    // Fit
    int fitStatus = gCalFunc->Fit(func, "");

    // Get Parameters
    double p0 = func->GetParameter(0);
    double p1 = func->GetParameter(1);
    double p2 = func->GetParameter(2);

    // Check fit status
    double chi2 = func->GetChisquare();
    int ndf = func->GetNDF();
    double pVal = TMath::Prob(chi2, ndf);

    // Dont return params if failed
    // if (chi2 > chi2Thresh) {
    //     return {};
    // }

    if (fitStatus != 0){
        cout << "Fit failed with status: " << fitStatus << endl;
    }

    return {p0, p1, p2};
}

// Find Energy Calibartion Functions for All Channels
vector<vector<double>> FitEnergyCalFunctions(vector<vector<pair<EnergyPeak,int>>> const calPoints, string gTitle, int chi2Thresh){
    
    // Initiaialize Parameters
    vector<vector<double>> funcParams;

    // Loop Over All Channels
    for (int i = 0; i < calPoints.size(); i++) {
        funcParams.push_back(FitEnergyCalFunction(calPoints[i], gTitle, chi2Thresh));
    }

    return funcParams;
}

/**
 * @brief Get the Minimum Energy Time Difference vs the Minimum Energy and fitted lines to the spectra.
 * 
 * @param filePath Absoulte Path to Coincindece File
 * @param numPixels Total number of scintillator pixels across detector modules
 */
pair<vector<TH2F*>,vector<TF1*>> GetTDvsEnergy(char filePath[1024], int numPixels) {

    // Create CoincidenceIterator and Coincidence
    CoincidenceIterator c_iter(filePath);
    Coincidence coinc;

    // Create Energy vs Time Difference Histograms
    vector<TH2F*> EnergyTD;
    EnergyTD.reserve(numPixels);
    for (int i = 0; i < numPixels; i++) {
        EnergyTD.push_back(new TH2F(Form("hETD_%d", i), Form("Minimum Group Energy VS Time Difference: ID %d; Minimum Energy (QDC Units); Time Difference (t_{maxE} - t_{minE})", i), 25, 0, 25, 100, -3000, 3000));
    }

    // Loop Over All Coincidneces
    while (c_iter.next(coinc)) {
        if (coinc.coinc1.size() > 0 && coinc.coinc2.size() > 0) {

            // Get Pixel IDs
            int pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
            int pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);

            // Compute Time Differenve
            if (coinc.coinc1.front().e < coinc.coinc2.front().e) {
                float TD = coinc.coinc2.front().time - coinc.coinc1.front().time;
                EnergyTD[pixID1]->Fill(coinc.coinc1.front().e, TD);
            } else {
                float TD = coinc.coinc1.front().time - coinc.coinc2.front().time;
                EnergyTD[pixID2]->Fill(coinc.coinc2.front().e, TD);
            }
        }
    }


    // Lines to be Fit to ETD Histograms
    vector<TF1*> etdLines;

    // Loop over all ETD Histograms
    int i = 0;
    for (TH2F* hETD : EnergyTD) {

        // Create Profile
        TProfile* profile = hETD->ProfileX(
            Form("profile_%d", i)
        );

        // Define Line
        TF1* line = new TF1(
            Form("line_%d", i),
            "[0]*x + [1]",
            0, 25
        );
        line->SetParameters(1.0, 0.0);

        // Fit Line
        profile->Fit(line, "R");

        // Save Line
        etdLines.push_back(line);

        i++;
    }


    return {EnergyTD,etdLines};
}


float RealEnergy(float auEnergy, vector<double> params){
    return params[0] + (params[1] / params[2]) * (1 - exp(-params[2] * auEnergy));
}