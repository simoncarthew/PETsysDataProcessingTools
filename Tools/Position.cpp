#include "Position.h"

// Load Pixel Mapping
vector<pair<int,int>> LoadPixelMapping(string filePath){
    // Open the mapping table
    ifstream file(filePath);
    if (!file.is_open()){
        cerr << "Could not open pixel mapping file.";
        exit(1);
    }

    // Create line, result and skip header
    string line;
    getline(file, line);
    vector<pair<int, int>> table;

    // Read Rows
    while(getline(file, line)) {
        // Create stringstream, row and cell
        stringstream ss(line);
        string cell;
        vector<string> row;

        // Read cells
        while(getline(ss, cell, ',')){
            row.push_back(cell);
        }

        // Save row and column indices
        int x = stoi(row[6]);
        int y = stoi(row[7]);
        table.push_back({x, y});
    }

    return table;
}

// Get all flood maps
vector<vector<vector<int>>> GetPixelCountsCoinc2D(char filePath[1024], vector<pair<int,int>> pixelMap1, vector<pair<int,int>> pixelMap2, vector<EnergyPeak> EnergyPeaks, vector<vector<double>> calFuncParams){

    // Initialize Flood Maps
    int array_size = static_cast<int>(sqrt(PixPerModule));
    vector<vector<vector<int>>> channelCounts(2, vector<vector<int>>(array_size, vector<int>(array_size)));

    // Create coincidence iterator
    CoincidenceIterator c_iter(filePath);
    Coincidence coinc;

    // Fill Histograms
    while (c_iter.next(coinc)) {
        if (!coinc.coinc1.empty() && !coinc.coinc2.empty()) {
            
            // Get Pixel IDs
            int pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
            int pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);

            // Get Energy
            float e1;
            float e2; 
            if (calFuncParams.empty()) {
                e1 = coinc.coinc1.front().e;
                e2 = coinc.coinc2.front().e;
            } else {
                e1 = RealEnergy(coinc.coinc1.front().e, calFuncParams[pixID1]);
                e2 = RealEnergy(coinc.coinc2.front().e, calFuncParams[pixID2]);
            }
            
            // Energy Windowing
            bool Valid = true;
            if (!EnergyPeaks.empty()) {
                if (EnergyPeaks[pixID1].er != -1 && EnergyPeaks[pixID2].er != -1 && EnergyPeaks[pixID1].er < 30 && EnergyPeaks[pixID2].er < 30) {
                    Valid = CheckValidCoinc(EnergyPeaks[pixID1], EnergyPeaks[pixID2],e1,e2);
                } else {
                    Valid = false;
                }
            }

            // Check that Coincidence is Valid
            if (Valid) {

                // Fill Module 1
                int x = pixelMap1[coinc.coinc1.front().id % PixPerModule].first;
                int y = pixelMap1[coinc.coinc1.front().id % PixPerModule].second;
                channelCounts[0][x][y] += 1;

                // Fill Module 2
                x = pixelMap2[coinc.coinc2.front().id % PixPerModule].first;
                y = pixelMap2[coinc.coinc2.front().id % PixPerModule].second;
                channelCounts[1][x][y] += 1;
            }
        }
    }

    return channelCounts;
}

/**
 * @brief Get Flood Maps for two apposing detector modules from a coincidnece File
 * 
 * @param OriginalCounts Vector where the counts will be added to
 * @param NewCounts Vector that contains the new counts to be added 
 */
vector<vector<vector<int>>> CombinePixelCounts(vector<vector<vector<int>>> OriginalCounts, vector<vector<vector<int>>> NewCounts) {

    for (int array = 0; array < OriginalCounts.size(); array++) {
        for (int x = 0; x < OriginalCounts[array].size(); x++) {
            for (int y = 0; y < OriginalCounts[array][x].size(); y++) {
                OriginalCounts[array][x][y] += NewCounts[array][x][y];
            }
        }
    }

    return OriginalCounts;
}

// Rotating SiPM Table
vector<pair<int,int>> RotateTable(vector<pair<int,int>> old_table, int direction, int degrees, int array_size){

    // Initialize new table
    vector<pair<int,int>> new_table;

    // Loop through all entries
    for (pair<int, int> old_co_ords : old_table){
        if (direction == -1 && degrees == 90){
            int new_x = old_co_ords.second;
            int new_y = -old_co_ords.first + array_size - 1;
            new_table.push_back({new_x, new_y});
        } else if (direction == 1 && degrees == 90)
        {
            int new_x = -old_co_ords.second + array_size - 1;
            int new_y = old_co_ords.first;
            new_table.push_back({new_x, new_y});
        } else if (direction == 0 && degrees == 180)
        {
            int new_x = -old_co_ords.first + array_size - 1;
            int new_y = -old_co_ords.second + array_size - 1;
            new_table.push_back({new_x, new_y});
        } else {
            new_table.push_back({old_co_ords.first, old_co_ords.second});
            cout << "Invalid rotation options.\n";
        }
    }

    return new_table;
}

// Flipping SiPM Table
vector<pair<int,int>> FlipTable(vector<pair<int,int>> old_table, int axis, int array_size){

    // Initialize new table
    vector<pair<int,int>> new_table;

    // Loop through all entries
    for (pair<int, int> old_co_ords : old_table){
        if (axis == 0){
            int new_x = -old_co_ords.first + array_size - 1;
            int new_y = old_co_ords.second;
            new_table.push_back({new_x, new_y});
        } else if (axis == 1)
        {
            int new_x = old_co_ords.first;
            int new_y = -old_co_ords.second + array_size - 1;
            new_table.push_back({new_x, new_y});
        } else {
            new_table.push_back({old_co_ords.first, old_co_ords.second});
            cout << "Invalid flipping options.\n";
        }
    }

    return new_table;
}

vector<vector<int>> FlipFloodMap(vector<vector<int>> old_flood_map, int axis){

    // Initialize new table
    int array_size = static_cast<int>(sqrt(PixPerModule));
    vector<vector<int>> new_flood_map(array_size, vector<int>(array_size));

    // Loop through all entries
    for (int x = 0; x < array_size; x++) {
        for (int y = 0; y < array_size; y++){
            if (axis == 0){
                int new_x = -x + array_size - 1;
                new_flood_map[x][y] = old_flood_map[new_x][y];
            } else if (axis == 1){
                int new_y = -y + array_size - 1;
                new_flood_map[x][y] = old_flood_map[x][new_y];
            } else {
                new_flood_map[x][y] = old_flood_map[x][y];
            }
        }
    }

    return new_flood_map;
}

void SaveSipmMap(vector<pair<int,int>> SipmMap, string filePath) {

    // Open File
    ofstream mapFile(filePath);

    // Write Header
    mapFile << "ChannelID,X,Y\n";

    // Loop Over all SiPMs
    for (int i = 0; i < SipmMap.size(); i++) {
        mapFile << to_string(i) << "," << SipmMap[i].first << "," << SipmMap[i].second << "\n";
    }

}

vector<TH1F*> GetChannelCountsCoinc(char filePath[1024], int numModules, int numChannels, string Title) {

    // Set Title
    if (Title == "") {
        Title = "Distribution of Counts Across Channels";
    }
    
    // Create coincidence iterator
    CoincidenceIterator c_iter(filePath);
    Coincidence coinc;

    // Channel Count Histogram
    vector<TH1F*> hCounts(2);
    for (int i = 0; i < 2; i++) {
        hCounts[i] = new TH1F("hCounts", Form("%s; Absolute ChannelID; Counts", Title.c_str()), numChannels, 0, numChannels);
    }

    // Fill Histograms
    while (c_iter.next(coinc)) {
        hCounts[0]->Fill(coinc.coinc1.front().id);
        hCounts[1]->Fill(coinc.coinc2.front().id);
    }

    return hCounts;
}

vector<Position> CreatePositionMap(vector<pair<int,int>> mapTable, Position Center, int arraySize, float pixelLength, float sipmPitch){

    // Z Starting Position
    float z_start = Center.z - sipmPitch * (arraySize / 2) + sipmPitch / 2;

    // Y Starting Position
    float y_start = Center.y - sipmPitch * (arraySize / 2) + sipmPitch / 2;

    // X Starting Position
    float x_start;
    if (Center.x < 0) {
        x_start = Center.x - pixelLength / 2;
    } else {
        x_start = Center.x + pixelLength / 2;
    }

    // Initialize Positions
    vector<Position> positionTable(mapTable.size(), {x_start, y_start, z_start});

    // Shift Channels Accordingly
    for (int i = 0; i < mapTable.size(); i++){
        positionTable[i].z += sipmPitch * mapTable[i].first;
        positionTable[i].y += sipmPitch * mapTable[i].second;
    }

    return positionTable;
}

vector<Position> CreateSipmPositionMap(vector<pair<int,int>> mapTable, Position Center, int arraySize, float sipmPitch){

    // X Starting Position
    float x_start = Center.x - sipmPitch * (arraySize / 2) + sipmPitch / 2;

    // Y Starting Position
    float y_start = Center.y - sipmPitch * (arraySize / 2) + sipmPitch / 2;

    // Z Starting Position
    float z_start = 0;

    // Initialize Positions
    vector<Position> positionTable(mapTable.size(), {x_start, y_start, z_start});

    // Shift Channels Accordingly
    for (int i = 0; i < mapTable.size(); i++){
        positionTable[i].x += sipmPitch * mapTable[i].first;
        positionTable[i].y += sipmPitch * mapTable[i].second;
    }

    return positionTable;
}

// Get Hits Distribution From 
vector<vector<vector<pair<int,int>>>> GetHitDistances(char filePath[1024], vector<EnergyPeak> EnergyPeaks, int numPixels, vector<pair<int,int>> Mod1Table, vector<pair<int,int>> Mod2Table){

    // Create coincidence iterator
    CoincidenceIterator c_iter(filePath);
    Coincidence coinc;

    // Vector of Hit Distances
    vector<vector<vector<pair<int,int>>>> hitDistances(numPixels);

    // Loop over all coincidences
    while (c_iter.next(coinc)) {
        if (coinc.coinc1.size() > 0 && coinc.coinc2.size() > 0) {

            // Get Pixel IDs
            int maxID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
            int maxID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);

            // Check if Its a Valid Coincidence
            bool Valid = CheckValidCoinc(EnergyPeaks[maxID1], EnergyPeaks[maxID2], coinc.coinc1.front().e, coinc.coinc2.front().e);
            
            if (Valid) {
                // Add Hits Distances from First Group in Coincidence
                pair<int,int> maxHitPos = Mod1Table[maxID1];
                vector<pair<int,int>> group1Distances;
                for (Single s : coinc.coinc1) {
                    int singleID = ChannelToPixel2Mod(s.id);
                    pair<int,int> singlePos = Mod1Table[singleID];
                    group1Distances.push_back({maxHitPos.first - singlePos.first, maxHitPos.second - singlePos.second});
                }
                hitDistances[maxID1].push_back(group1Distances);

                // Add Hits Distances from First Group in Coincidence
                maxHitPos = Mod2Table[maxID2 % PixPerModule];
                vector<pair<int,int>> group2Distances;
                for (Single s : coinc.coinc2) {
                    int singleID = ChannelToPixel2Mod(s.id);
                    pair<int,int> singlePos = Mod2Table[singleID % PixPerModule];
                    group2Distances.push_back({maxHitPos.first - singlePos.first, maxHitPos.second - singlePos.second});
                }
                hitDistances[maxID2].push_back(group2Distances);
            }
        }
    }

    return hitDistances;
}

// Get The global Hit Distances
vector<vector<pair<int,int>>> GetGlobHitDistances(vector<vector<vector<pair<int,int>>>> hitDistances) {
    vector<vector<pair<int,int>>> globHitDistances;
    for (vector<vector<pair<int,int>>> Pixel : hitDistances) {
        for (vector<pair<int,int>> groupDistances : Pixel) {
            globHitDistances.push_back(groupDistances);
        }
    }
    return globHitDistances;
}

/**
 * @brief Get Flood Maps for two apposing detector modules from a coincidnece File
 * 
 * @param filePath Absolute file path to the coincidence file
 * @param PixelPositions Scintillator Pixel positions
 * @param moduleWidth Total Width of both detector modules in mm
 * @param binWidth Requested bin width for the flood maps in mm
 * @param EnergyPeaks Energy Peaks of all scintillator pixels across detector modules
 * @param eCalParams Energy Calibration function parameters per pixel
 * @param Title Title of the plotted flood maps
 * @param maxDIstance Maximum distance from the maximum energy hit that will be summed into weighted average position
 */
vector<TH2F*> GetFloodMap(char filePath[1024], vector<vector<Position>> PixelPositions, float moduleWidth, float binWidth, vector<EnergyPeak> EnergyPeaks, vector<vector<double>> eCalParams, string Title, float maxDistance, float minEnergy) {

    // Set Title
    if (Title == "") {
        Title = "Flood Map";
    }

    //  Get Number of Bins and Detector Modules
    int numModules = 2;
    int numBins = static_cast<int>(moduleWidth / binWidth);

    // Initialize Flood Maps
    vector<TH2F*> floodMaps;
    floodMaps.reserve(numModules);
    for (int i = 0; i < numModules; i++) {
        floodMaps.push_back(new TH2F(Form("hFM_%d",i), (Title + " : Module " + to_string(i + 1) + ";U (mm); V (mm); Counts").c_str(), numBins, -moduleWidth/2, moduleWidth/2, numBins, -moduleWidth/2, moduleWidth/2));
    }

    // Create CoincidenceIterator and Coincidence
    CoincidenceIterator c_iter(filePath);
    Coincidence coinc;

    // Loop Over All Coincidences
    while (c_iter.next(coinc)) {

        // Get Pixel IDs
        int pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
        int pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);
        
        // Energy Window
        bool ValidE;
        if (!EnergyPeaks.empty()) {
            if (EnergyPeaks[pixID1].er != -1 && EnergyPeaks[pixID2].er != -1 && EnergyPeaks[pixID1].er < 30 && EnergyPeaks[pixID2].er < 30) {
                ValidE = CheckValidCoinc(EnergyPeaks[pixID1], EnergyPeaks[pixID2], RealEnergy(coinc.coinc1.front().e, eCalParams[pixID1]),  RealEnergy(coinc.coinc2.front().e, eCalParams[pixID2]));
            } else {
                ValidE = false;
            }
        } else if (RealEnergy(coinc.coinc1.front().e, eCalParams[pixID1]) < minEnergy || RealEnergy(coinc.coinc2.front().e, eCalParams[pixID2])  < minEnergy) {
            ValidE = false;
        } else {
            ValidE = true;
        }

        // Continue if Valid Energy
        if (ValidE) {

            // // Process Coincidence 1
            // float weightedX1 = 0;
            // float weightedY1 = 0;
            // float sumEnergy1 = 0;
            // float maxEPosX1 = PixelPositions[0][pixID1 % 64].x;
            // float maxEPosY1 = PixelPositions[0][pixID1 % 64].y;
            // for (Single single : coinc.coinc1) {

            //     //  Get Single Information
            // float weightedX1 = 0;
            // float weightedY1 = 0;
            // float sumEnergy1 = 0;
            // float maxEPosX1 = PixelPositions[0][pixID1 % 64].x;
            // float maxEPosY1 = PixelPositions[0][pixID1 % 64].y;
            //     int singleID = ChannelToPixel2Mod(single.id);
            //     float singleE = RealEnergy(single.e, eCalParams[singleID]);
            //     float singlePosX = PixelPositions[0][singleID % 64].x;
            //     float singlePosY = PixelPositions[0][singleID % 64].y;

            //     // Add to Weighted Average if its close enough to the Max
            //     if (abs(maxEPosX1 - singlePosX) < maxDistance && abs(maxEPosY1 - singlePosY) < maxDistance) {
            //         weightedX1 = weightedX1 + singleE * singlePosX;
            //         weightedY1 = weightedY1 + singleE * singlePosY;
            //         sumEnergy1 += singleE;
            //     }
            // }
            // weightedX1 = weightedX1 / sumEnergy1;
            // weightedY1 = weightedY1 / sumEnergy1;
            pair<float, float> UV1 = ComputeUV(coinc.coinc1, PixelPositions[0], eCalParams, pixID1, maxDistance);
            floodMaps[0]->Fill(UV1.first, UV1.second);

            // // Process Coincidence 2
            // float weightedX2 = 0;
            // float weightedY2 = 0;
            // float maxEPosX2 = PixelPositions[1][pixID2 % 64].x;
            // float maxEPosY2 = PixelPositions[1][pixID2 % 64].y;
            // float sumEnergy2 = 0;
            // for (Single single : coinc.coinc2) {

            //     // Get Single Information
            //     int singleID = ChannelToPixel2Mod(single.id);
            //     float singleE = RealEnergy(single.e, eCalParams[singleID]);
            //     float singlePosX = PixelPositions[1][singleID % 64].x;
            //     float singlePosY = PixelPositions[1][singleID % 64].y;

            //     // Add to Weighted Average if its close enough to the Max
            //     if (abs(maxEPosX2 - singlePosX) < maxDistance && abs(maxEPosY2 - singlePosY) < maxDistance) {
            //         weightedX2 = weightedX2 + singleE * singlePosX;
            //         weightedY2 = weightedY2 + singleE * singlePosY;
            //         sumEnergy2 += singleE;
            //     }
            // }
            // weightedX2 = weightedX2 / sumEnergy2;
            // weightedY2 = weightedY2 / sumEnergy2;
            // floodMaps[1]->Fill(weightedX2, weightedY2);
            pair<float, float> UV2 = ComputeUV(coinc.coinc2, PixelPositions[0], eCalParams, pixID2, maxDistance);
            floodMaps[1]->Fill(UV2.first, UV2.second);

        }
    }

    return floodMaps;
}

/**
 * @brief Get the 3D Flood Map Points for two apposing detector modules
 * 
 * @param filePath Absolute file path to the coincidence file
 * @param PixelPositions Scintillator Pixel positions
 * @param EnergyPeaks Energy Peaks of all scintillator pixels across detector modules
 * @param eCalParams Energy Calibration function parameters per pixel
 * @param Title Title of the plotted flood maps
 * @param maxDIstance Maximum distance from the maximum energy hit that will be summed into weighted average position
 */
vector<vector<FloodMapPoint3D>> Get3DFloodMapData(char filePath[1024], vector<vector<Position>> PixelPositions, vector<EnergyPeak> EnergyPeaks, vector<vector<double>> eCalParams, float maxDistance, float minEnergy){

    // Create Results Vector
    vector<vector<FloodMapPoint3D>> FloodMaps(2);

    // Create CoincidenceIterator and Coincidence
    CoincidenceIterator c_iter(filePath);
    Coincidence coinc;

    // Loop Over All Coincidences
    while (c_iter.next(coinc)) {

        // Get Pixel IDs
        int pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
        int pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);
        
        // Energy Window
        bool ValidE;
        if (!EnergyPeaks.empty()) {
            if (EnergyPeaks[pixID1].er != -1 && EnergyPeaks[pixID2].er != -1 && EnergyPeaks[pixID1].er < 30 && EnergyPeaks[pixID2].er < 30) {
                ValidE = CheckValidCoinc(EnergyPeaks[pixID1], EnergyPeaks[pixID2], RealEnergy(coinc.coinc1.front().e, eCalParams[pixID1]),  RealEnergy(coinc.coinc2.front().e, eCalParams[pixID2]));
            } else {
                ValidE = false;
            }
        } else if (RealEnergy(coinc.coinc1.front().e, eCalParams[pixID1]) < minEnergy || RealEnergy(coinc.coinc2.front().e, eCalParams[pixID2]) < minEnergy) {
            ValidE = false;
        } else {
            ValidE = true;
        }

        // Continue if Valid Energy
        if (ValidE) {

            // // Process Coincidence 1
            vector<float> UVW1 = ComputeUVW(coinc.coinc1, PixelPositions[0], eCalParams, pixID1, maxDistance);
            FloodMaps[0].push_back({UVW1[0], UVW1[1], UVW1[2]});

            // // Process Coincidence 2
            vector<float> UVW2 = ComputeUVW(coinc.coinc2, PixelPositions[1], eCalParams, pixID2, maxDistance);
            FloodMaps[1].push_back({UVW2[0], UVW2[1], UVW2[2]});

        }
    }

    return FloodMaps;

}

vector<float> ComputeUVW(const std::vector<Single>& Coinc, const vector<Position>& PixelPositions, const vector<vector<double>>& eCalParams, int maxHitPixID, float maxDistance){
    
    float U = 0;
    float V = 0;
    float sumEnergy = 0;
    float maxEPosX = PixelPositions[maxHitPixID % 64].x;
    float maxEPosY = PixelPositions[maxHitPixID % 64].y;
    float maxE = RealEnergy(Coinc.front().e, eCalParams[maxHitPixID]);
    for (Single single : Coinc) {

        //  Get Single Information
        int singleID = ChannelToPixel2Mod(single.id);
        float singleE = RealEnergy(single.e, eCalParams[singleID]);
        float singlePosX = PixelPositions[singleID % 64].x;
        float singlePosY = PixelPositions[singleID % 64].y;

        // Add to Weighted Average if within maxDistance
        if (abs(maxEPosX - singlePosX) < maxDistance && abs(maxEPosY - singlePosY) < maxDistance) {
            U = U + singleE * singlePosX;
            V = V + singleE * singlePosY;
            sumEnergy += singleE;
        }
    }

    U = U / sumEnergy;
    V = V / sumEnergy;
    float W = maxE / sumEnergy;
    
    return {U, V, W};
}

pair<float,float> ComputeUV(const std::vector<Single>& Coinc, const vector<Position>& PixelPositions, const vector<vector<double>>& eCalParams, int maxHitPixID, float maxDistance){

    float U = 0;
    float V = 0;
    float sumEnergy = 0;
    float maxEPosX = PixelPositions[maxHitPixID % 64].x;
    float maxEPosY = PixelPositions[maxHitPixID % 64].y;
    for (Single single : Coinc) {

        //  Get Single Information
        int singleID = ChannelToPixel2Mod(single.id);
        float singleE = RealEnergy(single.e, eCalParams[singleID]);
        float singlePosX = PixelPositions[singleID % 64].x;
        float singlePosY = PixelPositions[singleID % 64].y;

        // Add to Weighted Average if its close enough to the Max
        if (abs(maxEPosX - singlePosX) < maxDistance && abs(maxEPosY - singlePosY) < maxDistance) {
            U = U + singleE * singlePosX;
            V = V + singleE * singlePosY;
            sumEnergy += singleE;
        }
    }

    U = U / sumEnergy;
    V = V / sumEnergy;

    return {U,V};
}

/**
 * @brief Get the Flood Map Clusters using DBSCAN
 * 
 * @param FloodMap3DPoints All 3D flood map points.
 * @param Epsilon Minimum euclidian distance between core point and surrounding points.
 * @param minSamples Minimum number of neighbouring points surrounding a core point.
 */
FloodMapClusters GetFloodMapClusters(const vector<FloodMapPoint3D>& FloodMap3DPoints, double Epsilon, int minNeighbours) {

    // Find Minimum and Maximum U and V variables
    float minU = FloodMap3DPoints[0].u, maxU = FloodMap3DPoints[0].u, minV = FloodMap3DPoints[0].v, maxV = FloodMap3DPoints[0].v;
    for (int i = 0; i < FloodMap3DPoints.size(); i++){
        if (FloodMap3DPoints[i].u < minU) minU = FloodMap3DPoints[i].u;
        if (FloodMap3DPoints[i].u > maxU) maxU = FloodMap3DPoints[i].u;
        if (FloodMap3DPoints[i].v < minV) minV = FloodMap3DPoints[i].v;
        if (FloodMap3DPoints[i].v > maxV) maxV = FloodMap3DPoints[i].v;
    }

    // Create Scaled Flood Map
    vector<FloodMapPoint3D> ScaledFloodMap3DPoints;
    ScaledFloodMap3DPoints.reserve(FloodMap3DPoints.size());
    for (int i = 0; i < FloodMap3DPoints.size(); i++){
        float newU = (FloodMap3DPoints[i].u - minU) / (maxU - minU); 
        float newV = (FloodMap3DPoints[i].v - minV) / (maxV - minV);
        ScaledFloodMap3DPoints.push_back({newU, newV, FloodMap3DPoints[i].w});
    }

    // Initialize Point Adapter and KD Tree
    FloodMapPoint3DAdapter Adaptor(ScaledFloodMap3DPoints);
    KDTree FullTree(3,                                  // Dimensions
        Adaptor,                                        // Point Adaptor
        nanoflann::KDTreeSingleIndexAdaptorParams(10)   // Set Max Leaf Size
    );
    FullTree.buildIndex();

    // Perform Radius Search on All Points
    vector<int> pointLabels(ScaledFloodMap3DPoints.size(), -1);
    pointLabels.reserve(ScaledFloodMap3DPoints.size());
    nanoflann::SearchParameters searchParams;
    float searchRadius = Epsilon * Epsilon;
    for (int i = 0; i < ScaledFloodMap3DPoints.size(); i++){

        // Initialize Search
        float queryPoint[3] = {ScaledFloodMap3DPoints[i].u, ScaledFloodMap3DPoints[i].v, ScaledFloodMap3DPoints[i].w};
        vector<nanoflann::ResultItem<uint32_t, float>> localNeighbours;

        // Search For Neighbours
        const size_t numNeighbours = FullTree.radiusSearch(
            queryPoint,
            searchRadius,
            localNeighbours,
            searchParams
        );

        // Classify Point
        if (numNeighbours >= minNeighbours){

            // Set to COre Point
            pointLabels[i] = 1;

            // Promote Connected Noise Points to Border
            for (int k = 0; k < numNeighbours; k++){
                if (pointLabels[localNeighbours[k].first] == -1){
                    pointLabels[localNeighbours[k].first] = 0;
                }
            }

        } else if (pointLabels[i] == -1) {

            // Check if it borders a Core Point
            for (int k = 0; k < numNeighbours; k++){
                if (pointLabels[localNeighbours[k].first] == 1){
                    pointLabels[i] = 0;
                    break;
                }
            }

        }

    }

    // Create Cluster Points Vector
    vector<FloodMapPoint3D> Clustered3DPoints;
    Clustered3DPoints.reserve(ScaledFloodMap3DPoints.size());
    for (size_t i = 0; i < ScaledFloodMap3DPoints.size(); i++){
        if (pointLabels[i] > -1) {
            Clustered3DPoints.push_back(ScaledFloodMap3DPoints[i]);
        }
    }

    FloodMapClusters result;
    result.ClusteredPoints = std::move(Clustered3DPoints);
    result.minU = minU;
    result.maxU = maxU;
    result.minV = minV;
    result.maxV = maxV;

    if (!result.ClusteredPoints.empty()) {
        result.Adaptor = std::make_shared<FloodMapPoint3DAdapter>(result.ClusteredPoints);
        
        result.Tree = std::make_shared<KDTree>(
            3, 
            *result.Adaptor, 
            nanoflann::KDTreeSingleIndexAdaptorParams(10)
        );
        result.Tree->buildIndex();
    }

    return result;
}

bool inCluster(const FloodMapClusters&  Clusters, FloodMapPoint3D Point, float Epsilon) {

    // Scale U and V
    float scaledU = (Point.u - Clusters.minU) / (Clusters.maxU - Clusters.minU); 
    float scaledV = (Point.v - Clusters.minV) / (Clusters.maxV - Clusters.minV);

    // Initialize Varibales
    float queryPoint[3] = {scaledU, scaledV, Point.w};
    float searchRadius = Epsilon * Epsilon;
    vector<nanoflann::ResultItem<uint32_t, float>> localNeighbours;
    nanoflann::SearchParameters searchParams;
    
    // Search Tree
    const size_t numNeighbours = Clusters.Tree->radiusSearch(
            queryPoint,
            searchRadius,
            localNeighbours,
            searchParams
        );
    
    // In Cluster?
    bool inCluster = false;
    if (numNeighbours > 1) {
        inCluster = true;
    }

    return inCluster;
}

vector<FloodMapPoint3D> GetDescaledFloodMapPoints(const FloodMapClusters&  Clusters) {

    vector<FloodMapPoint3D> DescaledFloodMapPoints(Clusters.ClusteredPoints.size());
    for (int i = 0; i < Clusters.ClusteredPoints.size(); i ++){
        float descaledU = (Clusters.ClusteredPoints[i].u * (Clusters.maxU - Clusters.minU)) + Clusters.minU;
        float descaledV = (Clusters.ClusteredPoints[i].v * (Clusters.maxV - Clusters.minV)) + Clusters.minV;
        DescaledFloodMapPoints[i] = {descaledU, descaledV, Clusters.ClusteredPoints[i].w};
    }

    return DescaledFloodMapPoints;

}

vector<vector<float>> LoadDOIPixelPairIndexMap(string csvDOIPixelPairIndexFile) {

    // Load CSV as vector of strings
    vector<vector<string>> csvStringData = ReadCSV(csvDOIPixelPairIndexFile);

    // Initalize Output
    vector<vector<float>> DOIPixelPairIndexMap(8, vector<float>(8));

    // Loop Over All CSV Rows and Extract Data
    for (int i = 1; i < csvStringData.size(); i++) {
        int NonDOIindex = stoi(csvStringData[i][0]);
        int DOIindex = stoi(csvStringData[i][3]);
        float doi = stof(csvStringData[i][6]);
        DOIPixelPairIndexMap[NonDOIindex][DOIindex] = doi;
    }

    return DOIPixelPairIndexMap;
}


vector<vector<float>> GetDOIPixelPairChannelMap(vector<pair<int,int>> NonDOISipmMap, vector<pair<int,int>> DOISipmMap, vector<vector<float>> PixelPairIndexMap) {

    // Initalize Output
    vector<vector<float>> DOIPixelPairChannelMap(64, vector<float>(64));

    // Loop Over All Combinations of SiPMs
    for(int non_doi_channel = 0; non_doi_channel < NonDOISipmMap.size(); non_doi_channel++) {
        for(int doi_channel = 0; doi_channel < NonDOISipmMap.size(); doi_channel++) {

            int non_doi_map_index = NonDOISipmMap[non_doi_channel].second;
            int doi_map_index = DOISipmMap[doi_channel].second;
            DOIPixelPairChannelMap[non_doi_channel][doi_channel] = PixelPairIndexMap[non_doi_map_index][doi_map_index];

        }
    }

    return DOIPixelPairChannelMap;

}

vector<vector<vector<float>>> GetDOIData(char filePath[1024], vector<vector<float>> DOIPixelPairChannelMap, vector<EnergyPeak> EnergyPeaks, vector<vector<double>> eCalParams, const vector<vector<Position>>& PixelPositions, float doiSumDistance, const vector<const FloodMapClusters*>& fmClusters, float clusterDistance, float Epsilon){

    // Create coincidence iterator
    CoincidenceIterator c_iter(filePath);
    Coincidence coinc;

    // Initialize Results Array
    vector<vector<vector<float>>> DOIData(64, vector<vector<float>>(3));

    // Loop over all coincidences
    while (c_iter.next(coinc)) {
        if (coinc.coinc1.size() > 0 && coinc.coinc2.size() > 0) {

            // Get Pixel ID
            int pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
            int pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);

            // Get Energies
            float e1 = coinc.coinc1.front().e;
            float e2 = coinc.coinc2.front().e;

            // Calibrate Energies
            if (!eCalParams.empty()) {
                e1 = RealEnergy(e1, eCalParams[pixID1]);
                e2 = RealEnergy(e2, eCalParams[pixID2]);
            }

            // Check If Valid Energy
            if (EnergyPeaks[pixID1].er != -1 && EnergyPeaks[pixID2].er != -1 && EnergyPeaks[pixID1].er < 30 && EnergyPeaks[pixID2].er < 30) {

                bool ValidE = CheckValidCoinc(EnergyPeaks[pixID1], EnergyPeaks[pixID2], e1, e2);
                if (ValidE) {

                    // Compute UVW
                    vector<float> UVW1 = ComputeUVW(coinc.coinc1, PixelPositions[0], eCalParams, pixID1, clusterDistance);
                    vector<float> UVW2 = ComputeUVW(coinc.coinc2, PixelPositions[1], eCalParams, pixID2, clusterDistance);

                    // Check In Cluster
                    bool inCluster1, inCluster2 = true;
                    if (fmClusters.size() > 0){
                        inCluster1 = inCluster(*fmClusters[0], {UVW1[0], UVW1[1], UVW1[2]}, Epsilon);
                        inCluster2 = inCluster(*fmClusters[1], {UVW2[0], UVW2[1], UVW2[2]}, Epsilon);
                    }

                    if (inCluster1 && inCluster2) {

                        // Compute W
                        float W = ComputeW(coinc.coinc2, PixelPositions[1], doiSumDistance, pixID2, eCalParams);

                        // True Depth of Interaction
                        float TrueDOI = DOIPixelPairChannelMap[pixID1][pixID2 % 64];

                        if (abs(TrueDOI) < 6) {
                            // SaveDOI Data
                            DOIData[pixID2 % 64][1].push_back(W);
                            DOIData[pixID2 % 64][0].push_back(TrueDOI);
                        }

                    }
        
                }

            }

        }
    }

    return DOIData;
}

float ComputeW(const std::vector<Single>& Coinc, const vector<Position>& PixelPositions, float sumDistance, int maxHitID, const vector<vector<double>>& eCalParams){
    
    // Max Hit Information
    Position maxHitPos = PixelPositions[maxHitID % 64];
    float maxHitE = Coinc.front().e;
    maxHitE = RealEnergy(maxHitE, eCalParams[maxHitID]);

    float eSum = 0;
    for (Single single : Coinc) {

        int singleID = ChannelToPixel2Mod(single.id);
        Position singlePosition = PixelPositions[singleID % 64];

        if ((abs(singlePosition.x - maxHitPos.x) <= sumDistance) && (abs(singlePosition.y - maxHitPos.y) <= sumDistance)) {
            eSum += RealEnergy(single.e, eCalParams[singleID]);
        }
    }

    // Compute W Variable
    float W = maxHitE / eSum;

    return W;
}

float ComputeW(const std::vector<Single>& Coinc, const vector<pair<int,int>>& SipmMap, float sumDistance, int maxHitID, const vector<vector<double>>& eCalParams){

    // Max Hit Information
    int maxHitX = SipmMap[maxHitID % 64].first;
    int maxHitY = SipmMap[maxHitID % 64].second;
    float maxHitE = Coinc.front().e;
    maxHitE = RealEnergy(maxHitE, eCalParams[maxHitID]);

    float eSum = 0;
    for (Single single : Coinc) {

        int singleID = ChannelToPixel2Mod(single.id);
        int singleX = SipmMap[singleID % 64].first;
        int singleY = SipmMap[singleID % 64].second;

        if ((abs(singleX - maxHitX) <= sumDistance) && (abs(singleY - maxHitY) <= sumDistance)) {
            eSum += RealEnergy(single.e, eCalParams[singleID]);
        }
    }

    // Compute W Variable
    float W = maxHitE / eSum;

    return W;
}

/**
 * @brief Get the Distribution of all measured W's per Pixel
 * 
 * @param filePath Absolute Path to Coincidences
 * @param EnergyPeaks Vector of EnergyPeaks used to select for photoelectric events
 * @param eCalParams The energy calibration parameters used to convert from QDC to Energy
 * @param SipmMap1 Map from channel ID to pixel position
 * @param SipmMap2 Map from channel ID to pixel position
 * @param SumDistance Maximum distance from maxiumum energy single that is summed
 * @param numPixels Total number of scintillator pixels
 * @param hTitles Title of the Histograms
*/
vector<TH1F*> GetWDistributions(char filePath[1024], vector<EnergyPeak> EnergyPeaks, vector<vector<double>> eCalParams, vector<pair<int,int>> SipmMap1, vector<pair<int,int>> SipmMap2, int SumDistance, int numPixels, string hTitles) {

    // Create coincidence iterator
    CoincidenceIterator c_iter(filePath);
    Coincidence coinc;

    // Set Title
    if (hTitles == "") {hTitles = "Distribution of W";}

    // Initialize Distributions
    vector<TH1F*> WDistributions;
    WDistributions.reserve(numPixels);
    for (int i = 0; i < numPixels; i++) {
        WDistributions.push_back(new TH1F(Form("hW_%d", i), Form("%s: ID %d; W (Arb Units); Counts", hTitles.c_str(), i), 100, 0, 1));
    }

    // Loop over all coincidences
    while (c_iter.next(coinc)) {

        if (coinc.coinc1.size() > 0 && coinc.coinc2.size() > 0) {

            // Get Pixel ID
            int pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
            int pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);

            // Get Energies
            float e1 = coinc.coinc1.front().e;
            float e2 = coinc.coinc2.front().e;

            // Calibrate Energies
            if (!eCalParams.empty()) {
                e1 = RealEnergy(e1, eCalParams[pixID1]);
                e2 = RealEnergy(e2, eCalParams[pixID2]);
            }

            // Check If Valid Energy
            if (EnergyPeaks[pixID1].er != -1 && EnergyPeaks[pixID2].er != -1 && EnergyPeaks[pixID2].er < 30 && EnergyPeaks[pixID2].er < 30) {

                bool ValidE = CheckValidCoinc(EnergyPeaks[pixID1], EnergyPeaks[pixID2], e1, e2);
                if (ValidE) {

                    // Coincidence 1

                    // MaxHitPosition
                    int maxHitX = SipmMap1[pixID1].first;
                    int maxHitY = SipmMap1[pixID1].second;

                    // SumSurrounding DOI Hits
                    float eSum = 0;
                    for (Single single : coinc.coinc1) {

                        int singleID = ChannelToPixel2Mod(single.id);
                        int singleX = SipmMap1[singleID].first;
                        int singleY = SipmMap1[singleID].second;

                        if ((abs(singleX - maxHitX) <= SumDistance) && (abs(singleY - maxHitY) <= SumDistance)) {
                            eSum += RealEnergy(single.e, eCalParams[singleID]);
                        }
                    }

                    // Compute DOI Variable and Fill
                    float W = e2 / eSum;
                    WDistributions[pixID1]->Fill(W);

                    // Coincidence 2

                    // MaxHitPosition
                    maxHitX = SipmMap2[pixID2 % 64].first;
                    maxHitY = SipmMap2[pixID2 % 64].second;

                    // SumSurrounding DOI Hits
                    eSum = 0;
                    for (Single single : coinc.coinc2) {

                        int singleID = ChannelToPixel2Mod(single.id);
                        int singleX = SipmMap2[singleID % 64].first;
                        int singleY = SipmMap2[singleID % 64].second;

                        if ((abs(singleX - maxHitX) <= SumDistance) && (abs(singleY - maxHitY) <= SumDistance)) {
                            eSum += RealEnergy(single.e, eCalParams[singleID]);
                        }
                    }

                    // Compute DOI Variable and Fill
                    W = e2 / eSum;
                    WDistributions[pixID2]->Fill(W);
                    
                }

            }

        }
    }

    return WDistributions;

}

/**
 * @brief Get the Distribution of all measured W's per Pixel seperated by teh True DOI
 * 
 * @param DOIData Data containing the True DOIs and W's per pixel
 * @param minTotalEntries Minium number of entries per pixel
 * @param minBinEntries Minium number of entries per bin to perform Fit
 * @param hTitles The preffered titles for the histograms
*/
vector<vector<DOIBin>> GetTrueDOIWDistributions(vector<vector<vector<float>>> DOIData, int minTotalEntries, int minBinEntries, float binWidth, string hTitles){

    // Set Titles
    if (hTitles == "") {hTitles = "Distribution of W Seperated by True DOI";}

    // Create Results Vector
    vector<vector<DOIBin>> DOIPixelBins(DOIData.size());

    // Loop Over All Pixels
    for (int pixel = 0; pixel < DOIData.size(); pixel++) {

        if (DOIData[pixel][0].size() > minTotalEntries) {

            // Get Unique True DOI Positions
            vector<float> TrueDOIPositions = DOIData[pixel][0];
            sort(TrueDOIPositions.begin(), TrueDOIPositions.end());
            TrueDOIPositions.erase(unique(TrueDOIPositions.begin(), TrueDOIPositions.end()), TrueDOIPositions.end());

            // Get Plot Extremities and Number of Bins
            auto min_w_it = min_element(DOIData[pixel][1].begin(), DOIData[pixel][1].end());
            float min_w = *min_w_it;
            auto max_w_it = max_element(DOIData[pixel][1].begin(), DOIData[pixel][1].end());
            float max_w = *max_w_it;
            int no_bins = (max_w - min_w) / binWidth;

            // Create Histograms
            vector<TH1F*> WDistributions;
            WDistributions.reserve(TrueDOIPositions.size());
            for (int i = 0; i < TrueDOIPositions.size(); i++) {
                WDistributions.push_back(new TH1F(Form("hW_%d", i), Form("%s: ID %d; W (Arb Units); Counts", hTitles.c_str(), 64 + pixel), no_bins, min_w, max_w));
                WDistributions[i]->SetLineColor(i + 1);
            }

            // Loop Over All Pixel Data and Fill Histograms
            for (int i = 0; i < DOIData[pixel][0].size(); i++){
                auto HistogramIndexIt = find(TrueDOIPositions.begin(), TrueDOIPositions.end(), DOIData[pixel][0][i]);
                int HistogramIndex = HistogramIndexIt - TrueDOIPositions.begin();
                WDistributions[HistogramIndex]->Fill(DOIData[pixel][1][i]);
            }

            // Get Maximum Hitsogram Amplitide
            float max_amp = 0;
            for (int i = 0; i < WDistributions.size(); i++){
                if (WDistributions[i]->GetMaximum() > max_amp) {max_amp = WDistributions[i]->GetMaximum();}
            }
            max_amp += 10;

            // Characterize Histograms and Add to the DOIBins
            for (int i = 0; i < WDistributions.size(); i++) {
                if (WDistributions[i]->GetEntries() > minBinEntries) {
                    vector<double> GausParams = fitGaus(WDistributions[i], 0.1);
                    WDistributions[i]->SetMaximum(max_amp);
                    DOIPixelBins[pixel].push_back({WDistributions[i], GausParams[0], GausParams[1], GausParams[2], TrueDOIPositions[i]});
                } else {
                    WDistributions[i]->SetMaximum(max_amp);
                    DOIPixelBins[pixel].push_back({WDistributions[i], -1, -1, -1, TrueDOIPositions[i]});
                }
            }
        }
    }

    return DOIPixelBins;
}

vector<pair<float,float>> GetDOIFunctions(vector<vector<DOIBin>> DOIPixelBins){

    // Initialize Output 
    vector<pair<float,float>> DOIFunctionParameters;

    // Loop Over All Pixels
    for (vector<DOIBin> Bins : DOIPixelBins) {
        
        // Check if There was enough Data
        if (Bins.size() > 0) {

            // Extract the Data
            vector<float> TrueDOIs;
            vector<float> WMeans;
            vector<float> WStdDev;
            for (DOIBin Bin : Bins){
                TrueDOIs.push_back(Bin.trueDOI);
                WMeans.push_back(Bin.mean);
                WStdDev.push_back(Bin.stddev);
            }

            // Create Graph
            TGraphErrors *funcGraph = new TGraphErrors(TrueDOIs.size(), TrueDOIs.data(), WMeans.data(), nullptr, WStdDev.data());

            // Fit Function
            TFitResultPtr fitResult = funcGraph->Fit("pol1", "S");
            TF1 *fitLine = funcGraph->GetFunction("pol1");

            // Save Parameters
            DOIFunctionParameters.push_back({fitLine->GetParameter(0),fitLine->GetParameter(1)});
            cout << fitLine->GetParameter(0) << ", " << fitLine->GetParameter(1) << "\n";

        }else {
            DOIFunctionParameters.push_back({-1,-1});
        }

    }

    return DOIFunctionParameters;

}

float ComputeDOI(float w, float m, float c){
    return (w - c) / m;
}

vector<DOIRes> GetDOIResolution(vector<vector<vector<float>>> DOIData, vector<pair<float,float>> DOIFunctionParameters, string hTitles) {

    // Set hTitles
    if (hTitles == "") {hTitles = "Distribution of DOI Errors";}

    // Create Results Vector
    vector<DOIRes> DOIResolutions;

    // Loop Over All Pixels
    for (int pixel = 0; pixel < DOIData.size(); pixel++) {

        // Check if a DOI Function Exists
        if (DOIFunctionParameters[pixel].first != -1) {

            // Create Histogram
            TH1F* hDOIError = new TH1F(Form("hDOIError_%d", 64 + pixel), Form("%s: ID %d; Z_{true} - Z_{predicted} (mm); Counts", hTitles.c_str(), 64 + pixel), 20, -30, 30);

            // Loop Over All Events and Fill Histogram
            for (int i = 0; i < DOIData[pixel][0].size(); i++){
                float pred_doi = ComputeDOI(DOIData[pixel][1][i], DOIFunctionParameters[pixel].second, DOIFunctionParameters[pixel].first);
                hDOIError->Fill(pred_doi - DOIData[pixel][0][i]);
            }

            // Fit Gaussian
            vector<double> GausParameters = fitGaus(hDOIError, 30);

            // Save DOI Resolution
            DOIResolutions.push_back({hDOIError, GausParameters[0], GausParameters[1], GausParameters[2]});

        } else {
            TH1F* hDOIError = new TH1F(Form("hDOIError_%d", 64 + pixel), Form("%s: ID %d; Z_{true} - Z_{predicted} (mm); Counts", hTitles.c_str(), 64 + pixel), 60, -15, 15);
            DOIResolutions.push_back({hDOIError, -1, -1, -1});
        }

    }

    return DOIResolutions;

}

vector<vector<pair<float,DOIRes>>> GetDOIResolutionBinned(vector<vector<vector<float>>>DOIData, vector<pair<float,float>> DOIFunctionParameters, string hTitles){

    // Set hTitles
    if (hTitles == "") {hTitles = "Distribution of DOI Errors";}

    // Create Results Vector
    vector<vector<pair<float,DOIRes>>> DOIResBins;

    // Loop Over All Pixels
    for (int pixel = 0; pixel < DOIData.size(); pixel++) {

        // Check if a DOI Function Exists
        if (DOIFunctionParameters[pixel].first != -1) {
           
            // Get all True DOIs
            vector<float> TrueDOIs = DOIData[pixel][0];
            sort(TrueDOIs.begin(), TrueDOIs.end());
            TrueDOIs.erase(unique(TrueDOIs.begin(), TrueDOIs.end()),TrueDOIs.end());

            // Create Histograms
            vector<TH1F*> hDOIErrors;
            for (int i = 0; i < TrueDOIs.size(); i++){
                hDOIErrors.push_back(new TH1F(Form("hDOIError_%d_%d", 64 + pixel, i), Form("%s: ID %d; %f - Z_{predicted} (mm); Counts", hTitles.c_str(), 64 + pixel, TrueDOIs[i]), 20, -30, 30));
            }

            // Loop Over All Events and Fill Histogram
            for (int i = 0; i < DOIData[pixel][0].size(); i++){
                auto TrueDOI_it = find(TrueDOIs.begin(), TrueDOIs.end(), DOIData[pixel][0][i]);
                int TrueDOI_index = distance(TrueDOIs.begin(), TrueDOI_it);
                float pred_doi = ComputeDOI(DOIData[pixel][1][i], DOIFunctionParameters[pixel].second, DOIFunctionParameters[pixel].first);
                hDOIErrors[TrueDOI_index]->Fill(pred_doi - DOIData[pixel][0][i]);
            }

            // Loop Over All True DOIs
            vector<pair<float,DOIRes>> PixelEntry;
            for (int i = 0; i < TrueDOIs.size(); i++){

                // Fit Gaussian
                vector<double> GausParameters = fitGaus(hDOIErrors[i], 15);

                // Save DOI Resolution
                PixelEntry.push_back({TrueDOIs[i], {hDOIErrors[i], GausParameters[0], GausParameters[1], GausParameters[2]}});

            }

            // Push Back Entry
            DOIResBins.push_back(PixelEntry);

        } else {
            TH1F* hDOIError = new TH1F(Form("hDOIError_%d", 64 + pixel), Form("%s: ID %d; Z_{true} - Z_{predicted} (mm); Counts", hTitles.c_str(), 64 + pixel), 60, -15, 15);
            DOIResBins.push_back({});
        }

    }

    return DOIResBins;
}

/**
 * @brief Combine the DOI Data
 * 
 * @param OriginalDOIData Original DOI Data that will be added to
 * @param NewDOIData New DOI Datata that will be added to the priginal DOIData 
*/
vector<vector<vector<float>>> CombineDOIData(vector<vector<vector<float>>> OriginalDOIData, vector<vector<vector<float>>> NewDOIData){

    for (int pixel = 0; pixel < OriginalDOIData.size(); pixel ++){
        for (int variable = 0; variable < OriginalDOIData[pixel].size(); variable ++){
            OriginalDOIData[pixel][variable].insert(OriginalDOIData[pixel][variable].end(), NewDOIData[pixel][variable].begin(), NewDOIData[pixel][variable].end());
        }
    }
    return OriginalDOIData;
}


void SaveFormattedDOIData(vector<string> coincNames, string saveFilePath, vector<pair<int,int>> DOISipmMap, vector<vector<float>> DOIPixelPairChannelMap, vector<EnergyPeak> EnergyPeaks, vector<vector<double>> eCalParams, bool NonDOIECutOnly){

    // OpenFile
    ofstream dataFile(saveFilePath);

    // Add Header Line
    string headerLine = "True DOI";
    for (int i = 0; i < 64; i++){headerLine = headerLine + "," + to_string(i);}
    headerLine = headerLine + "\n";
    dataFile << headerLine;

    // Loop Over All Coincidence Files
    for(string strCoincName : coincNames) {

        // Extract Coinc Name
        char coincName[1024];
        strncpy(coincName, strCoincName.c_str(), sizeof(coincName) - 1);
        coincName[sizeof(coincName) - 1] = '\0';

        // Create CoincidenceIterator and Coincidence
        CoincidenceIterator c_iter(coincName);
        Coincidence coinc;

        // Loop over all coincidences
        while (c_iter.next(coinc)) {
            if (coinc.coinc1.size() > 0 && coinc.coinc2.size() > 0) {

                // Get Pixel ID
                int pixID1 = ChannelToPixel2Mod(coinc.coinc1.front().id);
                int pixID2 = ChannelToPixel2Mod(coinc.coinc2.front().id);

                // Get Energies
                float e1 = coinc.coinc1.front().e;
                float e2 = coinc.coinc2.front().e;

                // Calibrate Energies
                if (!eCalParams.empty()) {
                    e1 = RealEnergy(e1, eCalParams[pixID1]);
                    e2 = RealEnergy(e2, eCalParams[pixID2]);
                }

                // Check If Valid Entry
                bool Valid = true;
                if (!EnergyPeaks.empty()){

                    if (!NonDOIECutOnly) { // Cut on both Max Energies

                        if (EnergyPeaks[pixID1].er != -1 && EnergyPeaks[pixID2].er != -1 && EnergyPeaks[pixID1].er < 50 && EnergyPeaks[pixID2].er < 50) {
                        Valid = CheckValidCoinc(EnergyPeaks[pixID1], EnergyPeaks[pixID2], e1, e2);     
                        } else {
                            Valid = false;
                        }
                        
                    } else { // Cut on only the NonDOI Energy

                        if (EnergyPeaks[pixID1].er != -1 && EnergyPeaks[pixID1].er < 50) {
                            Valid = CheckValidGroup(EnergyPeaks[pixID1], e1);     
                        } else {
                            Valid = false;
                        }

                    }
                }

                if (Valid) {
                    
                    // Get True DOI
                    float TrueDOI = DOIPixelPairChannelMap[pixID1][pixID2 % 64];
                    string Line = floatToString(TrueDOI, 5);

                    // Get All Singles
                    vector<float> Singles(64, 0.0f);
                    for (Single single : coinc.coinc2) {
                        int singleID = ChannelToPixel2Mod(single.id);
                        Singles[singleID % 64] = RealEnergy(single.e, eCalParams[singleID]);
                    }

                    // Add Singles to Line
                    for (int i = 0; i < 64; i++){Line = Line + "," + floatToString(Singles[i],5);}
                    Line = Line + "\n";

                    // Write Line to Data File
                    dataFile << Line;

                }

            }
        }

    }

}

void SaveDOIFunc(vector<pair<float,float>> FunctionParameters, string filePath) {

    // Open File
    ofstream mapFile(filePath);

    // Write Header
    mapFile << "ChannelID,m,c\n";

    // Loop Over all SiPMs
    for (int i = 0; i < FunctionParameters.size(); i++) {
        if (FunctionParameters[i].second != -1) {
            mapFile << to_string(i) << "," << floatToString(FunctionParameters[i].second,10) << "," << floatToString(FunctionParameters[i].first,10) << "\n";
        }else{
            mapFile << to_string(i) << ",,\n";
        }
        
    }

}

std::string floatToString(float val, int decimals) {
    std::ostringstream stream;
    stream << std::fixed << std::setprecision(decimals) << val;
    return stream.str();
}