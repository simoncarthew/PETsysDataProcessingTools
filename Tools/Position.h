/*
A library for all Position relation Functions. Floodmaps, count distributions, hit distance dsitributions, etc.
*/

#pragma once

// ROOT Imports
#include <TH1F.h>
#include <TH2F.h>
#include <TGraphErrors.h>
#include "nanoflann.hpp"

// Standard Imports
// #include <optional>

// Structures and TypeDefs
struct Position{
    float x;
    float y; 
    float z;
};

struct DOIBin{
    TH1F* hist;
    double amplitude;
    double mean;
    double stddev;
    float trueDOI;
};

struct DOIRes{
    TH1F* hist;
    double amplitude;
    double mean;
    double stddev;
};

struct FloodMapPoint3D{
    float u;
    float v;
    float w;
};

struct FloodMapPoint3DAdapter{

    const std::vector<FloodMapPoint3D>& FloodMap3DPoints;

    FloodMapPoint3DAdapter(const std::vector<FloodMapPoint3D>& Points) : FloodMap3DPoints(Points) {}

    inline size_t kdtree_get_point_count() const {return FloodMap3DPoints.size();}

    inline float kdtree_get_pt(const size_t idx, const size_t dim) const {
        if (dim == 0) return FloodMap3DPoints[idx].u;
        if (dim == 1) return FloodMap3DPoints[idx].v;
        return FloodMap3DPoints[idx].w;
    }

    template <class BBOX>
    bool kdtree_get_bbox(BBOX&) const { return false; }

};

// typedef nanoflann::KDTreeSingleIndexAdaptor <
//         nanoflann::L2_Simple_Adaptor<float, FloodMapPoint3DAdapter>,   // Distance Metric (Squared Euclidian)
//         FloodMapPoint3DAdapter,                                         // Point Adapter
//         3                                                               // Number of Dimensions
//     > KDTree;

typedef nanoflann::KDTreeSingleIndexAdaptor<
    nanoflann::L2_Simple_Adaptor<float, FloodMapPoint3DAdapter>,
    FloodMapPoint3DAdapter,
    3
> KDTree;

struct FloodMapClusters {
    std::shared_ptr<FloodMapPoint3DAdapter> Adaptor = nullptr;
    std::vector<FloodMapPoint3D> ClusteredPoints;
    std::shared_ptr<KDTree> Tree = nullptr;
    float minU = 0.0f, maxU = 0.0f;
    float minV = 0.0f, maxV = 0.0f;
};

// Tool Imports
#include "Energy.h"
#include "Files.h"
#include "Plotting.h"

// Forward Declaration
struct EnergyPeak;

// General Imports
#include <vector>
#include <string>
#include <fstream>
#include <format>

using namespace std;

// Pixel Mapping
vector<pair<int,int>> LoadPixelMapping(string filePath = "Tools/Resources/ChannelID_Pixel.csv");
vector<pair<int,int>> RotateTable(vector<pair<int,int>> old_table, int direction, int degree, int array_size = 8);
vector<pair<int,int>> FlipTable(vector<pair<int,int>> old_table, int axis, int array_size = 8);
vector<vector<int>> FlipFloodMap(vector<vector<int>> old_flood_map, int axis);
void SaveSipmMap(vector<pair<int,int>> SipmMap, string filePath);

// Pixel Positioning
vector<Position> CreatePositionMap(vector<pair<int,int>> mapTable, Position Center, int arraySize = 8, float pixelLength = 15, float sipmPitch = 3.2);
vector<Position> CreateSipmPositionMap(vector<pair<int,int>> mapTable, Position Center, int arraySize = 8, float sipmPitch = 3.2);

// Counts
vector<vector<vector<int>>> GetPixelCountsCoinc2D(char filePath[1024], vector<pair<int,int>> pixelMap1, vector<pair<int,int>> pixelMap2, vector<EnergyPeak> EnergyPeaks = {}, vector<vector<double>> calFuncParams = {});
vector<TH1F*> GetChannelCountsCoinc(char filePath[1024], int numModules = 2, int numChannels = 1024, string Title = "");
vector<vector<vector<int>>> CombinePixelCounts(vector<vector<vector<int>>> Counts1, vector<vector<vector<int>>> Counts2);

// Hit Positioning
vector<vector<vector<pair<int,int>>>> GetHitDistances(char filePath[1024], vector<EnergyPeak> EnergyPeaks, int numPixels, vector<pair<int,int>> Mod1Table, vector<pair<int,int>> Mod2Table);
vector<vector<pair<int,int>>> GetGlobHitDistances(vector<vector<vector<pair<int,int>>>> hitDistances);

// Flood Maps
vector<TH2F*> GetFloodMap(char filePath[1024], vector<vector<Position>> PixelPositions, float moduleWidth, float binWidth, vector<EnergyPeak> EnergyPeaks, vector<vector<double>> eCalParams, string Title, float maxDistance, float minEnergy);
vector<vector<FloodMapPoint3D>> Get3DFloodMapData(char filePath[1024], vector<vector<Position>> PixelPositions, vector<EnergyPeak> EnergyPeaks, vector<vector<double>> eCalParams, float maxDistance, float minEnergy);
FloodMapClusters GetFloodMapClusters(const vector<FloodMapPoint3D>&  FloodMap3DPoints, double Epsilon, int minNeighbours);
bool inCluster(const FloodMapClusters&  Clusters, FloodMapPoint3D Point, float Epsilon);
vector<FloodMapPoint3D> GetDescaledFloodMapPoints(const FloodMapClusters&  Clusters);

// Depth-of-Interaction
vector<vector<float>> LoadDOIPixelPairIndexMap(string csvDOIPixelPairIndexFile = "/home/simon/Masters/Hardware/process/Tools/Resources/DOI_Pixel_Table.csv");
vector<vector<float>> GetDOIPixelPairChannelMap(vector<pair<int,int>> NonDOISipmMap, vector<pair<int,int>> DOISipmMap, vector<vector<float>> PixelPairIndexMap);
vector<vector<vector<float>>> GetDOIData(char filePath[1024], vector<vector<float>> DOIPixelPairChannelMap, vector<EnergyPeak> EnergyPeaks, vector<vector<double>> eCalParams, const vector<vector<Position>>& PixelPositions, float doiSumDistance, const vector<const FloodMapClusters*>& fmClusters = {}, float clusterDistance = -1, float Epsilon = -1);
vector<TH1F*> GetWDistributions(char filePath[1024], vector<EnergyPeak> EnergyPeaks, vector<vector<double>> eCalParams, vector<pair<int,int>> SipmMap1, vector<pair<int,int>> SipmMap2, int SumDistance, int numPixels, string hTitles = "");
vector<vector<DOIBin>> GetTrueDOIWDistributions(vector<vector<vector<float>>> DOIData, int minTotalEntries, int minBinEntries, float binWidth, string hTitles = "");
vector<pair<float,float>> GetDOIFunctions(vector<vector<DOIBin>> DOIPixelBins);
vector<DOIRes> GetDOIResolution(vector<vector<vector<float>>>DOIData, vector<pair<float,float>> DOIFunctionParameters, string hTitles = "");
vector<vector<pair<float,DOIRes>>> GetDOIResolutionBinned(vector<vector<vector<float>>>DOIData, vector<pair<float,float>> DOIFunctionParameters, string hTitles = "");
pair<float,float> ComputeUV(const std::vector<Single>& Coinc, const vector<Position>& PixelPositions, const vector<vector<double>>& eCalParams, int maxHitPixID, float maxDistance);
vector<float> ComputeUVW(const std::vector<Single>& Coinc, const vector<Position>& PixelPositions, const vector<vector<double>>& eCalParams, int maxHitPixID, float maxDistance);
float ComputeW(const std::vector<Single>& Coinc, const vector<Position>& PixelPositions, float sumDistance, int maxHitID, const vector<vector<double>>& eCalParams);
float ComputeW(const std::vector<Single>& Coinc, const vector<pair<int,int>>& SipmMap, float sumDistance, int maxHitID, const vector<vector<double>>& eCalParams);
float ComputeDOI(float w, float m, float c);
vector<vector<vector<float>>> CombineDOIData(vector<vector<vector<float>>> OriginalDOIData, vector<vector<vector<float>>> NewDOIData);
void SaveFormattedDOIData(vector<string> coincNames, string saveFilePath, vector<pair<int,int>> DOISipmMap, vector<vector<float>> DOIPixelPairChannelMap, vector<EnergyPeak> EnergyPeaks, vector<vector<double>> eCalParams, bool NonDOIECutOnly = false);
void SaveDOIFunc(vector<pair<float,float>> FunctionParameters, string filePath);

// Utility
string floatToString(float val, int decimals);