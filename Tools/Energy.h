#pragma once

// Tool Imports
#include "DataStructs.h"
#include "Iterators/GroupIterator.h"
#include "Iterators/CoincidenceIterator.h"
#include "Indexing.h"
#include "Files.h"
// #include "Position.h"

// Forwward Declarations
struct FloodMapClusters;
struct Position;

// ROOT Imports
#include <TF1.h>
#include <TSpectrum.h>
#include <TCanvas.h>
#include <TH1F.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH2F.h>
#include <TProfile.h>

// Standard Imports
#include <vector>
#include <algorithm>
#include <utility>
#include <ranges>
#include <array>

// Constants
constexpr int Ba_Peaks[3] = {356, 81, 31};
constexpr int Cs_Peaks[2] = {662, 32};
constexpr int Na_Peaks[1] = {511};
constexpr int L_Peaks[3] = {307, 202, 88};
constexpr const char* EExpr = "[0]+([1]/[2])*(1-exp(-[2]*x))";
constexpr const char* QExpr = "-(1/[2]) * log(1 - ([2]/[1]) * (x - [0]))";
constexpr double CalEst[3] = {0, 600, 0.05};

// Structures
struct EnergyPeak{
    float fwhm;
    float peakPos;
    float ppUncert;
    float sigma;
    double nEntries;
    float er;
    vector<float> fitParams;
    string fitType;
    float redChi;
    float pVal;
};

struct EnergyCalFunction {
    vector<double> calParams;
    vector<pair<EnergyPeak,int>> calPoints;
};

struct EnergyCalFunctions {
    vector<double> globCalParams;
    vector<vector<double>> chanCalParams;
    vector<pair<EnergyPeak, int>> globCalPoints;
    vector<vector<pair<EnergyPeak, int>>> chanCalPoints;
    vector<vector<EnergyPeak>> Ba_calPeaks;
    vector<vector<EnergyPeak>> Cs_calPeaks;
    vector<vector<EnergyPeak>> Na_calPeaks;
};

using namespace std;

// Group File Extractions
TH1F* GetGlobESGroup(char filePath[1024], string hTitle = "");
vector<TH1F*> GetChanESGroup(char filePath[1024], int NumPixels, bool multiplex = false, vector<vector<double>> calParams = {}, string hTitles = "", int histMax = 50, int noBins = 50 * 4);
vector<TH1F*> GetMultChanESGroup(char filePath[1024], int NumPixels, string hTitles = "", int histMax = 50, int noBins = 50 * 4);
pair<TH1F*, vector<TH1F*>> GetAllESGroup(char filePath[1024], int numPixels, bool multiplex = false, string hGlobTitle = "", string hChanTitles = "", int histMax = 50, int noBins = 50 * 4);
void SumSurrHits(Coincidence coinc, float& e1, float& e2, vector<vector<double>>& calFuncParam, vector<pair<int,int>>& pixelMap, float eCut = -1);

// Coinc File Extractions
vector<TH1F*> GetChanESCoinc(char filePath[1024], int numPixels, const vector<const FloodMapClusters*>& fmClusters, string hTitles = "", vector<vector<double>> calParams = {}, int histMax = 35, int noBins = 35 * 4, float eCut = -1, const vector<vector<Position>>& pixelPositions = {}, float sumDistance = -1, float Epsilon = -1);
vector<TH1F*> GetChanESCoinc(char filePath[1024], int numPixels, string hTitles = "", bool multiplex = false, vector<vector<double>> calParams = {}, int histMax = 35, int noBins = 35 * 4, vector<pair<int,int>> pixelMap = {}, float eCut = -1);
TH1F* GetGlobESCoinc(char filePath[1024], string hTitle = "", bool multiplex = false, vector<vector<double>> calParams = {}, int histMax = 35, int noBins = 35 * 4);
vector<vector<TH1F*>> GetChanESCoincParam(char filePath[1024], char indexPath[1024], int numPixels, string hTitles = "", bool multiplex = false, int histMax = 35, int noBins = 35 * 4);
vector<TH1F*> GetChanESCoincNoSource(char filePath[1024], int numPixels, string hTitles = "", vector<vector<double>> calParams = {}, int histMax = 35, int noBins = 35 * 4, vector<pair<int, int>> pixelMap = {}, float eCut = -1, bool LaterTime = false, pair<float,vector<TF1*>> TDvsMinECut = {-1,{}}, bool edgeOnly = false);

// Characterize Energy Peaks Gaussian
vector<EnergyPeak> CharEnergyPeaks(TH1F* hE, int numPeaks, int fitWidth = 2, int minEntries = 1000, float resolution = 2.0, float sigma = 1.0, float minheight = 0.08, string searchType = " ", vector<Double_t> estPeakPositions = {});
vector<EnergyPeak> CharEnergyPeaks(vector<TH1F*> EnergySpectra, int numPixels, int fitWidth = 2, int minEntries= 30000);

// Char Energy Peaks Exponential Guassian
EnergyPeak CharEnergyPeakExp(TH1F* hE, int fitWidth = 2, int minEntries = 1000, bool multiplex = false, float estPeakPos = -1, float minPeakPos = -1);
vector<EnergyPeak> CharEnergyPeaksExp(vector<TH1F*> EnergySpectra, int numPixels, int fitWidth = 2, int minEntries= 30000, float estPeakPos = -1, float minPeakPos = -1);

// Char Energy Peaks Mixture of Guassian
EnergyPeak CharEnergyPeakMixGaus(TH1F* hE, int fitWidth = 2, int minEntries = 1000, bool multiplex = false);
vector<EnergyPeak> CharEnergyPeaksMixGaus(vector<TH1F*> EnergySpectra, int numPixels, int fitWidth = 2, int minEntries= 30000);

// Energy Windowing
void SelectPeakCoinc(vector<Coincidence>* coincs, float peakPos1, float window1, float peakPos2, float window2);
bool CheckValidCoinc(EnergyPeak peak1, EnergyPeak peak2, float e1, float e2);
bool CheckValidGroup(EnergyPeak peak, float e);

// Characterize Energy Resolution
pair<float, float> CharEnergyResolution(vector<EnergyPeak> EnergyPeaks, int nBins = 30, int fitWidth = 5, pair<int,int> erLimits = {5,20});

// Multiplexing
void GetMultiplexedEnergy(const Coincidence &coinc, float &e1, float &e2);
float GetMultiplexedEnergy(const Group &group);

// Energy Calibration
vector<EnergyPeak> GetCalPoints(TH1F* EnergySpectrum, vector<pair<EnergyPeak, int>>& calPoints, string Source, int minEnergyEntries = 1000, int fitWidth = 1, float resolution = 2.0, float sigma = 1.0, float minheight = 0.08, string type = " ");
vector<vector<EnergyPeak>> GetCalPoints(vector<TH1F*> EnergySpectra, vector<vector<pair<EnergyPeak, int>>>& calPoints, string Source, int minEnergyEntries = 1000, int fitWidth = 1, float resolution = 2.0, float sigma = 1.0, float minheight = 0.08, string type = " ");
vector<double> FitEnergyCalFunction(vector<pair<EnergyPeak,int>> const calPoints, string gTitle = "", int chi2Thresh = 1000);
vector<vector<double>> FitEnergyCalFunctions(vector<vector<pair<EnergyPeak,int>>> const calPoints, string gTitle = "", int chi2Thresh = 1000);
float RealEnergy(float auEnergy, vector<double> params);

// Miscellaneous
pair<vector<TH2F*>,vector<TF1*>> GetTDvsEnergy(char filePath[1024], int numPixels = 128);