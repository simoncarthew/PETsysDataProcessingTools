#pragma once

// ROOT Imports
#include <TF1.h>
#include <TSpectrum.h>
#include <TH1F.h>

// Tool Imports
#include "DataStructs.h"
#include "Iterators/CoincidenceIterator.h"
#include "Energy.h"
#include "Indexing.h"

// STD Imports
#include <vector>
#include <algorithm>
#include <utility>
#include <eigen3/Eigen/Dense>

// Structures
struct CT{
    float fwhm;
    float mean;
    float sigma;
};

using namespace std;

// File Extractions
vector<TH1F*> GetChanCTCoinc(char filePath[1024], vector<EnergyPeak> EnergyPeaks, int NumPixels, bool multiplex, string hTitles = "", int histLim = 5000, int noBins = 100, vector<vector<double>> calFuncParams = {}, vector<pair<int,int>> pixelMap = {});
vector<vector<TH1F*>> GetChanCTCoincParam(char filePath[1024], char indexFile[1024], vector<vector<EnergyPeak>>EnergyPeaks, int NumPixels, bool multiplex, string hTitles = "", int histLim = 5000, int noBins = 100);

// Calculations
void GetMultiplexedTime(const Coincidence &coinc, long long &time1, long long &time2);

// Characterization
CT CharCT(TH1F* hCT, int fitWidth = 300);
vector<CT> CharCTs(vector<TH1F*> CoincTimingSpectra, int minEntries, int fitWidth = 300);

// Time Offset Calibration
Eigen::VectorXd ComputeTimeOffsets(vector<CT> CTs, int numChannels = 128);
void SaveOffsets(Eigen::VectorXd Offsets, string saveFile, int Mod1Num, int Mod2Num);
// vector<float> Compute PairOffsetErrors(Eigen::VectorXd Offsets, )