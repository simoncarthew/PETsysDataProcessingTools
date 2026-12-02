#pragma once

// Tool Imports
#include "Energy.h"
#include "Timing.h"
#include "Imaging.h"
#include "Position.h"

// ROOT Imports
#include <TMarker.h>
#include <TH2F.h>
#include <TPaveStats.h>
#include <TPaletteAxis.h>
#include <TStyle.h>
#include <TGraph2D.h>

// STD Imports
#include <vector>
#include <utility>
#include <filesystem>
#include <numeric>
#include <tuple>
#include <cmath>
#include <algorithm>

// Constants
inline double AXIS_TITLE_SIZE = 0.04;
inline double TITLE_SIZE = 0.045;
inline double LEFT_MARGIN = 0.15;
inline int CANVAS_WIDTH = 800;
inline int CANVAS_HEIGHT = 600;

using namespace std;

// Counts
void PlotChannelCounts(vector<TH1F*> hCounts, string filePath = "", int cWidth = 900, int cHeight = 600);

// Energy Spectra
void PlotEnergySpectrum(TH1F* hES, vector<EnergyPeak> peaks, string Title = "", string filePath = "", int cWidth = 900, int cHeight = 600, string xAxis = "Energy (QDC Units)", pair<int, int> pix_pos = {-1,-1}, bool statsBar = true);
void drawPeak(TH1F*hES, EnergyPeak* peak);
void PlotEnergySpectra(vector<TH1F*> EnergySpectra, vector<EnergyPeak> EnergyPeaks, string folderPath, string hTitles = "", string xAxis = "Energy (QDC Units)", int module_no = -1, vector<pair<int,int>> map_table = {}, bool statsBar = true);
void PlotEnergySpectra(vector<TH1F*> EnergySpectra, vector<vector<EnergyPeak>> EnergyPeaks, string folderPath, string hTitles = "", string xAxis = "Energy (QDC Units)", int module_no = -1, vector<pair<int,int>> map_table = {}, bool statsBar = true);
void PlotCalibrationFunction(vector<double> params, vector<pair<EnergyPeak,int>> calPoints, string Title = "", string filePath = "");
void PlotCalibrationFunctions(vector<vector<double>> params, vector<vector<pair<EnergyPeak,int>>> calPoints, string Title = "", string folderPath = "");
void PlotSumCalibrationFunction(vector<pair<EnergyPeak,int>> calPoints, string Title = "", string filePath = "");
// void PlotSumCalibrationFunctions(vector<vector<double>> params, vector<vector<pair<EnergyPeak,int>>> calPoints, string Title = "", string folderPath = "");

// Fit Quality
void PlotCharPeakFitQuality(vector<EnergyPeak> EnergyPeaks, string filePath = "", int cWidth = 900, int cHeight = 600);
void PlotERvsFitQuality(vector<EnergyPeak> EnergyPeaks, string filePath = "", int cWidth = 900, int cHeight = 600);

// Energy
float PlotEnergyResolution(vector<EnergyPeak> EnergyPeaks, string Title = "", string filePath = "", float ER = -1, float sigma = -1, bool drawGaus = true, pair<int,int> erLimits = {5,20});
void PlotEnergyResolution(vector<EnergyPeak> Mod1EnergyPeaks, vector<EnergyPeak> Mod2EnergyPeaks, string Title = "", string filePath = "", float ER1 = -1, float sigma1 = -1, float ER2 = -1, float sigma2 = -1, bool drawGaus = true, pair<int,int> erLimits = {5,20});
void PlotEnergyResolutionPosition(vector<EnergyPeak> EnergyPeaks, vector<pair<int, int>> position_table, int module_no, string Title = "", string filePath = "");
void PlotPeakPosition(vector<EnergyPeak> EnergyPeaks, string eUnits = "QDC", pair<int,int> peakLimits = {10,25}, string Title = "", string filePath = "", pair<int,int> canvasSize = {CANVAS_WIDTH, CANVAS_HEIGHT});
void PlotPeakPosition2D(vector<EnergyPeak> EnergyPeaks, vector<pair<int, int>> position_table, string eUnits = "QDC", string Title = "", string filePath = "", pair<int,int> canvasSize = {CANVAS_WIDTH, CANVAS_WIDTH});

// Time Spectra
void PlotCTSpectrum(TH1F* hCT, CT ct, string Title = "", string filePath = "");
void PlotCTSpecta(vector<TH1F*> CoincTimingSpectra, vector<CT> CTs, string Titles = "", string folderPath = "", int minEntries = -1);

// Timing Offset
void PlotPairOffsets(vector<CT> CharCTs, string Title = "", string filePath = "", int cWidth = 900, int cHeight = 600, int hMin = -1500, int hMax = 1500, string xAxisTitle = "");
void PlotPixelOffset(Eigen::VectorXd Offsets, string Title = "", string filePath = "", int cWidth = 900, int cHeight = 600);

// Coincidence Timing Resolution
float PlotCTR(vector<CT> CTs, string Title = "", string filePath = "");
void PlotCTRPosition(vector<CT> CTs, vector<pair<int, int>> position_table_1, vector<pair<int, int>> position_table_2, string Title = "", string filePath = "");
void PlotCTRPositionInd(int module_no, vector<vector<vector<double>>> entries, vector<pair<int, int>> position_table, string Title = "", string filePath = "");

// Indexing
void PlotPixelCounts2D(vector<vector<int>> pixelCounts, string Title = "", string filePath = "", string xTitle = "Column", string yTitle = "Row");

// Position
void PlotNumHitsPerGroup(vector<vector<pair<int,int>>> hitDistances, string filePath = "", string Title = "", int cWidth = 800, int cHeight = 600);
void PlotHitDistances1D(vector<vector<pair<int,int>>> hitDistances, string filePath = "", string Title = "", int cWidth = 800, int cHeight = 600);
void PlotHitDistances1D(vector<vector<vector<pair<int,int>>>> hitDistances, string folderPath = "", string Title = "", int cWidth = 800, int cHeight = 600);
void PlotHitDistances2D(vector<vector<pair<int,int>>> hitDistances, string filePath = "", string Title = "", int cWidth = 800, int cHeight = 800);
void PlotHitDistances2D(vector<vector<vector<pair<int,int>>>> hitDistances, string folderPath = "", string Title = "", int cWidth = 800, int cHeight = 800);
void PlotRMSHitDistances(vector<vector<pair<int,int>>> hitDistances, string filePath = "", string Title = "", int cWidth = 800, int cHeight = 600);
void PlotFloodMap(TH2F* FloodMap, string filePath = "", pair<int,int> canvasSize = {CANVAS_WIDTH, CANVAS_WIDTH});
void PlotFloodMap(const vector<FloodMapPoint3D>& FloodMap3DPoints, float moduleWidth, float binWidth, string filePath = "", string Title = "", int cWidth = CANVAS_WIDTH, int cHeight = CANVAS_WIDTH);
void Plot3DFloodMap(const vector<FloodMapPoint3D>& FloodMap, string filePath = "", string Title = "", int cWidth = CANVAS_WIDTH, int cHeight = CANVAS_WIDTH);
void PlotWDistributions(vector<TH1F*> WDistributions, string folderPath = "", int cWidth = CANVAS_WIDTH, int cHeight = CANVAS_HEIGHT);
void PlotTrueDOIvsW_1D(vector<vector<DOIBin>> DOIPixelBins, string folderPath, string hTitles = "", int cWidth = CANVAS_WIDTH, int cHeight = CANVAS_HEIGHT);
void PlotTrueDOIvsW_2D(vector<vector<vector<float>>> DOIData, string folderPath = "", int minEntries = 1000, int cWidth = CANVAS_WIDTH, int cHeight = CANVAS_HEIGHT);
void PlotDOIFunction(vector<vector<DOIBin>> DOIPixelBins, vector<pair<float,float>> DOIFunctionParameters, string folderPath = "", int cWidth = CANVAS_WIDTH, int cHeight = CANVAS_HEIGHT);
void PlotDOIResolutions(vector<DOIRes> DOIResolutions, string folderPath = "", int cWidth = CANVAS_WIDTH, int cHeight = CANVAS_HEIGHT);
void PlotDOIResPosition(vector<DOIRes> DOIResolutions, vector<pair<int, int>> sipm_map, string filePath = "", string Title = "", int cWidth = CANVAS_WIDTH, int cHeight = CANVAS_WIDTH);
void PlotDOIResVSCounts(vector<DOIRes> DOIResolutions, string filePath = "", string Title = "", int cWidth = CANVAS_WIDTH, int cHeight = CANVAS_HEIGHT);
void PlotDOIResVSER(vector<DOIRes> DOIResolutions, vector<EnergyPeak> EnergyPeaks, string filePath = "", string Title = "", int cWidth = CANVAS_WIDTH, int cHeight = CANVAS_HEIGHT);
void PlotDOIResBins(vector<vector<pair<float,DOIRes>>> DOIResBins, string folderPath = "", string Title = "", int cWidth = CANVAS_WIDTH, int cHeight = CANVAS_HEIGHT);
void Plot1DisDOIResolutions(vector<DOIRes> DOIResolutions, string filePath = "", string Title = "", int cWidth = CANVAS_WIDTH, int cHeight = CANVAS_HEIGHT);
void PlotDOIResVSGradient(vector<DOIRes> DOIResolutions, vector<pair<float,float>> DOIFunctionParameters, string filePath = "", string Title = "", int cWidth = CANVAS_WIDTH, int cHeight = CANVAS_HEIGHT);

// Utility
vector<double> fitGaus(TH1F* hist, double fitWidth);
void drawGaus(vector<double> gausParams, pair<double,double> drawLimits);
void MoveZBar(TH2F* hist, float x1, float x2);
void ChangeTitleSize(TCanvas* canvas, double size);
void FormatPlot1D(TCanvas* canvas, TH1F* hist, double aSize = AXIS_TITLE_SIZE, double tSize = TITLE_SIZE, double leftMargin = LEFT_MARGIN);
void FormatPlot2D(TCanvas* canvas, TH2F* hist, double aSize = AXIS_TITLE_SIZE, double tSize = TITLE_SIZE, double leftMargin = LEFT_MARGIN);
void PlotLegend(vector<pair<string,string>> legItems);