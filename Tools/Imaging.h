#pragma once

#include <utility>
#include <array>
#include <algorithm>
#include <cmath> 
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>

#include "Indexing.h"
#include "Position.h"
#include "Iterators/CoincidenceIterator.h"
#include "Energy.h"

#include <TH1F.h>
#include <TPolyLine3D.h>
#include <TH3F.h>
#include "TLine.h"
#include "TColor.h"
#include <TH2F.h>
#include <TBox.h>
#include <TLegend.h>

using namespace std;

// Structures
struct LOR{
    Position p1;
    Position p2;
    float s;
    float theta;
    int pairID;
};

// Computing
float ComputS(Position Pos1, Position Pos2, Position Center = {0, 0, 0});
float ComputeTheta(Position Pos1, Position Pos2);

// Loading
vector<LOR> GetLORs(char filePath[1024], vector<Position> Mod1Pos, vector<Position> Mod2Pos, vector<EnergyPeak> EnergyWindows = {});

// Save LORs
void SaveListMode(vector<LOR> LORs, string filePath = "");

// Drawing
void Plot3DLORs(vector<LOR> LORs, string filePath = "");
void Plot2DLORs(vector<LOR> LORs, string filePath = "", float radius = 54.7, float sipmPitch = 3.2, float pixelLength = 15.0, int arraySize = 8);
void PlotTheta(vector<LOR> LORs, string filePath = "", int cWidth = 900, int cHeight = 600);
void PlotS(vector<LOR> LORs, string filePath = "", int cWidth = 900, int cHeight = 600);
void PlotSinogram(const std::vector<LOR>& LORs, string filePath);