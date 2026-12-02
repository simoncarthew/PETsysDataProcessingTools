#pragma once

#include <utility>
#include <array>
#include <algorithm>
#include <cmath> 
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>

#include "Iterators/CoincidenceIterator.h"

using namespace std;

// Constants
constexpr std::array<int, 8> rows{2, 8, 12, 14, 21, 23, 25, 26};
constexpr std::array<int, 8> cols{4, 11, 13, 16, 17, 27, 30, 32};
constexpr int PixPerModule = 64;

// Normal Pixel Indexing
int ChannelToPixel(int channel_id, int module_id);
int ChannelToPixel2Mod(int channel_id);

// Multiplex Pixel Indexing
std::pair<int,int> GetRCIndex(int mod_id1, int mod_id2);
int ChannelToPixelMultiplex(int channel_id1, int channel_id2, int module_id);
int ChannelToPixelMultiplex2Mod(int channel_id1, int channel_id2);

// Coincidence Pair Indexing
int GetPixelPairID(int pixID1, int pixID2);
void GetPixelIDs(int pairID, int& pixID1, int& pixID2);