#pragma once

// Imports
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <iomanip>

using namespace std;

// CSV
vector<vector<string>> ReadCSV(const string filePath);
void WriteCSV(vector<vector<string>> &data, const string filePath);

// Data Formatting
vector<vector<string>> DoubleDataToString(vector<vector<double>> &data);
vector<vector<double>> StringDataToDouble(vector<vector<string>> &sdata);