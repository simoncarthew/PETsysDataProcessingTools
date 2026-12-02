#include "Files.h"

vector<vector<string>> ReadCSV(const string filePath){
    // Initialize
    ifstream file(filePath);
    vector<vector<string>> data;
    string line;

    // Read Data
    while (getline(file,line)){
        stringstream ss(line);
        string cell;
        vector<string> row;
        while(getline(ss, cell, ',')){ row.push_back(cell);}
        data.push_back(row);
    }

    return data;
}

void WriteCSV(vector<vector<string>> &data, string filePath) {
    //Initialize
    ofstream file(filePath);
    file << setprecision(17);
    file << scientific;

    // Write Data
    for (vector<string> &row : data){
        for (int i = 0; i < row.size(); i++) {
            file << row[i];
            if (i != row.size() - 1) file << ",";
        }
        file << "\n";
    }
}

// Convert Double data to String Data
vector<vector<string>> DoubleDataToString(vector<vector<double>> &data){
    // Create String data
    vector<vector<string>> sdata;
    sdata.reserve(data.size());

    ostringstream oss;
    oss << setprecision(17) << scientific;

    // Fill String data
    for (const auto &row : data) {
        vector<string> srow;
        for (double cell : row) {
            oss.str("");
            oss.clear();
            oss << std::setprecision(17) << cell;
            srow.push_back(oss.str());
        }
        sdata.push_back(std::move(srow));
    }

    return sdata;
}

// Convert String data to Double data
vector<vector<double>> StringDataToDouble(vector<vector<string>> &sdata){

    // Create Double data
    vector<vector<double>> data;
    sdata.reserve(sdata.size());

    // Fill String data
    for (vector<string> srow: sdata){
        vector<double> row;
        for (string cell : srow) {
            row.push_back(stod(cell));
        }
        data.push_back(row);
    }

    return data;
}