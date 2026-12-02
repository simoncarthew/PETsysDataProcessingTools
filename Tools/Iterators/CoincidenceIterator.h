#pragma once

#include <vector>
#include <cstdio>
#include <cstdint>
#include <stdexcept>
#include "../DataStructs.h"
#include <iostream>

struct ScanStep{
    long long begin;
    long long end;
    float step1;
    float step2;
};

class CoincidenceIterator {

private:
    // Iterator Variables
    FILE* file;
    bool eofReached;

    // Paramter Scan Variables
    std::vector<ScanStep> scanSteps;
    size_t currentStepIndex;
    float currentStep1;
    float currentStep2;

public:
    // Constructor
    CoincidenceIterator(const char* filename, const char* indexFile = nullptr);

    // Desctructor
    ~CoincidenceIterator();

    // Read the next coincidence
    bool next(Coincidence &coinc);

    // Reset iterator to beginning of file
    void reset();

    // Check if a Parameter bound ha been reached
    void CheckParamStep(long long file_position);

    // Gets
    ScanStep GetCurrentScanStep();
    size_t GetCurrentStepIndex();
    std::vector<ScanStep> GetScanSteps();
};
