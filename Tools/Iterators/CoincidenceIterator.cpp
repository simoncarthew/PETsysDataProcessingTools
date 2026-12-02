#include "CoincidenceIterator.h"

// Constructor
CoincidenceIterator::CoincidenceIterator(const char* filename, const char* indexFile) : eofReached(false){
    // Open the data file
    file = fopen(filename, "rb");
    
    // Throw an error if file cant be opened
    if (!file)
        throw std::runtime_error(std::string("Cannot open file: ") + filename);

    // Read IndexFile
    if (indexFile != nullptr){

        // Open File
        FILE* idx = fopen(indexFile, "r");

        // Read Scan Steps
        ScanStep s;
        while (fscanf(idx,"%lld %lld %f %f", &s.begin,&s.end,&s.step1,&s.step2)==4)
        {
            scanSteps.push_back(s);
        }

        // Close File
        fclose(idx);

        // Set Current Steps
        if (!scanSteps.empty()) {
            currentStepIndex = 0;
            currentStep1 = scanSteps[0].step1;
            currentStep2 = scanSteps[0].step2;
        }
    }

}

// Deconstructor
CoincidenceIterator::~CoincidenceIterator() {
    if (file) fclose(file);
}

bool CoincidenceIterator::next(Coincidence &coinc) {
    // Return false if end of file
    if (!file || eofReached) return false;

    // Check if a Parameter bound has been reached
    long long file_position = ftell(file);
    CheckParamStep(file_position);

    // Read the header
    size_t read = fread(&coinc.header, sizeof(CoincidenceHeader), 1, file);
    if (read != 1) { eofReached = true; return false; }

    // Second group
    coinc.coinc2.resize(coinc.header.n2);
    fread(coinc.coinc2.data(), sizeof(Single), coinc.header.n2, file);

    // First group
    coinc.coinc1.resize(coinc.header.n1);
    fread(coinc.coinc1.data(), sizeof(Single), coinc.header.n1, file);

    // Return true if successful
    return true;
}

// Reset iterator to beginning
void CoincidenceIterator::reset() {
    if (!file) return;
    std::rewind(file);
    eofReached = false;
}

// Check if a new Parameter bound has been crossed
void CoincidenceIterator::CheckParamStep(long long file_position){

    // Check if Parameter scanning
    if (!scanSteps.empty() ) {
        while (currentStepIndex < scanSteps.size() && file_position > scanSteps[currentStepIndex].end) {
            
            // Increase Step index
            currentStepIndex++;

            // Chaneg Current Step Index
            if (currentStepIndex < scanSteps.size()) {
                currentStep1 = scanSteps[currentStepIndex].step1;
                currentStep2 = scanSteps[currentStepIndex].step2;
            }
        }
    }

}

// Gets
ScanStep CoincidenceIterator::GetCurrentScanStep(){return scanSteps[currentStepIndex];}
size_t CoincidenceIterator::GetCurrentStepIndex(){return currentStepIndex;}
std::vector<ScanStep> CoincidenceIterator::GetScanSteps(){return scanSteps;}