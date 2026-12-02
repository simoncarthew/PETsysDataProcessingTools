#include "GroupIterator.h"

// Constructor
GroupIterator::GroupIterator(const char* filename) : eofReached(false){
    // Open the data file
    file = fopen(filename, "rb");
    
    // Throw an error if file cant be opened
    if (!file)
        throw std::runtime_error(std::string("Cannot open file: ") + filename);
}

// Deconstructor
GroupIterator::~GroupIterator() {
    if (file) fclose(file);
}

bool GroupIterator::next(Group &group) {
    // Return false if end of file
    if (!file || eofReached) return false;

    // Read in the number of singles
    size_t read = fread(&group.n, sizeof(uint8_t), 1, file);
    if (read != 1) { eofReached = true; return false; }
    
    // Read in the singles
    group.singles.resize(group.n);
    fread(group.singles.data(), sizeof(Single), group.n, file);

    // Return true if successful
    return true;
}

// Reset iterator to beginning
void GroupIterator::reset() {
    if (!file) return;
    std::rewind(file);
    eofReached = false;
}