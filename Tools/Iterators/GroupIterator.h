#pragma once

#include <vector>
#include <cstdio>
#include <cstdint>
#include <stdexcept>
#include "../DataStructs.h"

class GroupIterator {

private:
    FILE* file;
    bool eofReached;

public:
    // Constructor
    GroupIterator(const char* filename);

    // Desctructor
    ~GroupIterator();

    // Read the next group
    bool next(Group &group);

    // Reset iterator to beginning of file
    void reset();

};
