#pragma once

#include <vector>
#include <cstdint>

// Single Hit
struct Single {
    long long time; // time of detection
    float e;        // energy of the hit
    int id;         // absolute channel ID
} __attribute__((__packed__));

// Group
struct Group {
    uint8_t n;
    std::vector<Single> singles;  // vector of singles in the group
};

// Coincidence Header
struct CoincidenceHeader {
    uint8_t n2; // number of hits in the second group
    uint8_t n1; // number of hits in the first group
} __attribute__((__packed__));

// Coincidence
struct Coincidence {
    CoincidenceHeader header;
    std::vector<Single> coinc1;  // first group of singles
    std::vector<Single> coinc2;  // second group of singles
};
