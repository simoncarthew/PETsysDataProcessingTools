#include "Indexing.h"

int ChannelToPixel(int channel_id, int module_id){
    return module_id * PixPerModule + channel_id % PixPerModule;
}

int ChannelToPixel2Mod(int channel_id){
    // Get module ID
    int module_id;
    if (channel_id <=128) {module_id = 0;} else {module_id = 1;}

    return module_id * PixPerModule + channel_id % PixPerModule;
}

std::pair<int,int> GetRCIndex(int mod_id1, int mod_id2){

    // Get the row index
    int row_index = -1;
    std::array<int, 8>::const_iterator it = std::find(rows.begin(), rows.end(), mod_id1);
    if (it != rows.end()) {
        row_index = std::distance(rows.begin(), it);
    }else{
        it = std::find(rows.begin(), rows.end(), mod_id2);
        if (it != rows.end()) {
            row_index = std::distance(rows.begin(), it);
        }
    }

    // Get the col index
    int col_index = -1;
    it = std::find(cols.begin(), cols.end(), mod_id1);
    if (it != cols.end()) {
        col_index = std::distance(cols.begin(), it);
    }else{
        it = std::find(cols.begin(), cols.end(), mod_id2);
        if (it != cols.end()) {
            col_index = std::distance(cols.begin(), it);
        }
    }

    return {row_index, col_index};
}

int ChannelToPixelMultiplex(int channel_id1, int channel_id2, int module_id){

    // Get Modulated channel IDs
    int mod_id1 = channel_id1 % PixPerModule;
    int mod_id2 = channel_id2 % PixPerModule;

    // Get the Row and column index
    std::pair<int,int> rc_indexs = GetRCIndex(mod_id1,mod_id2);

    // Check that it is a vliad pair of channels
    if (rc_indexs.first == -1 || rc_indexs.second == -1) return -1;

    // Calculate Pixel ID
    int rc_size = (int)(std::sqrt(PixPerModule));
    int pixID = rc_indexs.first * rc_size + rc_indexs.second;
    pixID += module_id * PixPerModule;

    return pixID;
}

int ChannelToPixelMultiplex2Mod(int channel_id1, int channel_id2){

    // Get Modulated channel IDs
    int mod_id1 = channel_id1 % PixPerModule;
    int mod_id2 = channel_id2 % PixPerModule;

    // Get the Row and column index
    std::pair<int,int> rc_indexs = GetRCIndex(mod_id1,mod_id2);

    // Check that it is a vliad pair of channels
    if (rc_indexs.first == -1 || rc_indexs.second == -1) return -1;

    // Calculate Pixel ID
    int rc_size = (int)(std::sqrt(PixPerModule));
    int pixID = rc_indexs.first * rc_size + rc_indexs.second;

    // Get module ID
    int module_id;
    if (channel_id1 >=64) {module_id = 0;} else{module_id = 1;}

    // Add Module ID
    pixID += module_id * PixPerModule;

    return pixID;
}

// Get Pixel Pixel ID
int GetPixelPairID(int pixID1, int pixID2){
    return (pixID1 * PixPerModule) + (pixID2 % PixPerModule);
}

void GetPixelIDs(int pairID, int& pixID1, int& pixID2) {
    pixID1 = pairID / PixPerModule;
    pixID2 = pairID % PixPerModule;
}