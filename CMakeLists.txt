cmake_minimum_required(VERSION 3.16)

project(PicoPET LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find ROOT Packages
find_package(ROOT REQUIRED COMPONENTS
    Core
    Hist
    Spectrum
    Graf
    Gpad
)

# Find OpenCV
find_package(OpenCV REQUIRED)

# Find Eigen3
find_package(Eigen3 3.3 REQUIRED NO_MODULE)

# Add Tools Library
add_library(Tools
    Tools/Iterators/CoincidenceIterator.cpp
    Tools/Iterators/GroupIterator.cpp
    Tools/DataStructs.h
    Tools/Energy.cpp
    Tools/Files.cpp
    Tools/Imaging.cpp
    Tools/Plotting.cpp
    Tools/Timing.cpp
    Tools/Indexing.cpp
    Tools/Position.cpp
)

# Set Include Directories
target_include_directories(Tools PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${OpenCV_INCLUDE_DIRS}
)

# Link Libraries to Tools
target_link_libraries(Tools PUBLIC
    ROOT::Graf3d
    ROOT::Core
    ROOT::Hist
    ROOT::Spectrum
    ROOT::Graf
    ROOT::Gpad
    Eigen3::Eigen
    ${OpenCV_LIBS}
)

# NoSourceChar Executeable
add_executable(NoSourceChar
    Experiments/NoSourceChar/NoSourceChar.cpp
)
set_target_properties(NoSourceChar PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY
    ${CMAKE_SOURCE_DIR}/Experiments/NoSourceChar
)
target_link_libraries(NoSourceChar PRIVATE Tools)

# DOIChar Executeable
add_executable(DOIChar
    Experiments/DOIChar/DOIChar.cpp
)
set_target_properties(DOIChar PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY
    ${CMAKE_SOURCE_DIR}/Experiments/DOIChar
)
target_link_libraries(DOIChar PRIVATE Tools)

# DOICharEnergyCalibration Executeable
add_executable(DOICharEnergyCalibration
    Experiments/DOICharEnergyCalibration/DOICharEnergyCalibration.cpp
)
set_target_properties(DOICharEnergyCalibration PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY
    ${CMAKE_SOURCE_DIR}/Experiments/DOICharEnergyCalibration
)
target_link_libraries(DOICharEnergyCalibration PRIVATE Tools)

# TimeOffSetCalibration Executeable
add_executable(TimeOffSetCalibration
    Experiments/TimeOffSetCalibration/TimeOffSetCalibration.cpp
)
set_target_properties(TimeOffSetCalibration PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY
    ${CMAKE_SOURCE_DIR}/Experiments/TimeOffSetCalibration
)
target_link_libraries(TimeOffSetCalibration PRIVATE Tools)

# DOIFunctionCalibration Executeable
add_executable(DOIFunctionCalibration
    Experiments/DOIFunctionCalibration/DOIFunctionCalibration.cpp
)
set_target_properties(DOIFunctionCalibration PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY
    ${CMAKE_SOURCE_DIR}/Experiments/DOIFunctionCalibration
)
target_link_libraries(DOIFunctionCalibration PRIVATE Tools)