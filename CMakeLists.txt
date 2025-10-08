cmake_minimum_required(VERSION 3.15)
project(ribbit VERSION 1.0.0 LANGUAGES CXX)

# Set C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Add compiler warnings
if(MSVC)
    add_compile_options(/W4)
else()
    add_compile_options(-Wall -Wextra -Wpedantic)
endif()

# Create the main executable
add_executable(ribbit ribbit-main.cpp)

# Link math library (needed on Unix systems)
if(UNIX AND NOT APPLE)
    target_link_libraries(ribbit PRIVATE m)
endif()

# Make sure the headers are found
target_include_directories(ribbit PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

# Optional: Set output directory
set_target_properties(ribbit PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)

# Print build information
message(STATUS "Project: ${PROJECT_NAME}")
message(STATUS "Version: ${PROJECT_VERSION}")
message(STATUS "C++ Standard: ${CMAKE_CXX_STANDARD}")

