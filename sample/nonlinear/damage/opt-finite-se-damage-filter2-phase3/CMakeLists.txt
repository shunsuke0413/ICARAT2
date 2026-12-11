cmake_minimum_required(VERSION 3.22)
project(sample)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
find_package(icarat REQUIRED PATHS "${CMAKE_CURRENT_LIST_DIR}/../../../../lib/ICARAT/lib/${CACHE_COMPILER}/${CACHE_TYPE}")
get_filename_component(BIN_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
# dont change above

##### add source file(s) #####
set(SOURCES opt_finite_strain.cpp fdm.cpp opt_se_sensitivity.cpp neo_hooke_damage.cpp)
##############################

# dont change below
add_executable(${BIN_NAME}.out ${SOURCES})
target_compile_features(${BIN_NAME}.out PRIVATE cxx_std_17)
target_link_libraries(${BIN_NAME}.out icarat::icarat)
