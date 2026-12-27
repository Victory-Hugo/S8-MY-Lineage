cmake_minimum_required(VERSION 3.20)
project(delphy_mp LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(ABSL_PROPAGATE_CXX_STD ON)
set(ABSL_SRC "${CMAKE_CURRENT_SOURCE_DIR}/abseil-cpp" CACHE PATH "Delphy-patched Abseil")
add_subdirectory("${ABSL_SRC}" absl EXCLUDE_FROM_ALL)
add_library(delphy_topology STATIC upstream/io.cpp upstream/sequence_utils.cpp
            upstream/utree.cpp upstream/scratch_space.cpp)
target_include_directories(delphy_topology PUBLIC upstream)
target_link_libraries(delphy_topology PUBLIC absl::check absl::flat_hash_map
  absl::flat_hash_set absl::log_initialize absl::random_random
  absl::random_bit_gen_ref absl::str_format)
target_compile_options(delphy_topology PUBLIC -fno-strict-aliasing)
add_executable(delphy-mp main.cpp)
target_link_libraries(delphy-mp PRIVATE delphy_topology)
