cmake_minimum_required(VERSION 3.20)
project(MY-Lineage VERSION 0.2.4 LANGUAGES CXX)
set(MY_PROGRAM_NAME "🧬${PROJECT_NAME}")
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
include(CTest)
option(MY_SANITIZE "Debug with address and undefined behavior sanitizers" OFF)
option(MY_POPCNT "Use x86 POPCNT instructions in the site scorer" OFF)
option(MY_STATIC_HTS "Link libhts.a (zlib, libdeflate, bzip2, lzma and plugins)" OFF)
option(MY_COMPARE_QUEUE "Build additional pre-optimization controls for developers" OFF)
set(HTS_ROOT "" CACHE PATH "Optional HTSlib prefix")
if(MY_SANITIZE)
  add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer -fno-pie)
  add_link_options(-fsanitize=address,undefined -no-pie)
endif()
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  add_compile_options("-ffile-prefix-map=${CMAKE_SOURCE_DIR}=.")
endif()
find_package(Threads REQUIRED)
find_package(ZLIB REQUIRED)
find_package(OpenSSL REQUIRED COMPONENTS Crypto)
find_path(BOOST_HEADERS boost/version.hpp REQUIRED)
find_path(HTS_HEADERS htslib/hts.h HINTS "${HTS_ROOT}/include" "$ENV{CONDA_PREFIX}/include" REQUIRED)
if(MY_STATIC_HTS)
  find_library(HTS_ARCHIVE libhts.a HINTS "${HTS_ROOT}/lib" "$ENV{CONDA_PREFIX}/lib" REQUIRED)
  set(HTS_LIB "${HTS_ARCHIVE}" bz2 lzma deflate ${CMAKE_DL_LIBS})
else()
  find_library(HTS_SHARED hts HINTS "${HTS_ROOT}/lib" "$ENV{CONDA_PREFIX}/lib" REQUIRED)
  set(HTS_LIB "${HTS_SHARED}")
endif()
message(STATUS "HTSlib: ${HTS_HEADERS} ${HTS_LIB}")
message(STATUS "Boost headers: ${BOOST_HEADERS}")
# Isolate the chosen HTSlib headers from other headers in a custom prefix.
file(MAKE_DIRECTORY "${CMAKE_BINARY_DIR}/hts-include")
file(CREATE_LINK "${HTS_HEADERS}/htslib" "${CMAKE_BINARY_DIR}/hts-include/htslib" SYMBOLIC)
set(ABSL_BUILD_TESTING OFF CACHE BOOL "" FORCE)
set(ABSL_ENABLE_INSTALL OFF CACHE BOOL "" FORCE)
set(ABSL_USE_EXTERNAL_GOOGLETEST OFF CACHE BOOL "" FORCE)
set(ABSL_USE_GOOGLETEST_HEAD OFF CACHE BOOL "" FORCE)
set(FETCHCONTENT_FULLY_DISCONNECTED ON)
# The installation ships no private Abseil DSOs. Do not inherit a parent's
# BUILD_SHARED_LIBS setting for the bundled implementation.
function(add_bundled_delphy)
  set(BUILD_SHARED_LIBS OFF)
  add_subdirectory(third_party/delphy-mp EXCLUDE_FROM_ALL)
endfunction()
add_bundled_delphy()
target_include_directories(delphy_topology SYSTEM PUBLIC "${BOOST_HEADERS}")
set(DELPHY_DIR "${PROJECT_SOURCE_DIR}/third_party/delphy-mp")

add_library(my_lineage_core STATIC
  src/tree.cpp src/constraint.cpp src/score.cpp src/input.cpp src/nni.cpp
  src/regional_graft.cpp src/refinement.cpp src/conflicts.cpp src/carriers.cpp
  src/neighborhood.cpp src/bounded.cpp src/panel.cpp src/regions.cpp
  src/sensitivity.cpp src/diagnostics.cpp src/evidence.cpp src/collapse.cpp src/delphy.cpp
  src/extend.cpp src/spr.cpp src/tbr.cpp src/addition.cpp src/output.cpp src/ui.cpp)
target_include_directories(my_lineage_core PUBLIC include)
target_include_directories(my_lineage_core SYSTEM
  PUBLIC "${CMAKE_BINARY_DIR}/hts-include"
  PRIVATE third_party/json "${DELPHY_DIR}/upstream" "${DELPHY_DIR}/abseil-cpp")
target_link_libraries(my_lineage_core PUBLIC ${HTS_LIB} ZLIB::ZLIB OpenSSL::Crypto Threads::Threads
                      PRIVATE delphy_topology)
target_compile_options(my_lineage_core PRIVATE -Wall -Wextra -Wpedantic)
target_compile_definitions(my_lineage_core PUBLIC MY_VERSION="${PROJECT_VERSION}" MY_PROGRAM_NAME="${MY_PROGRAM_NAME}")
if(MY_POPCNT)
  set_source_files_properties(src/score.cpp src/regional_graft.cpp src/bounded.cpp PROPERTIES COMPILE_OPTIONS "-mpopcnt")
endif()

add_executable(my-lineage src/main.cpp)
set_target_properties(my-lineage PROPERTIES OUTPUT_NAME "${MY_PROGRAM_NAME}")
target_link_libraries(my-lineage PRIVATE my_lineage_core)
if(NOT MY_STATIC_HTS)
  set_target_properties(my-lineage PROPERTIES INSTALL_RPATH_USE_LINK_PATH TRUE)
endif()
install(TARGETS my-lineage RUNTIME DESTINATION bin)
# Do not install unrelated local files alongside the published documentation.
set(RELEASE_FILES "${PROJECT_SOURCE_DIR}/tools/release-files.txt")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${RELEASE_FILES}")
foreach(section docs licenses)
  file(STRINGS "${RELEASE_FILES}" published REGEX "^${section}/")
  install(FILES ${published} DESTINATION share/my-lineage/${section})
endforeach()
install(FILES README.md DESTINATION share/my-lineage)
set(FIXTURES "${PROJECT_SOURCE_DIR}/MY-Lineage-handoff/tests")
install(FILES "${FIXTURES}/tiny/paired.fa" "${FIXTURES}/tiny/paired.vcf"
  "${FIXTURES}/tiny/quartet.nwk" DESTINATION share/my-lineage/examples)

if(BUILD_TESTING)
  foreach(name check_quartets verify_topology)
    add_executable(${name} "${FIXTURES}/reference/${name}.cpp")
  endforeach()
  add_test(NAME oracle_625 COMMAND check_quartets "${FIXTURES}/tiny/quartets-625.tsv")
  add_test(NAME oracle_projection COMMAND verify_topology --ids "${FIXTURES}/tiny/six.ids"
    --backbone "${FIXTURES}/tiny/quartet.nwk" --primary "${FIXTURES}/tiny/chain.nwk"
    --collapsed "${FIXTURES}/tiny/keep-one.nwk" --mode exact)

  foreach(name evidence_test input_test nni_test delphy_test placement_test spr_test pipeline_test regional_graft_test selection_test neighborhood_test)
    add_executable(${name} tests/${name}.cpp)
    target_link_libraries(${name} PRIVATE my_lineage_core)
    add_test(NAME ${name} COMMAND ${name} "${FIXTURES}" "${CMAKE_CURRENT_BINARY_DIR}/test-${name}")
  endforeach()

  add_executable(search_benchmark EXCLUDE_FROM_ALL tests/search_benchmark.cpp)
  target_link_libraries(search_benchmark PRIVATE my_lineage_core)
  add_executable(insertion_benchmark EXCLUDE_FROM_ALL tests/insertion_benchmark.cpp)
  target_link_libraries(insertion_benchmark PRIVATE my_lineage_core)

  # These programs run independently of my_lineage_core.
  add_executable(cli_test tests/cli_test.cpp)
  target_compile_definitions(cli_test PRIVATE EXPECTED_VERSION="${PROJECT_VERSION}")
  add_executable(output_oracle tests/output_oracle.cpp)
  add_executable(audit_test tests/audit_test.cpp)
  add_executable(adaptive_oracle tests/adaptive_oracle.cpp)
  add_test(NAME adaptive_oracle COMMAND adaptive_oracle $<TARGET_FILE:my-lineage>
    "${FIXTURES}" "${CMAKE_CURRENT_BINARY_DIR}/test-adaptive-oracle")
  add_executable(audit_score tools/audit_score.cpp)
  add_executable(audit_vcf tools/audit_vcf.cpp)
  target_link_libraries(audit_vcf PRIVATE Threads::Threads)
  add_test(NAME audit_vcf_test COMMAND "${CMAKE_COMMAND}" -DAPP=$<TARGET_FILE:my-lineage>
    -DAUDIT=$<TARGET_FILE:audit_vcf> "-DSCRATCH=${CMAKE_CURRENT_BINARY_DIR}"
    -P "${PROJECT_SOURCE_DIR}/tests/audit_vcf.cmake")
  add_executable(contract tools/contract.cpp)
  add_executable(benchmark tools/benchmark.cpp)
  add_executable(package_check tools/package_check.cpp)
  target_compile_definitions(package_check PRIVATE MY_PROGRAM_NAME="${MY_PROGRAM_NAME}" MY_VERSION="${PROJECT_VERSION}")
  target_link_libraries(package_check PRIVATE OpenSSL::Crypto)
  # A real executable fixture with a predictable --version and no local
  # paths in debug or sanitizer metadata. The checker and tests stay instrumented.
  add_executable(package_probe tests/package_test.cpp)
  target_compile_definitions(package_probe PRIVATE PACKAGE_PROBE MY_PROGRAM_NAME="${MY_PROGRAM_NAME}" MY_VERSION="${PROJECT_VERSION}")
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(package_probe PRIVATE -g0 -fno-sanitize=all)
    target_link_options(package_probe PRIVATE -fno-sanitize=all)
  endif()
  add_executable(package_test tests/package_test.cpp)
  add_test(NAME package_test COMMAND package_test $<TARGET_FILE:package_check>
    "${PROJECT_SOURCE_DIR}" "${CMAKE_CURRENT_BINARY_DIR}" $<TARGET_FILE:package_probe>)
  add_executable(ui_test tests/ui_test.cpp)
  target_include_directories(ui_test PRIVATE src)
  target_link_libraries(ui_test PRIVATE my_lineage_core util)
  add_test(NAME ui_test COMMAND ui_test $<TARGET_FILE:my-lineage> "${FIXTURES}"
    "${CMAKE_CURRENT_BINARY_DIR}/test-ui")
  set_tests_properties(ui_test PROPERTIES TIMEOUT 90)
  foreach(name cli_test output_oracle audit_test audit_score audit_vcf contract benchmark adaptive_oracle)
    target_include_directories(${name} PRIVATE third_party/json)
    target_link_libraries(${name} PRIVATE ZLIB::ZLIB)
    if(MY_POPCNT)
      target_compile_options(${name} PRIVATE -mpopcnt)
    endif()
  endforeach()
  target_link_libraries(benchmark PRIVATE OpenSSL::Crypto)
  add_test(NAME cli_test COMMAND cli_test $<TARGET_FILE:my-lineage> $<TARGET_FILE:verify_topology>
    "${FIXTURES}" "${CMAKE_CURRENT_BINARY_DIR}/test-cli")
  add_test(NAME output_oracle COMMAND output_oracle $<TARGET_FILE:my-lineage>
    "${CMAKE_CURRENT_BINARY_DIR}/test-output-oracle")
  add_test(NAME audit_quartet COMMAND audit_score "${FIXTURES}/tiny/conflict.fa" "${FIXTURES}/tiny/quartet.nwk")
  add_test(NAME audit_test COMMAND audit_test "${FIXTURES}" "${CMAKE_CURRENT_BINARY_DIR}/test-audit")

  if(MY_COMPARE_QUEUE)
    find_program(PATCH_BIN patch REQUIRED)
    add_custom_command(OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/before.cpp"
      COMMAND "${PATCH_BIN}" --silent -o "${CMAKE_CURRENT_BINARY_DIR}/before.cpp"
        "${DELPHY_DIR}/upstream/utree.cpp" "${PROJECT_SOURCE_DIR}/tools/reference-queue.patch"
      DEPENDS "${DELPHY_DIR}/upstream/utree.cpp" tools/reference-queue.patch VERBATIM)
    add_library(old_queue OBJECT "${CMAKE_CURRENT_BINARY_DIR}/before.cpp")
    target_link_libraries(old_queue PRIVATE delphy_topology)
    add_executable(before_queue src/main.cpp $<TARGET_OBJECTS:old_queue>)
    target_link_libraries(before_queue PRIVATE my_lineage_core)
    add_executable(trace_current tests/queue_trace.cpp)
    add_executable(trace_before tests/queue_trace.cpp $<TARGET_OBJECTS:old_queue>)
    foreach(name trace_current trace_before)
      target_include_directories(${name} PRIVATE src)
      target_link_libraries(${name} PRIVATE my_lineage_core delphy_topology)
    endforeach()
  endif()
endif()
