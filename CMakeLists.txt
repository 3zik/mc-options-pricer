cmake_minimum_required(VERSION 3.25)  # 3.25: FetchContent SYSTEM
project(mc_options_pricer VERSION 0.1.0 LANGUAGES CXX)

if(NOT CMAKE_SIZEOF_VOID_P EQUAL 8)
  message(FATAL_ERROR
    "mc-options-pricer needs a 64-bit target (CMAKE_SIZEOF_VOID_P = ${CMAKE_SIZEOF_VOID_P}). "
    "On Windows, configure from an x64 developer environment (Hostx64/x64), not x86.")
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(MCP_BUILD_CLI "Build the mcp_cli executable" ON)
option(MCP_BUILD_TESTS "Build the Catch2 test suite" ON)
option(MCP_BUILD_BENCH "Build the Google Benchmark suite" OFF)
option(MCP_BUILD_PYTHON "Build the pybind11 module" OFF)
option(MCP_WARNINGS_AS_ERRORS "Treat compiler warnings as errors (CI turns this on)" OFF)

find_package(Threads REQUIRED)
include(FetchContent)

# --- library ------------------------------------------------------------------
# Header-only for now.
add_library(mcp INTERFACE)
add_library(mcp::mcp ALIAS mcp)
target_include_directories(mcp INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(mcp INTERFACE cxx_std_20)
target_link_libraries(mcp INTERFACE Threads::Threads)

# Floating-point flags are part of the reproducibility contract, so they are
# usage requirements of mcp: every translation unit that instantiates the
# engine gets them. See DESIGN.md "Floating-point flags".
#  - never fast-math (it lets the compiler reorder sums);
#  - no FMA contraction, so a*b+c rounds the same way in every loop.
if(MSVC)
  target_compile_options(mcp INTERFACE /fp:precise)
else()
  target_compile_options(mcp INTERFACE -ffp-contract=off)
endif()

# Warnings apply to this project's own targets only, never to consumers of
# mcp or to third-party code.
add_library(mcp_warnings INTERFACE)
if(MSVC)
  target_compile_options(mcp_warnings INTERFACE /W4 /permissive-
                         $<$<BOOL:${MCP_WARNINGS_AS_ERRORS}>:/WX>)
else()
  target_compile_options(mcp_warnings INTERFACE -Wall -Wextra -Wpedantic -Wconversion
                         $<$<BOOL:${MCP_WARNINGS_AS_ERRORS}>:-Werror>)
endif()

# --- cli ----------------------------------------------------------------------
if(MCP_BUILD_CLI)
  add_executable(mcp_cli apps/mcp_cli.cpp)
  target_link_libraries(mcp_cli PRIVATE mcp mcp_warnings)
  # Prints the tables in docs/results/tier1.md.
  add_executable(tier1_study apps/tier1_study.cpp)
  target_link_libraries(tier1_study PRIVATE mcp mcp_warnings)
  # Prints the tables in docs/results/heston.md and writes heston_smile.csv.
  add_executable(heston_study apps/heston_study.cpp)
  target_link_libraries(heston_study PRIVATE mcp mcp_warnings)
  # Prints the tables in docs/results/hedging.md and writes hedging_pnl.csv.
  add_executable(hedging_study apps/hedging_study.cpp)
  target_link_libraries(hedging_study PRIVATE mcp mcp_warnings)
endif()

# --- tests --------------------------------------------------------------------
if(MCP_BUILD_TESTS)
  FetchContent_Declare(Catch2
    URL https://github.com/catchorg/Catch2/archive/refs/tags/v3.7.1.tar.gz
    URL_HASH SHA256=c991b247a1a0d7bb9c39aa35faf0fe9e19764213f28ffba3109388e62ee0269c
    SYSTEM)
  FetchContent_MakeAvailable(Catch2)
  list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)
  include(CTest)
  include(Catch)

  add_executable(mcp_tests
    tests/test_philox.cpp
    tests/test_normal.cpp
    tests/test_black_scholes.cpp
    tests/test_engine.cpp
    tests/test_reproducibility.cpp
    tests/test_regression.cpp
    tests/test_variance_reduction.cpp
    tests/test_greeks.cpp
    tests/test_implied_vol.cpp
    tests/test_path_dependent.cpp
    tests/test_heston.cpp
    tests/test_hedging.cpp)
  target_link_libraries(mcp_tests PRIVATE mcp mcp_warnings Catch2::Catch2WithMain)
  # One CTest test per TEST_CASE. Test cases tagged [slow] get the CTest label
  # `slow`, so `ctest -LE slow` is the quick run. (Catch2 3.7.1's discovery has
  # no ADD_TAGS_AS_LABELS, hence two disjoint discovery passes.) PRE_TEST:
  # list tests when ctest runs, not as a post-build step.
  catch_discover_tests(mcp_tests TEST_SPEC "~[slow]" DISCOVERY_MODE PRE_TEST)
  catch_discover_tests(mcp_tests TEST_SPEC "[slow]" DISCOVERY_MODE PRE_TEST
                       PROPERTIES LABELS slow)
endif()

# --- benchmarks ---------------------------------------------------------------
if(MCP_BUILD_BENCH)
  set(BENCHMARK_ENABLE_TESTING OFF CACHE BOOL "" FORCE)
  set(BENCHMARK_ENABLE_GTEST_TESTS OFF CACHE BOOL "" FORCE)
  set(BENCHMARK_ENABLE_INSTALL OFF CACHE BOOL "" FORCE)
  set(BENCHMARK_ENABLE_WERROR OFF CACHE BOOL "" FORCE)
  FetchContent_Declare(benchmark
    URL https://github.com/google/benchmark/archive/refs/tags/v1.9.1.tar.gz
    URL_HASH SHA256=32131c08ee31eeff2c8968d7e874f3cb648034377dfc32a4c377fa8796d84981
    SYSTEM)
  FetchContent_MakeAvailable(benchmark)

  # Benchmark suite; results are written to stdout (see bench/).
  add_executable(mcp_bench
    bench/bench_price.cpp
    bench/bench_dispatch.cpp
    bench/bench_layout.cpp
    bench/bench_scaling.cpp
    bench/bench_rng.cpp
    bench/bench_reduction.cpp
    bench/bench_hotpath.cpp)
  target_link_libraries(mcp_bench PRIVATE mcp mcp_warnings benchmark::benchmark_main)
endif()

# --- python -------------------------------------------------------------------
if(MCP_BUILD_PYTHON)
  # Planned: python/CMakeLists.txt (pybind11 via FetchContent).
  if(NOT EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/python/CMakeLists.txt)
    message(FATAL_ERROR "MCP_BUILD_PYTHON=ON but python/ does not exist yet (the bindings are planned).")
  endif()
  add_subdirectory(python)
endif()
