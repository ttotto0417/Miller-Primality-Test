cmake_minimum_required(VERSION 3.20)
project(MillerPrimalityTest LANGUAGES C CXX)

if(MSVC)
    message(FATAL_ERROR
        "MSVC is not supported because it lacks native 128-bit integer support (unsigned __int128). "
        "Please build with a 64-bit GCC or Clang toolchain (on Windows, use MSYS2 UCRT64 or WSL).")
endif()

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(ENABLE_MARCH_NATIVE "Enable -march=native optimization" ON)
option(PORTABLE_RELEASE "Statically link libgcc/libstdc++ on MinGW for portable binaries" OFF)

# Locate GMP and GMPXX: try pkg-config first, with per-header/library fallbacks
# for environments without pkg-config or missing gmpxx.pc (e.g. some Ubuntu releases).
find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
    pkg_check_modules(PC_GMPXX QUIET gmpxx)
    pkg_check_modules(PC_GMP QUIET gmp)
endif()

set(_GMP_PREFIX_HINTS
    "C:/msys64/ucrt64"
    "C:/msys64/mingw64"
    "/opt/homebrew"
    "/usr/local"
    "/usr"
)
set(_GMP_INC_SUFFIXES include)
set(_GMP_LIB_SUFFIXES lib lib64)
if(CMAKE_LIBRARY_ARCHITECTURE)
    list(PREPEND _GMP_INC_SUFFIXES "include/${CMAKE_LIBRARY_ARCHITECTURE}")
    list(PREPEND _GMP_LIB_SUFFIXES "lib/${CMAKE_LIBRARY_ARCHITECTURE}")
endif()

find_path(GMP_INCLUDE_DIR
    NAMES gmp.h
    HINTS
        ${PC_GMP_INCLUDE_DIRS}
        ${PC_GMP_INCLUDEDIR}
        ${_GMP_PREFIX_HINTS}
    PATH_SUFFIXES ${_GMP_INC_SUFFIXES}
)
find_path(GMPXX_INCLUDE_DIR
    NAMES gmpxx.h
    HINTS
        ${PC_GMPXX_INCLUDE_DIRS}
        ${PC_GMPXX_INCLUDEDIR}
        ${PC_GMP_INCLUDE_DIRS}
        ${PC_GMP_INCLUDEDIR}
        ${_GMP_PREFIX_HINTS}
    PATH_SUFFIXES ${_GMP_INC_SUFFIXES}
)
find_library(GMP_LIBRARY
    NAMES gmp
    HINTS
        ${PC_GMP_LIBRARY_DIRS}
        ${PC_GMP_LIBDIR}
        ${_GMP_PREFIX_HINTS}
    PATH_SUFFIXES ${_GMP_LIB_SUFFIXES}
)
find_library(GMPXX_LIBRARY
    NAMES gmpxx
    HINTS
        ${PC_GMPXX_LIBRARY_DIRS}
        ${PC_GMPXX_LIBDIR}
        ${PC_GMP_LIBRARY_DIRS}
        ${PC_GMP_LIBDIR}
        ${_GMP_PREFIX_HINTS}
    PATH_SUFFIXES ${_GMP_LIB_SUFFIXES}
)

unset(_GMP_PREFIX_HINTS)
unset(_GMP_INC_SUFFIXES)
unset(_GMP_LIB_SUFFIXES)

if(NOT GMP_INCLUDE_DIR OR NOT GMPXX_INCLUDE_DIR OR NOT GMP_LIBRARY OR NOT GMPXX_LIBRARY)
    message(FATAL_ERROR
        "GMP / GMPXX not found. Install GMP with C++ bindings for your platform:\n"
        "  Linux (Debian/Ubuntu):  sudo apt install libgmp-dev\n"
        "  macOS (Homebrew):       brew install gmp\n"
        "  Windows (MSYS2 UCRT64): pacman -S mingw-w64-ucrt-x86_64-gmp")
endif()

message(STATUS "Found GMP headers:   ${GMP_INCLUDE_DIR}")
message(STATUS "Found GMPXX headers: ${GMPXX_INCLUDE_DIR}")
message(STATUS "Found GMP library:   ${GMP_LIBRARY}")
message(STATUS "Found GMPXX library: ${GMPXX_LIBRARY}")

# Dynamically linked LGPLv3 APR-CL library (David Cleaver's mpz_aprcl v1.2).
# Dynamic linking preserves MIT licensing of all project code under LGPLv3 Sec. 4(d)(1).
add_library(mpz_aprcl SHARED
    third_party/mpz_aprcl/mpz_aprcl.c
)
set_target_properties(mpz_aprcl PROPERTIES
    WINDOWS_EXPORT_ALL_SYMBOLS ON
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}"
    LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}"
    ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}"
)
target_include_directories(mpz_aprcl PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}/third_party/mpz_aprcl"
    "${GMP_INCLUDE_DIR}"
)
target_link_libraries(mpz_aprcl PUBLIC
    "${GMP_LIBRARY}"
)

if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(mpz_aprcl PRIVATE
        -Wall -Wextra -Wno-unused-but-set-variable
        $<$<CONFIG:Release>:-O3>
        $<$<CONFIG:Debug>:-O0>
        $<$<CONFIG:Debug>:-g>
    )
    if(ENABLE_MARCH_NATIVE)
        include(CheckCCompilerFlag)
        check_c_compiler_flag("-march=native" C_COMPILER_SUPPORTS_MARCH_NATIVE)
        if(C_COMPILER_SUPPORTS_MARCH_NATIVE)
            target_compile_options(mpz_aprcl PRIVATE
                $<$<CONFIG:Release>:-march=native>
            )
        endif()
    endif()
endif()

# Header-only core library
add_library(primality_core INTERFACE)
target_include_directories(primality_core INTERFACE
    "${CMAKE_CURRENT_SOURCE_DIR}/include"
    "${CMAKE_CURRENT_SOURCE_DIR}/third_party/mpz_aprcl"
    "${GMP_INCLUDE_DIR}"
    "${GMPXX_INCLUDE_DIR}"
)
target_link_libraries(primality_core INTERFACE
    mpz_aprcl
    "${GMPXX_LIBRARY}"
    "${GMP_LIBRARY}"
)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(primality_core INTERFACE
        -Wall -Wextra -Wpedantic
        $<$<CONFIG:Release>:-O3>
        $<$<CONFIG:Debug>:-O0>
        $<$<CONFIG:Debug>:-g>
    )
    if(ENABLE_MARCH_NATIVE)
        include(CheckCXXCompilerFlag)
        check_cxx_compiler_flag("-march=native" COMPILER_SUPPORTS_MARCH_NATIVE)
        if(COMPILER_SUPPORTS_MARCH_NATIVE)
            target_compile_options(primality_core INTERFACE
                $<$<CONFIG:Release>:-march=native>
            )
        endif()
    endif()
endif()

# Unit tests
enable_testing()
add_executable(test_primality
    tests/test_primality.cpp
)
target_link_libraries(test_primality PRIVATE primality_core)
add_test(NAME test_primality COMMAND test_primality)

add_executable(test_dataset_gen
    src/dataset_gen.cpp
    tests/test_dataset_gen.cpp
)
target_link_libraries(test_dataset_gen PRIVATE primality_core)
add_test(NAME test_dataset_gen COMMAND test_dataset_gen)

# Benchmark runner
add_executable(benchmark
    src/dataset_gen.cpp
    src/benchmark.cpp
)
target_link_libraries(benchmark PRIVATE primality_core)

# Optional static linking of MinGW C/C++ runtime (libgmp and libmpz_aprcl remain dynamically linked under LGPLv3)
if(PORTABLE_RELEASE AND MINGW)
    target_link_options(mpz_aprcl PRIVATE -static-libgcc)
    foreach(exe_target IN ITEMS test_primality test_dataset_gen benchmark)
        target_link_options(${exe_target} PRIVATE -static-libgcc -static-libstdc++)
    endforeach()
endif()
