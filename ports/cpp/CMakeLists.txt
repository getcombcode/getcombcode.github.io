# Optional CMake build for the Comb Code C++ port (the Makefile is the primary
# build; this is an equivalent alternative).
cmake_minimum_required(VERSION 3.16)
project(CombCode VERSION 1.0.0 LANGUAGES C CXX)
# Comb Code, Copyright (c) 2026 Avi Shor. Free to use, with or without credit.

set(CMAKE_C_STANDARD 11)
set(CMAKE_CXX_STANDARD 17)

find_package(ZLIB REQUIRED)

add_library(combcode STATIC
    prism.cpp prism_capacity_shim.cpp
    prism_crypto.c prism_ecdsa.c
    prism_secure.c prism_secure_wrap.cpp
    prism_parts.c prism_parts_wrap.cpp
    prism_cards.c prism_cards_wrap.cpp
    prism_issuers.c prism_issuers_wrap.cpp)
target_link_libraries(combcode PUBLIC ZLIB::ZLIB m)
target_include_directories(combcode PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

add_executable(prism cli.cpp)
target_link_libraries(prism PRIVATE combcode)

add_executable(encode_decode_example examples/encode_decode.cpp)
target_link_libraries(encode_decode_example PRIVATE combcode)
