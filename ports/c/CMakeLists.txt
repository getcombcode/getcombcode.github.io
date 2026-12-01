# Optional CMake build for the Comb Code C port (the Makefile is the primary
# build; this is an equivalent alternative).
cmake_minimum_required(VERSION 3.16)
project(CombCode VERSION 1.0.0 LANGUAGES C)
# Comb Code, Copyright (c) 2026 Avi Shor. Free to use, with or without credit.

set(CMAKE_C_STANDARD 11)

find_package(ZLIB REQUIRED)

add_library(combcode STATIC
    prism.c prism_crypto.c prism_ecdsa.c prism_secure.c
    prism_parts.c prism_cards.c prism_issuers.c)
target_link_libraries(combcode PUBLIC ZLIB::ZLIB m)
target_include_directories(combcode PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

add_executable(prism cli.c)
target_link_libraries(prism PRIVATE combcode)

add_executable(encode_decode_example examples/encode_decode.c)
target_link_libraries(encode_decode_example PRIVATE combcode)
