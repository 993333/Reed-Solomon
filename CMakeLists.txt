cmake_minimum_required(VERSION 3.16)

project(RS LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_executable(RS main.cpp
    input.txt
    output.txt
    headers/galuafield.h sources/galuafield.cpp
    headers/polynomial.h sources/polynomial.cpp
    build/Desktop-Debug/Readme
    headers/codereedsolomon.h sources/codereedsolomon.cpp)

include(GNUInstallDirs)
install(TARGETS RS
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
