cmake_minimum_required(VERSION 3.16)

project(RS LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_executable(RS main.cpp
    input.txt
    output.txt
    galuafield.h galuafield.cpp
    polynomial.h polynomial.cpp
    build/Desktop-Debug/Readme
    codereedsolomon.h codereedsolomon.cpp)

include(GNUInstallDirs)
install(TARGETS RS
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
