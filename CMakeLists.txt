cmake_minimum_required(VERSION 3.20)

project(CourseWork_Semester3)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_executable(
    my_app
    src/main.cpp
    src/fem.cpp
    src/msg.cpp
    src/slae.cpp
    src/basis_functions.cpp
    src/integrator.cpp
)