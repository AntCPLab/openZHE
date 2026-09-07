cmake_minimum_required (VERSION 3.5.1)

project(ZHE C CXX)

set(CMAKE_CXX_STANDARD 17)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -march=native")


add_subdirectory(third_party)
add_subdirectory(online)
add_subdirectory(test)


