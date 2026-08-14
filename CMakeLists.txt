cmake_minimum_required(VERSION 3.16)

add_compile_options(-Wall)

project(BATS_merge LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_executable(BATS_merge main.cpp bats_merge.cpp bats_merge.h)

find_package(OpenMP REQUIRED)
target_link_libraries (BATS_merge PRIVATE libhts.a z bz2 lzma deflate OpenMP::OpenMP_CXX)

include(GNUInstallDirs)
install(TARGETS BATS_merge
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
