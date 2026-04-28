cmake_minimum_required(VERSION 3.15...3.28)
project(cgal_boolean_repro LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

if(MSVC)
    set(CMAKE_GENERATOR_PLATFORM x64)
    add_compile_options(/Zm1200 /bigobj)
endif()

# =====================================================================
# External dependencies. By default the same CGAL+Boost+Eigen archives that
# compas_cgal uses are downloaded into ./external/. To use a system install
# instead, configure with -DUSE_SYSTEM_CGAL=ON and have CGAL findable by
# CMake's find_package mechanism.
# =====================================================================

option(USE_SYSTEM_CGAL "Use a system-installed CGAL/Boost/Eigen" OFF)

# Optional: point at already-extracted CGAL/Boost/Eigen source trees.
# Useful when running from a checkout that already has them on disk.
set(PREBUILT_EXTERNAL_DIR "" CACHE PATH "Optional: prebuilt external/ folder containing cgal/, boost/, eigen/")

if(USE_SYSTEM_CGAL)
    find_package(CGAL REQUIRED)
    find_package(Boost REQUIRED)
    find_package(Eigen3 REQUIRED)
    add_executable(repro main.cpp)
    target_link_libraries(repro PRIVATE CGAL::CGAL Eigen3::Eigen)
else()
    include(ExternalProject)
    if(PREBUILT_EXTERNAL_DIR)
        set(EXTERNAL_DIR "${PREBUILT_EXTERNAL_DIR}")
    else()
        set(EXTERNAL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/external")
    endif()
    set(CGAL_SOURCE_DIR "${EXTERNAL_DIR}/cgal")
    set(BOOST_SOURCE_DIR "${EXTERNAL_DIR}/boost")
    set(EIGEN_SOURCE_DIR "${EXTERNAL_DIR}/eigen")

    add_custom_target(external_downloads ALL)

    if(NOT EXISTS "${CGAL_SOURCE_DIR}")
        ExternalProject_Add(cgal_download
            URL https://github.com/CGAL/cgal/releases/download/v6.1.1/CGAL-6.1.1.zip
            SOURCE_DIR "${CGAL_SOURCE_DIR}"
            CONFIGURE_COMMAND "" BUILD_COMMAND "" INSTALL_COMMAND ""
            LOG_DOWNLOAD ON UPDATE_COMMAND "" PATCH_COMMAND "" TLS_VERIFY ON)
        add_dependencies(external_downloads cgal_download)
    endif()

    if(NOT EXISTS "${BOOST_SOURCE_DIR}")
        ExternalProject_Add(boost_download
            URL https://archives.boost.io/release/1.82.0/source/boost_1_82_0.tar.gz
            SOURCE_DIR "${BOOST_SOURCE_DIR}"
            CONFIGURE_COMMAND "" BUILD_COMMAND ""
            INSTALL_COMMAND ${CMAKE_COMMAND} -E copy_directory <SOURCE_DIR>/boost ${BOOST_SOURCE_DIR}/boost
            LOG_DOWNLOAD ON)
        add_dependencies(external_downloads boost_download)
    endif()

    if(NOT EXISTS "${EIGEN_SOURCE_DIR}")
        ExternalProject_Add(eigen_download
            URL https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
            SOURCE_DIR "${EIGEN_SOURCE_DIR}"
            CONFIGURE_COMMAND "" BUILD_COMMAND "" INSTALL_COMMAND ""
            LOG_DOWNLOAD ON UPDATE_COMMAND "" PATCH_COMMAND "")
        add_dependencies(external_downloads eigen_download)
    endif()

    add_executable(repro main.cpp)
    target_include_directories(repro PRIVATE
        "${CGAL_SOURCE_DIR}/include"
        "${BOOST_SOURCE_DIR}"
        "${EIGEN_SOURCE_DIR}")
    target_compile_definitions(repro PRIVATE
        CGAL_HEADER_ONLY
        BOOST_ALL_NO_LIB
        BOOST_ALL_DYN_LINK=0
        CGAL_DISABLE_GMP
        CGAL_USE_BOOST_MP)
    add_dependencies(repro external_downloads)

    # Probe: full CSG chain in EPECK from start to finish, no Python.
    add_executable(probe_epeck_chain probe_epeck_chain.cpp)
    target_include_directories(probe_epeck_chain PRIVATE
        "${CGAL_SOURCE_DIR}/include"
        "${BOOST_SOURCE_DIR}"
        "${EIGEN_SOURCE_DIR}")
    target_compile_definitions(probe_epeck_chain PRIVATE
        CGAL_HEADER_ONLY
        BOOST_ALL_NO_LIB
        BOOST_ALL_DYN_LINK=0
        CGAL_DISABLE_GMP
        CGAL_USE_BOOST_MP)
    add_dependencies(probe_epeck_chain external_downloads)

    # Probe: identical chain under EPICK — demonstrates the failure case.
    add_executable(probe_epick_chain probe_epick_chain.cpp)
    target_include_directories(probe_epick_chain PRIVATE
        "${CGAL_SOURCE_DIR}/include"
        "${BOOST_SOURCE_DIR}"
        "${EIGEN_SOURCE_DIR}")
    target_compile_definitions(probe_epick_chain PRIVATE
        CGAL_HEADER_ONLY
        BOOST_ALL_NO_LIB
        BOOST_ALL_DYN_LINK=0
        CGAL_DISABLE_GMP
        CGAL_USE_BOOST_MP)
    add_dependencies(probe_epick_chain external_downloads)
endif()
