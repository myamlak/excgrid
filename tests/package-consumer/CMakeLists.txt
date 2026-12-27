# The out-of-tree package consumer: a standalone CMake project that finds the
# installed excgrid package and links one component (or the umbrella).  It
# includes installed headers only and never sees the excgrid source tree.
#
# Modes (EXCGRID_CONSUMER_MODE): headers, grid, xc, dispersion, device, umbrella,
# bad-component (the configure must fail), optional-component (the package is
# found, the unknown optional component is reported not-found).

cmake_minimum_required(VERSION 3.25)
project(excgrid_package_consumer LANGUAGES CXX)

set(EXCGRID_CONSUMER_MODE "umbrella" CACHE STRING "headers, grid, xc, dispersion, device, umbrella, bad-component or optional-component")

if(EXCGRID_CONSUMER_MODE STREQUAL "headers")
    find_package(excgrid CONFIG REQUIRED COMPONENTS headers)
    set(consumer_source headers.cpp)
    set(consumer_target excgrid::headers)
elseif(EXCGRID_CONSUMER_MODE STREQUAL "grid")
    find_package(excgrid CONFIG REQUIRED COMPONENTS grid)
    set(consumer_source grid.cpp)
    set(consumer_target excgrid::grid)
elseif(EXCGRID_CONSUMER_MODE STREQUAL "xc")
    find_package(excgrid CONFIG REQUIRED COMPONENTS xc)
    set(consumer_source xc.cpp)
    set(consumer_target excgrid::xc)
elseif(EXCGRID_CONSUMER_MODE STREQUAL "dispersion")
    find_package(excgrid CONFIG REQUIRED COMPONENTS dispersion)
    set(consumer_source dispersion.cpp)
    set(consumer_target excgrid::dispersion)
elseif(EXCGRID_CONSUMER_MODE STREQUAL "device")
    find_package(excgrid CONFIG REQUIRED COMPONENTS xc xc-device)
    set(consumer_source device.cpp)
    set(consumer_target excgrid::xc-device)
elseif(EXCGRID_CONSUMER_MODE STREQUAL "umbrella")
    find_package(excgrid CONFIG REQUIRED)
    set(consumer_source umbrella.cpp)
    set(consumer_target excgrid::excgrid)
elseif(EXCGRID_CONSUMER_MODE STREQUAL "bad-component")
    find_package(excgrid CONFIG REQUIRED COMPONENTS grid invented_component)
    message(FATAL_ERROR "a required unknown component must fail find_package")
elseif(EXCGRID_CONSUMER_MODE STREQUAL "optional-component")
    find_package(excgrid CONFIG REQUIRED OPTIONAL_COMPONENTS invented_component)

    if(excgrid_invented_component_FOUND)
        message(FATAL_ERROR "an unknown optional component must report NOT FOUND")
    endif()

    set(consumer_source grid.cpp)
    set(consumer_target excgrid::grid)
else()
    message(FATAL_ERROR "unknown EXCGRID_CONSUMER_MODE '${EXCGRID_CONSUMER_MODE}'")
endif()

add_executable(excgrid-consumer ${consumer_source})
target_link_libraries(excgrid-consumer PRIVATE ${consumer_target})
