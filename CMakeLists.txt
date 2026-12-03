cmake_minimum_required(VERSION 3.25)

# Standalone boundary: no PCH, and no foreign targets, paths or types.

project(excgrid VERSION 0.19.0 LANGUAGES CXX)

if (CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    set(EXCGRID_TOP_LEVEL ON)
else()
    set(EXCGRID_TOP_LEVEL OFF)
endif()

option(EXCGRID_BUILD_TESTS "Build the excgrid test suite (gtest, FetchContent)"
    ${EXCGRID_TOP_LEVEL})

# ON by default: a gate that is off until someone opts in is not a gate.
option(EXCGRID_WERROR "Treat warnings in excgrid's own code as errors" ON)

# Three component libraries behind one umbrella.  excgrid::excgrid keeps its
# old meaning: linking it brings all three, so existing consumers do not change.
function(excgrid_component name)
    add_library(excgrid-${name} ${ARGN})
    add_library(excgrid::${name} ALIAS excgrid-${name})
    target_include_directories(excgrid-${name} PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>)
    target_compile_features(excgrid-${name} PUBLIC cxx_std_23)
    # TARGET-SCOPED on purpose: directory scope would also gate the fetched GoogleTest targets.
    if (MSVC)
        target_compile_options(excgrid-${name} PRIVATE /W4)
        if (EXCGRID_WERROR)
            target_compile_options(excgrid-${name} PRIVATE /WX)
        endif()
    else()
        target_compile_options(excgrid-${name} PRIVATE -Wall -Wextra)
        if (EXCGRID_WERROR)
            target_compile_options(excgrid-${name} PRIVATE -Werror)
        endif()
    endif()
endfunction()

excgrid_component(grid
    src/angular_grid.cpp
    src/block_grid.cpp
    src/grid_derivatives.cpp
    src/grid_derivs.cpp
    src/radial_grid.cpp)

excgrid_component(xc
    src/components.cpp
    src/kernel.cpp
    src/kernels_registry.cpp
    src/meta_gga_reference.cpp
    generated/becke88_exchange.cpp
    generated/lyp_correlation.cpp
    generated/mpw91_exchange.cpp
    generated/p86_correlation.cpp
    generated/pbe_correlation.cpp
    generated/pbe_exchange.cpp
    generated/pbesol_exchange.cpp
    generated/pw91_correlation.cpp
    generated/pw91_exchange.cpp
    generated/pw92_correlation.cpp
    generated/revpbe_exchange.cpp
    generated/rpbe_exchange.cpp
    generated/slater_exchange.cpp
    generated/tau_x.cpp
    generated/tpss_correlation.cpp
    generated/tpss_exchange.cpp
    generated/vwn3_correlation.cpp
    generated/vwn5_correlation.cpp)

excgrid_component(dispersion
    src/d3.cpp
    src/d4.cpp)

# Contraction off on the numerical targets, per target: the numeric-contract
# harness (tools/numeric_contract.cpp plus its comparison script) is the
# acceptance gate for this policy.  On MSVC the explicit default /fp:precise
# is used: it emits no contraction (verified by disassembly: vmulsd+vaddsd
# under /arch:AVX2, against vfmadd213sd under /fp:contract), and /fp:strict
# was measured to cost up to 2.05x per-call on the hybrid recipes for no
# additional contraction guarantee (owner decision 2026-12-03; see the
# numeric-contract record).
function(excgrid_set_fp_contract_off target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /fp:precise)
        target_compile_definitions(${target} PRIVATE EXCGRID_FP_CONTRACT_STATE="off (fp:precise, no contraction)")
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(${target} PRIVATE -ffp-contract=off)
        target_compile_definitions(${target} PRIVATE EXCGRID_FP_CONTRACT_STATE="off (-ffp-contract=off)")
    endif()
endfunction()

excgrid_set_fp_contract_off(excgrid-xc)
excgrid_set_fp_contract_off(excgrid-dispersion)

add_library(excgrid INTERFACE)
add_library(excgrid::excgrid ALIAS excgrid)
target_link_libraries(excgrid INTERFACE excgrid-grid excgrid-xc excgrid-dispersion)

# The kernel probe CLI the verification scripts drive (top-level builds only).
if (EXCGRID_TOP_LEVEL)
    add_executable(excgrid-kernel-probe tools/kernel_probe.cpp)
    target_link_libraries(excgrid-kernel-probe PRIVATE excgrid)
    target_compile_features(excgrid-kernel-probe PRIVATE cxx_std_23)

    add_executable(excgrid-scale-record tools/scale_record.cpp)
    target_link_libraries(excgrid-scale-record PRIVATE excgrid)
    target_compile_features(excgrid-scale-record PRIVATE cxx_std_23)

    add_executable(excgrid-batch-bench tools/batch_bench.cpp)
    target_link_libraries(excgrid-batch-bench PRIVATE excgrid)
    target_compile_features(excgrid-batch-bench PRIVATE cxx_std_23)

    add_executable(excgrid-grid-budget tools/grid_budget_probe.cpp)
    target_link_libraries(excgrid-grid-budget PRIVATE excgrid)
    target_compile_features(excgrid-grid-budget PRIVATE cxx_std_23)

    add_executable(excgrid-numeric-contract tools/numeric_contract.cpp)
    target_link_libraries(excgrid-numeric-contract PRIVATE excgrid)
    target_compile_features(excgrid-numeric-contract PRIVATE cxx_std_23)
    target_compile_definitions(excgrid-numeric-contract PRIVATE EXCGRID_FP_CONTRACT_STATE="off")
endif()

# The zero-warning Doxygen gate: WARN_AS_ERROR YES, EXTRACT_ALL NO.
find_package(Doxygen QUIET)
if (DOXYGEN_FOUND)
    add_custom_target(excgrid-docs
        COMMAND ${DOXYGEN_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Doxyfile
        WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
        COMMENT "excgrid API reference (zero-warning gate)"
        VERBATIM)
endif()

if (EXCGRID_BUILD_TESTS)
    enable_testing()

    include(FetchContent)
    FetchContent_Declare(
        googletest
        URL https://github.com/google/googletest/archive/refs/tags/v1.17.0.zip
        URL_HASH SHA256=40d4ec942217dcc84a9ebe2a68584ada7d4a33a8ee958755763278ea1c5e18ff)
    FetchContent_MakeAvailable(googletest)

    add_executable(excgrid-tests
        tests/angular_grid_test.cpp
        tests/asinh_over_x_test.cpp
        tests/batch_test.cpp
        tests/block_grid_partition_test.cpp
        tests/block_grid_test.cpp
        tests/contract_test.cpp
        tests/d3_bj_test.cpp
        tests/d3_damping_test.cpp
        tests/d3_hessian_test.cpp
        tests/d3_test.cpp
        tests/d4_atm_test.cpp
        tests/d4_frozen_charge_test.cpp
        tests/d4_gradient_test.cpp
        tests/d4_hessian_terms_test.cpp
        tests/d4_hessian_test.cpp
        tests/d4_scale_test.cpp
        tests/d4_test.cpp
        tests/d4_x_t0_test.cpp
        tests/grid_budget_test.cpp
        tests/grid_derivatives_test.cpp
        tests/grid_level_test.cpp
        tests/grid_derivs_test.cpp
        tests/kernel_test.cpp
        tests/meta_gga_reference_test.cpp
        tests/radial_grid_test.cpp
        tests/registry_test.cpp
        tests/second_derivative_test.cpp
        tests/third_derivative_test.cpp
        tests/tpss_test.cpp)
    target_include_directories(excgrid-tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    target_link_libraries(excgrid-tests PRIVATE excgrid gtest gtest_main)

    include(GoogleTest)
    gtest_discover_tests(excgrid-tests)
endif()
