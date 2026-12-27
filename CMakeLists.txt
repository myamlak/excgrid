cmake_minimum_required(VERSION 3.25)

# Standalone boundary: no PCH, and no foreign targets, paths or types.

project(excgrid VERSION 0.40.0 LANGUAGES CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
include(GenerateExportHeader)

option(BUILD_SHARED_LIBS "Build shared excgrid component libraries" OFF)

if (CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    set(EXCGRID_TOP_LEVEL ON)
else()
    set(EXCGRID_TOP_LEVEL OFF)
endif()

option(EXCGRID_BUILD_TESTS "Build the excgrid test suite (gtest, FetchContent)"
    ${EXCGRID_TOP_LEVEL})

# ON by default: a gate that is off until someone opts in is not a gate.
option(EXCGRID_WERROR "Treat warnings in excgrid's own code as errors" ON)

# Optional directed-rounding MPFR backend used by strict XC box evaluation.
# Off by default: the library keeps its standard-library-only baseline and a
# strict box request returns kMathBackendUnverified.  When enabled, the build
# links the system MPFR/GMP libraries and the directed backend is used by
# XcEvaluationBoundsBox by default.
option(EXCGRID_ENABLE_MPFR_CERTIFIED_MATH
    "Enable the directed-rounding MPFR backend used by certified XC boxes" OFF)

# Three component libraries behind one umbrella.  excgrid::excgrid keeps its
# old meaning: linking it brings all three, so existing consumers do not change.
#
# Each component carries its own generated export header and one export domain:
# a symbol built into excgrid-grid is exported from excgrid-grid's DLL and not
# from another component's.  The header is generated for static builds too, so
# the public includes are unconditional; the static define makes its macro empty
# and travels to consumers through the exported target.
function(excgrid_component name)
    add_library(excgrid-${name} ${ARGN})
    add_library(excgrid::${name} ALIAS excgrid-${name})
    string(TOUPPER "${name}" name_upper)
    set_target_properties(excgrid-${name} PROPERTIES
        EXPORT_NAME ${name}
        CXX_VISIBILITY_PRESET hidden
        VISIBILITY_INLINES_HIDDEN YES)
    target_include_directories(excgrid-${name} PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/generated/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
    target_compile_features(excgrid-${name} PUBLIC cxx_std_23)
    set(export_header
        "${PROJECT_BINARY_DIR}/generated/include/excgrid/${name}_export.h")
    file(MAKE_DIRECTORY "${PROJECT_BINARY_DIR}/generated/include/excgrid")
    generate_export_header(excgrid-${name}
        BASE_NAME "EXCGRID_${name_upper}"
        EXPORT_FILE_NAME "${export_header}"
        EXPORT_MACRO_NAME "EXCGRID_${name_upper}_EXPORT"
        STATIC_DEFINE "EXCGRID_${name_upper}_STATIC_DEFINE")
    install(FILES "${export_header}"
        DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/excgrid")
    if (NOT BUILD_SHARED_LIBS)
        target_compile_definitions(excgrid-${name} PUBLIC
            "EXCGRID_${name_upper}_STATIC_DEFINE")
    endif()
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
    src/certified_math_mpfr.cpp
    src/xc_remainder.cpp
    src/xc_spin_remainder.cpp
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
    generated/sr_becke88_exchange_w033.cpp
    generated/tau_x.cpp
    generated/tpss_correlation.cpp
    generated/tpss_exchange.cpp
    generated/r2scan_correlation.cpp
    generated/r2scan_exchange.cpp
    generated/scan_correlation.cpp
    generated/scan_exchange.cpp
    generated/vwn3_correlation.cpp
    generated/vwn5_correlation.cpp)

excgrid_component(dispersion
    src/d3.cpp
    src/d4.cpp)

if (EXCGRID_ENABLE_MPFR_CERTIFIED_MATH)
    find_path(EXCGRID_MPFR_INCLUDE_DIR NAMES mpfr.h REQUIRED)
    find_library(EXCGRID_MPFR_LIBRARY NAMES mpfr REQUIRED)
    find_library(EXCGRID_GMP_LIBRARY NAMES gmp REQUIRED)
    target_include_directories(excgrid-xc PRIVATE "${EXCGRID_MPFR_INCLUDE_DIR}")
    target_link_libraries(excgrid-xc PRIVATE "${EXCGRID_MPFR_LIBRARY}"
        "${EXCGRID_GMP_LIBRARY}")
    target_compile_definitions(excgrid-xc PUBLIC EXCGRID_HAS_MPFR=1)
else()
    target_compile_definitions(excgrid-xc PUBLIC EXCGRID_HAS_MPFR=0)
endif()

# Internal D4 convention selection for measurement builds.  Not installed and
# not part of the consumer surface: "papers" rebuilds the dispersion component
# with all six reverts of the paper's stated model at once, and each
# "ablate-*" value reverts one convention, so a record can separate them.  The
# default, "fixed", is the released model and defines nothing.
set(EXCGRID_D4_CONVENTIONS "fixed" CACHE STRING
    "Internal D4 conventions for measurement builds")
set_property(CACHE EXCGRID_D4_CONVENTIONS PROPERTY STRINGS
    fixed papers ablate-cap ablate-counts ablate-clip ablate-xelement ablate-charge
    ablate-precision)
if (EXCGRID_D4_CONVENTIONS STREQUAL "fixed")
    set(EXCGRID_D4_VARIANT_CODE 0)
elseif (EXCGRID_D4_CONVENTIONS STREQUAL "papers")
    set(EXCGRID_D4_VARIANT_CODE 1)
elseif (EXCGRID_D4_CONVENTIONS STREQUAL "ablate-cap")
    set(EXCGRID_D4_VARIANT_CODE 2)
elseif (EXCGRID_D4_CONVENTIONS STREQUAL "ablate-counts")
    set(EXCGRID_D4_VARIANT_CODE 3)
elseif (EXCGRID_D4_CONVENTIONS STREQUAL "ablate-clip")
    set(EXCGRID_D4_VARIANT_CODE 4)
elseif (EXCGRID_D4_CONVENTIONS STREQUAL "ablate-xelement")
    set(EXCGRID_D4_VARIANT_CODE 5)
elseif (EXCGRID_D4_CONVENTIONS STREQUAL "ablate-charge")
    set(EXCGRID_D4_VARIANT_CODE 6)
elseif (EXCGRID_D4_CONVENTIONS STREQUAL "ablate-precision")
    set(EXCGRID_D4_VARIANT_CODE 7)
else()
    message(FATAL_ERROR
        "unknown EXCGRID_D4_CONVENTIONS value: ${EXCGRID_D4_CONVENTIONS}")
endif()
set_source_files_properties(src/d4.cpp PROPERTIES
    COMPILE_DEFINITIONS "EXCGRID_D4_VARIANT=${EXCGRID_D4_VARIANT_CODE}")

# The optional device XC evaluator: always declared, always defined.  The
# CPU-only build links the named stub that answers kCudaNotBuilt, so a caller
# never links a declaration for which this build has no definition.  The
# umbrella excgrid target does not link it; a device consumer links
# excgrid::xc-device explicitly.  Its export domain is its own.
#
# EXCGRID_BUILD_CUDA=ON swaps the stub for the NVCC-compiled backend; the
# CUDA language is enabled only then, so the CPU configure path never meets
# a CUDA toolchain.  The architectures are an explicit cache input: no
# machine-dependent native default is used.
option(EXCGRID_BUILD_CUDA "Build the optional CUDA XC evaluator" OFF)

if (EXCGRID_BUILD_CUDA)
    include(CheckLanguage)
    check_language(CUDA)
    if (NOT CMAKE_CUDA_COMPILER)
        message(FATAL_ERROR
            "EXCGRID_BUILD_CUDA=ON, but no CUDA compiler was found. Install a supported "
            "CUDA Toolkit/NVCC and host compiler, or configure with EXCGRID_BUILD_CUDA=OFF.")
    endif()
    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)
    if (NOT CMAKE_CUDA_COMPILER_ID STREQUAL "NVIDIA")
        message(FATAL_ERROR
            "The first excgrid CUDA backend supports NVIDIA NVCC only; "
            "the detected CUDA compiler is ${CMAKE_CUDA_COMPILER_ID}.")
    endif()
    if (NOT EXCGRID_CUDA_ARCHITECTURES)
        message(FATAL_ERROR
            "Set EXCGRID_CUDA_ARCHITECTURES to the architectures supported by this build; "
            "excgrid does not use a machine-dependent native default.")
    endif()
endif()

add_library(excgrid-xc-device
    src/xc_batch.cpp)
if (EXCGRID_BUILD_CUDA)
    target_sources(excgrid-xc-device PRIVATE
        cuda/xc_launch.cpp
        cuda/xc_kernel.cu
        cuda/generated/xc_dispatch.cu
        cuda/generated/becke88_exchange.cu
        cuda/generated/lyp_correlation.cu
        cuda/generated/mpw91_exchange.cu
        cuda/generated/p86_correlation.cu
        cuda/generated/pbe_correlation.cu
        cuda/generated/pbe_exchange.cu
        cuda/generated/pbesol_exchange.cu
        cuda/generated/pw91_correlation.cu
        cuda/generated/pw91_exchange.cu
        cuda/generated/pw92_correlation.cu
        cuda/generated/revpbe_exchange.cu
        cuda/generated/rpbe_exchange.cu
        cuda/generated/slater_exchange.cu
        cuda/generated/sr_becke88_exchange_w033.cu
        cuda/generated/tau_x.cu
        cuda/generated/tpss_correlation.cu
        cuda/generated/tpss_exchange.cu
        cuda/generated/r2scan_correlation.cu
        cuda/generated/r2scan_exchange.cu
        cuda/generated/scan_correlation.cu
        cuda/generated/scan_exchange.cu
        cuda/generated/vwn3_correlation.cu
        cuda/generated/vwn5_correlation.cu)
    # NVCC 13.3 does not accept -std=c++23 with the VS 2026 host compiler
    # (the flag is silently dropped and inline variables then fail), so the
    # CUDA translation units are pinned to C++20 - the minimum the pinned
    # pair supports.  The advertised minimum NVCC/host pair is published with
    # the release record; expanding it needs compiler evidence.
    # The point kernel calls the dispatch, which calls the generated kernels:
    # device functions crossing translation units need separable compilation
    # and the device link step it adds (no device function pointers are used).
    set_target_properties(excgrid-xc-device PROPERTIES
        CUDA_STANDARD 20
        CUDA_STANDARD_REQUIRED YES
        CUDA_SEPARABLE_COMPILATION ON
        CUDA_ARCHITECTURES "${EXCGRID_CUDA_ARCHITECTURES}")
    target_compile_options(excgrid-xc-device PRIVATE
        $<$<COMPILE_LANGUAGE:CUDA>:--expt-relaxed-constexpr>)
    target_include_directories(excgrid-xc-device PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/cuda/generated)
    target_link_libraries(excgrid-xc-device PRIVATE CUDA::cudart)
endif()
if (NOT EXCGRID_BUILD_CUDA)
    target_sources(excgrid-xc-device PRIVATE src/xc_cuda_unavailable.cpp)
endif()
add_library(excgrid::xc-device ALIAS excgrid-xc-device)
set_target_properties(excgrid-xc-device PROPERTIES
    EXPORT_NAME xc-device
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN YES)
target_link_libraries(excgrid-xc-device PUBLIC excgrid-xc)
target_include_directories(excgrid-xc-device PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/generated/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_compile_features(excgrid-xc-device PUBLIC cxx_std_23)
generate_export_header(excgrid-xc-device
    BASE_NAME "EXCGRID_XC_DEVICE"
    EXPORT_FILE_NAME "${PROJECT_BINARY_DIR}/generated/include/excgrid/xc_device_export.h"
    EXPORT_MACRO_NAME "EXCGRID_XC_DEVICE_EXPORT"
    STATIC_DEFINE "EXCGRID_XC_DEVICE_STATIC_DEFINE")
install(FILES "${PROJECT_BINARY_DIR}/generated/include/excgrid/xc_device_export.h"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/excgrid")
if (NOT BUILD_SHARED_LIBS)
    target_compile_definitions(excgrid-xc-device PUBLIC "EXCGRID_XC_DEVICE_STATIC_DEFINE")
endif()
if (MSVC)
    # Host-language flags never reach NVCC directly; the CUDA translation units
    # get them through -Xcompiler, the host compiler they forward to.
    target_compile_options(excgrid-xc-device PRIVATE $<$<COMPILE_LANGUAGE:CXX>:/W4>)
    if (EXCGRID_WERROR)
        target_compile_options(excgrid-xc-device PRIVATE $<$<COMPILE_LANGUAGE:CXX>:/WX>)
    endif()
    if (EXCGRID_BUILD_CUDA)
        target_compile_options(excgrid-xc-device PRIVATE
            $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=/W4>)
        if (EXCGRID_WERROR)
            target_compile_options(excgrid-xc-device PRIVATE
                $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=/WX>)
        endif()
    endif()
else()
    # The same split as the MSVC branch above: host-language flags stay on
    # the C++ translation units and reach NVCC's host pass through -Xcompiler.
    # Handing -Werror to NVCC directly is not a warning flag for it - it takes
    # a kind - and it consumed the following -MD as that kind, so the Linux
    # CUDA build died with "Value '-MD' is not defined for option 'Werror'".
    target_compile_options(excgrid-xc-device PRIVATE
        $<$<COMPILE_LANGUAGE:CXX>:-Wall> $<$<COMPILE_LANGUAGE:CXX>:-Wextra>)
    if (EXCGRID_WERROR)
        target_compile_options(excgrid-xc-device PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-Werror>)
    endif()
    if (EXCGRID_BUILD_CUDA)
        target_compile_options(excgrid-xc-device PRIVATE
            $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-Wall,-Wextra>)
        if (EXCGRID_WERROR)
            target_compile_options(excgrid-xc-device PRIVATE
                $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-Werror>)
        endif()
    endif()
endif()

# Contraction off on the numerical targets, per target: the numeric-contract
# harness (tools/numeric_contract.cpp plus its comparison script) is the
# acceptance gate for this policy.  On MSVC the explicit default /fp:precise
# is used: it emits no contraction (verified by disassembly: vmulsd+vaddsd
# under /arch:AVX2, against vfmadd213sd under /fp:contract), and /fp:strict
# was measured to cost up to 2.05x per-call on the hybrid recipes for no
# additional contraction guarantee (owner decision 2026-12-03; see the
# numeric-contract record).
function(excgrid_set_fp_contract_off target)
    # Unsafe floating-point flags from a parent project would defeat the
    # per-target contraction pin and the Boys fast-exponential assumptions.
    # Refuse them for every first-party configure, whatever the build type.
    set(_excgrid_unsafe_fp_flags
        "-ffast-math"
        "-Ofast"
        "-funsafe-math-optimizations"
        "-fassociative-math"
        "/fp:fast")
    set(_excgrid_checked_flag_vars CMAKE_CXX_FLAGS)
    if(CMAKE_BUILD_TYPE)
        string(TOUPPER "${CMAKE_BUILD_TYPE}" _excgrid_build_upper)
        list(APPEND _excgrid_checked_flag_vars "CMAKE_CXX_FLAGS_${_excgrid_build_upper}")
    endif()
    if(CMAKE_CONFIGURATION_TYPES)
        foreach(_excgrid_config IN LISTS CMAKE_CONFIGURATION_TYPES)
            string(TOUPPER "${_excgrid_config}" _excgrid_config_upper)
            list(APPEND _excgrid_checked_flag_vars
                "CMAKE_CXX_FLAGS_${_excgrid_config_upper}")
        endforeach()
    endif()
    list(REMOVE_DUPLICATES _excgrid_checked_flag_vars)
    foreach(_excgrid_flag_var IN LISTS _excgrid_checked_flag_vars)
        if(NOT DEFINED ${_excgrid_flag_var})
            continue()
        endif()
        set(_excgrid_flag_text "${${_excgrid_flag_var}}")
        foreach(_excgrid_unsafe_flag IN LISTS _excgrid_unsafe_fp_flags)
            if(_excgrid_flag_text MATCHES "(^|[ \t;])${_excgrid_unsafe_flag}([ \t;]|$)")
                message(FATAL_ERROR
                    "excgrid: ${_excgrid_flag_var} contains ${_excgrid_unsafe_flag}; "
                    "remove unsafe floating-point flags from the parent build")
            endif()
        endforeach()
    endforeach()
    # The state string carries no parentheses: CMake drops a definition whose
    # value contains them, with a warning in every consumer configure.  The
    # mechanism behind the state is the option beside it and the build record.
    if(MSVC)
        target_compile_options(${target} PRIVATE /fp:precise)
        target_compile_definitions(${target} PRIVATE EXCGRID_FP_CONTRACT_STATE="off")
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(${target} PRIVATE -ffp-contract=off)
        target_compile_definitions(${target} PRIVATE EXCGRID_FP_CONTRACT_STATE="off")
    endif()
endfunction()

excgrid_set_fp_contract_off(excgrid-xc)
excgrid_set_fp_contract_off(excgrid-dispersion)

# The interval evaluator and its MPFR adapter rely on strict binary64
# round-to-nearest and gradual-underflow behaviour.  Keep the existing target
# contraction pin and prohibit fast-math/rounding-assumption optimizations for
# these two translation units on GCC and Clang; MSVC requests /fp:strict for
# them.  The runtime IEEE contract gate lives in xc_remainder.cpp.
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    set_source_files_properties(src/xc_remainder.cpp src/certified_math_mpfr.cpp
        PROPERTIES COMPILE_OPTIONS "-fno-fast-math;-frounding-math")
elseif (MSVC)
    set_source_files_properties(src/xc_remainder.cpp src/certified_math_mpfr.cpp
        PROPERTIES COMPILE_OPTIONS "/fp:strict")
endif()

add_library(excgrid INTERFACE)
add_library(excgrid::excgrid ALIAS excgrid)
target_link_libraries(excgrid INTERFACE excgrid-grid excgrid-xc excgrid-dispersion)
set_target_properties(excgrid PROPERTIES EXPORT_NAME excgrid)

# One package, five imported targets: excgrid::grid, excgrid::xc,
# excgrid::dispersion, the optional-backend excgrid::xc-device and the
# compatibility umbrella excgrid::excgrid.  All components are always
# installed; a component list in find_package selects what the caller
# requires, not a partial installation.
install(TARGETS
    excgrid-grid excgrid-xc excgrid-dispersion excgrid-xc-device excgrid
    EXPORT excgridTargets
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

install(DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/include/"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
    FILES_MATCHING PATTERN "*.hpp" PATTERN "*.h")

install(EXPORT excgridTargets
    FILE excgridTargets.cmake
    NAMESPACE excgrid::
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/excgrid")

# A CUDA-built package's exported target carries CUDA::cudart in its link
# interface (static) or needs the runtime found for its import library; the
# config must find the toolkit the package was built against.
set(EXCGRID_PACKAGE_HAS_CUDA ${EXCGRID_BUILD_CUDA})

configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/excgridConfig.cmake.in"
    "${PROJECT_BINARY_DIR}/excgridConfig.cmake"
    INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/excgrid")

write_basic_package_version_file(
    "${PROJECT_BINARY_DIR}/excgridConfigVersion.cmake"
    VERSION "${PROJECT_VERSION}"
    COMPATIBILITY SameMinorVersion)

install(FILES
    "${PROJECT_BINARY_DIR}/excgridConfig.cmake"
    "${PROJECT_BINARY_DIR}/excgridConfigVersion.cmake"
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/excgrid")

# The device parity harness: a local acceptance tool, run on a real GPU; it is
# never part of the CPU build or of CI without a GPU.  It gates against the
# committed measured bounds (cuda/tests/parity_bounds.txt, generated by
# tools/gen_cuda_parity_bounds.py from the recorded measurement).
if (EXCGRID_BUILD_CUDA AND EXCGRID_TOP_LEVEL)
    add_executable(excgrid-cuda-parity cuda/tests/parity.cpp)
    target_link_libraries(excgrid-cuda-parity PRIVATE excgrid-xc-device)
    target_include_directories(excgrid-cuda-parity PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/cuda/generated)
    target_compile_features(excgrid-cuda-parity PRIVATE cxx_std_23)
    target_compile_definitions(excgrid-cuda-parity PRIVATE
        EXCGRID_CUDA_PARITY_BOUNDS_PATH="${CMAKE_CURRENT_SOURCE_DIR}/cuda/tests/parity_bounds.txt")

    # The planted host-only-call control: a CTest that compiles a positive
    # control and a planted negative with the device target's flags, and fails
    # unless the planted build fails with the expected host/device diagnostic
    # and the expected diagnostic alone.  It runs wherever a CUDA build is
    # configured, including the GPU-less compile-only CI job.
    enable_testing()
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if (Python3_Interpreter_FOUND)
        # One argument: the architectures may be a semicolon list.
        string(REPLACE ";" "," EXCGRID_NEGATIVE_ARCH_ARG "${EXCGRID_CUDA_ARCHITECTURES}")
        add_test(NAME cuda-negative-control
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_cuda_negative_control.py
                --nvcc ${CMAKE_CUDA_COMPILER}
                --work-dir ${CMAKE_CURRENT_BINARY_DIR}/negative-tests
                --arch ${EXCGRID_NEGATIVE_ARCH_ARG}
                --include ${CMAKE_CURRENT_SOURCE_DIR}/include
                --include ${PROJECT_BINARY_DIR}/generated/include
                --include ${CMAKE_CURRENT_SOURCE_DIR}/cuda/generated)
        set_tests_properties(cuda-negative-control PROPERTIES
            WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    else()
        message(STATUS
            "Python3 not found: the negative host-only-call control is not registered")
    endif()
endif()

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

    add_executable(excgrid-grid-sparse-memory tools/grid_sparse_memory_probe.cpp)
    target_link_libraries(excgrid-grid-sparse-memory PRIVATE excgrid)
    target_compile_features(excgrid-grid-sparse-memory PRIVATE cxx_std_23)

    add_executable(excgrid-xc-remainder-probe tools/xc_remainder_probe.cpp)
    target_link_libraries(excgrid-xc-remainder-probe PRIVATE excgrid)
    target_compile_features(excgrid-xc-remainder-probe PRIVATE cxx_std_23)

    add_executable(excgrid-xc-spin-remainder-probe tools/xc_spin_remainder_probe.cpp)
    target_link_libraries(excgrid-xc-spin-remainder-probe PRIVATE excgrid)
    target_compile_features(excgrid-xc-spin-remainder-probe PRIVATE cxx_std_23)

    add_executable(excgrid-dispersion-counts tools/dispersion_operation_counts.cpp)
    target_link_libraries(excgrid-dispersion-counts PRIVATE excgrid)
    target_compile_features(excgrid-dispersion-counts PRIVATE cxx_std_23)

    # The D4 convention-variant energies driver behind the 0.26.1 record.
    add_executable(excgrid-d4-variant-energies tools/d4_variant_energies.cpp)
    target_link_libraries(excgrid-d4-variant-energies PRIVATE excgrid)
    target_compile_features(excgrid-d4-variant-energies PRIVATE cxx_std_23)
    # The state string the record quotes is the one the libraries are built
    # with, so the tool reports the same policy its counted code follows.
    excgrid_set_fp_contract_off(excgrid-dispersion-counts)

    add_executable(excgrid-numeric-contract tools/numeric_contract.cpp)
    target_link_libraries(excgrid-numeric-contract PRIVATE excgrid)
    target_compile_features(excgrid-numeric-contract PRIVATE cxx_std_23)
    target_compile_definitions(excgrid-numeric-contract PRIVATE EXCGRID_FP_CONTRACT_STATE="off")

    # The condition probe behind the CUDA parity record's named exceptions.
    add_executable(excgrid-cuda-condition-probe tools/cuda_condition_probe.cpp)
    target_link_libraries(excgrid-cuda-condition-probe PRIVATE excgrid)
    target_compile_features(excgrid-cuda-condition-probe PRIVATE cxx_std_23)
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
    # The test dependency is not part of the package: without this, GoogleTest's
    # own install rules land in the installed prefix.
    set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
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
        tests/cuda_batch_test.cpp
        tests/cuda_dispatch_test.cpp
        tests/d3_bj_test.cpp
        tests/d3_damping_test.cpp
        tests/d3_oracle_test.cpp
        tests/d3_hessian_test.cpp
        tests/d3_test.cpp
        tests/d3_typed_test.cpp
        tests/dispersion_counts_test.cpp
        tests/d4_atm_test.cpp
        tests/d4_element_probe_test.cpp
        tests/d4_frozen_charge_test.cpp
        tests/d4_gradient_test.cpp
        tests/d4_oracle_properties_test.cpp
        tests/d4_oracle_derivatives_test.cpp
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
        tests/data/generated/sr_b88_omega0_test.cpp
        tests/sr_b88_test.cpp
        tests/second_derivative_test.cpp
        tests/third_derivative_test.cpp
        tests/tpss_test.cpp
        tests/scan_test.cpp
        tests/xc_math_backend_test.cpp
        tests/xc_remainder_test.cpp
        tests/xc_spin_interval_test.cpp
        tests/xc_spin_remainder_test.cpp)
    target_include_directories(excgrid-tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    target_compile_definitions(excgrid-tests PRIVATE
        EXCGRID_GENERATED_DIR="${CMAKE_CURRENT_SOURCE_DIR}/generated")
    target_link_libraries(excgrid-tests PRIVATE excgrid excgrid-xc-device gtest gtest_main)
    target_include_directories(excgrid-tests PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/cuda/generated)
    if (EXCGRID_BUILD_CUDA)
        # The kCudaNotBuilt checks are CPU-build assertions; a CUDA build's
        # suite must instead see the backend answer (kSuccess or kNoDevice).
        target_compile_definitions(excgrid-tests PRIVATE EXCGRID_TEST_HAS_CUDA_BACKEND=1)
        # The device-resident parity test allocates and copies its own buffers.
        target_link_libraries(excgrid-tests PRIVATE CUDA::cudart)
    endif()
    if (NOT EXCGRID_BUILD_CUDA)
        # The device dispatch and the generated device kernels compile as plain
        # C++ with the qualifier empty, so the host test pins the table against
        # the registry with the same generated expressions the device runs.
        set(device_generated_sources
            cuda/generated/xc_dispatch.cu
            cuda/generated/becke88_exchange.cu
            cuda/generated/lyp_correlation.cu
            cuda/generated/mpw91_exchange.cu
            cuda/generated/p86_correlation.cu
            cuda/generated/pbe_correlation.cu
            cuda/generated/pbe_exchange.cu
            cuda/generated/pbesol_exchange.cu
            cuda/generated/pw91_correlation.cu
            cuda/generated/pw91_exchange.cu
            cuda/generated/pw92_correlation.cu
            cuda/generated/revpbe_exchange.cu
            cuda/generated/rpbe_exchange.cu
            cuda/generated/slater_exchange.cu
            cuda/generated/sr_becke88_exchange_w033.cu
            cuda/generated/tau_x.cu
            cuda/generated/tpss_correlation.cu
            cuda/generated/tpss_exchange.cu
            cuda/generated/r2scan_correlation.cu
            cuda/generated/r2scan_exchange.cu
            cuda/generated/scan_correlation.cu
            cuda/generated/scan_exchange.cu
            cuda/generated/vwn3_correlation.cu
            cuda/generated/vwn5_correlation.cu)
        set_source_files_properties(${device_generated_sources} PROPERTIES LANGUAGE CXX)
        # The dispatch pin test compares these device kernels against the
        # library's own, so they must follow the host numerical policy
        # (contraction off); arm64's default FMA contraction would otherwise
        # move an ill-conditioned second-derivative entry beyond the pin rule.
        # The policy is set per source, not on the target: a target-wide
        # contraction flag changes unrelated tests' own arithmetic (the grid
        # partition reference trips its 1e-12 tolerance on contracted builds).
        if (MSVC)
            set_source_files_properties(${device_generated_sources} PROPERTIES
                COMPILE_OPTIONS "/fp:precise")
        else()
            set_source_files_properties(${device_generated_sources} PROPERTIES
                COMPILE_OPTIONS "-ffp-contract=off")
        endif()
        target_sources(excgrid-tests PRIVATE ${device_generated_sources})
    endif()

    include(GoogleTest)
    gtest_discover_tests(excgrid-tests)
endif()
