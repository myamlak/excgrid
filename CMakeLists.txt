cmake_minimum_required(VERSION 3.25)

# Standalone boundary: no PCH, and no foreign targets, paths or types.

project(excgrid VERSION 1.1.0 LANGUAGES CXX)

if (MSVC)
    add_compile_options(/bigobj)
endif()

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

option(EXCGRID_BUILD_EXAMPLES "Build the programs in examples/" ${EXCGRID_TOP_LEVEL})

option(EXCGRID_BUILD_MEASURE "Build the programs that measure accuracy and speed" ${EXCGRID_TOP_LEVEL})

option(EXCGRID_FORCE_INLINE
    "Inline the functionals completely. OFF compiles faster and makes the functionals slower" ON)

# Off inside another project, whose compiler may be newer than those tested here.
option(EXCGRID_WERROR "Treat warnings in excgrid's own code as errors" ${EXCGRID_TOP_LEVEL})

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
    src/grid_symmetry.cpp
    src/radial_grid.cpp)

excgrid_component(xc
    src/components.cpp
    src/kernel.cpp
    src/instruction_set.cpp
    src/kernels_registry.cpp
    src/certified_math_mpfr.cpp
    src/xc_remainder.cpp
    src/xc_spin_remainder.cpp)

# The common functionals are those of include/excgrid/vector/catalogue.inc. Without the
# others the library compiles in a fraction of the time.
option(EXCGRID_ALL_FUNCTIONALS "Compile all functionals, not only the common ones" ON)
set(EXCGRID_FUNCTIONAL_CHOICE "$<$<NOT:$<BOOL:${EXCGRID_ALL_FUNCTIONALS}>>:EXCGRID_COMMON_FUNCTIONALS>")
# Debug builds and Visual C++ never inline completely, because the compiler needs too much
# memory for it.
set(EXCGRID_PLAIN_INLINE
    "$<$<OR:$<CONFIG:Debug>,$<CXX_COMPILER_ID:MSVC>,$<NOT:$<BOOL:${EXCGRID_FORCE_INLINE}>>>:EXCGRID_VECTOR_PLAIN_INLINE>")
target_compile_definitions(excgrid-xc PRIVATE
    "${EXCGRID_PLAIN_INLINE}" "${EXCGRID_FUNCTIONAL_CHOICE}")

# The functionals are compiled once per instruction set, and the library chooses at run
# time. Only these files get the options of an instruction set. Contraction of a
# multiplication and an addition is off, so that all of them return the same bits.
include(CheckCXXSourceCompiles)
check_cxx_source_compiles("
#if !defined(__x86_64__) && (!defined(_M_X64) || defined(_M_ARM64EC))
#  error
#endif
int main() {}
" EXCGRID_IS_X86_64)
set(EXCGRID_SHARD_COUNT 16) # As kShardCount in src/evaluators.hpp.

# Adds src/evaluators_<set>.cpp, divided into shards, with the options of the set.
function(excgrid_evaluators set options)
    math(EXPR last "${EXCGRID_SHARD_COUNT} - 1")
    foreach (shard RANGE ${last})
        set(file "${PROJECT_BINARY_DIR}/evaluators/evaluators_${set}_${shard}.cpp")
        file(CONFIGURE OUTPUT "${file}" CONTENT
            "#define EXCGRID_SHARD @shard@\n#include \"evaluators_@set@.cpp\"\n" @ONLY)
        target_sources(excgrid-xc PRIVATE "${file}")
        set_source_files_properties("${file}" PROPERTIES
            COMPILE_OPTIONS "${options}"
            INCLUDE_DIRECTORIES "${PROJECT_SOURCE_DIR}/src")
    endforeach()
endfunction()

if (MSVC)
    excgrid_evaluators(baseline "/fp:precise")
else()
    excgrid_evaluators(baseline "-ffp-contract=off")
endif()

if (EXCGRID_IS_X86_64)
    target_compile_definitions(excgrid-xc PRIVATE EXCGRID_HAS_AVX_EVALUATORS)
    if (MSVC)
        excgrid_evaluators(avx2 "/arch:AVX2;/fp:precise")
        excgrid_evaluators(avx512 "/arch:AVX512;/fp:precise")
    else()
        excgrid_evaluators(avx2 "-mavx2;-ffp-contract=off")
        excgrid_evaluators(avx512 "-mavx512f;-ffp-contract=off")
    endif()
endif()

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
        cuda/functionals_order1.cu
        cuda/functionals_order2.cu
        cuda/functionals_order3.cu
        cuda/clear_kernel.cu
        cuda/partition_kernel.cu
        cuda/partition_launch.cpp)
    # The formulas of the other functionals, divided as kPartShardCount in
    # cuda/functional_kernels.hpp says.
    foreach (order RANGE 1 3)
        foreach (shard RANGE 7)
            set(file "${PROJECT_BINARY_DIR}/part_kernels/part_kernels_${order}_${shard}.cu")
            configure_file(cuda/part_kernels.cu.in "${file}" @ONLY)
            target_sources(excgrid-xc-device PRIVATE "${file}")
        endforeach()
    endforeach()
    target_compile_definitions(excgrid-xc-device PRIVATE "${EXCGRID_FUNCTIONAL_CHOICE}")
    # NVCC 13.3 does not accept -std=c++23 with the VS 2026 host compiler
    # (the flag is silently dropped and inline variables then fail), so the
    # CUDA translation units are pinned to C++20 - the minimum the pinned
    # pair supports.  The advertised minimum NVCC/host pair is published with
    # the release record; expanding it needs compiler evidence.
    set_target_properties(excgrid-xc-device PROPERTIES
        CUDA_STANDARD 20
        CUDA_STANDARD_REQUIRED YES
        CUDA_ARCHITECTURES "${EXCGRID_CUDA_ARCHITECTURES}")
    target_compile_options(excgrid-xc-device PRIVATE
        "$<$<COMPILE_LANGUAGE:CUDA>:--expt-relaxed-constexpr;--fmad=false>")
    target_include_directories(excgrid-xc-device PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src
        ${CMAKE_CURRENT_SOURCE_DIR}/cuda)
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

# Without contraction of multiplications and additions the results have the same bits for
# every instruction set. /fp:precise of Visual C++ does not contract.
function(excgrid_set_fp_contract_off target)
    # The interval arithmetic and the elementary functions are wrong with these flags.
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
        target_compile_options(${target} PRIVATE $<$<COMPILE_LANGUAGE:CXX>:/fp:precise>)
        target_compile_definitions(${target} PRIVATE EXCGRID_FP_CONTRACT_STATE="off")
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(${target} PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-ffp-contract=off>)
        target_compile_definitions(${target} PRIVATE EXCGRID_FP_CONTRACT_STATE="off")
    endif()
endfunction()

excgrid_set_fp_contract_off(excgrid-grid)
excgrid_set_fp_contract_off(excgrid-xc)
excgrid_set_fp_contract_off(excgrid-xc-device)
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

# The functionals as templates: an include path and nothing to link.
add_library(excgrid-headers INTERFACE)
add_library(excgrid::headers ALIAS excgrid-headers)
set_target_properties(excgrid-headers PROPERTIES EXPORT_NAME headers)
target_compile_features(excgrid-headers INTERFACE cxx_std_20)
target_include_directories(excgrid-headers INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

# One package, six imported targets: excgrid::headers, excgrid::grid,
# excgrid::xc, excgrid::dispersion, the optional-backend excgrid::xc-device and the
# compatibility umbrella excgrid::excgrid.  All components are always
# installed; a component list in find_package selects what the caller
# requires, not a partial installation.
install(TARGETS
    excgrid-grid excgrid-xc excgrid-dispersion excgrid-xc-device excgrid-headers excgrid
    EXPORT excgridTargets
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

install(DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/include/"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
    FILES_MATCHING PATTERN "*.hpp" PATTERN "*.inc" PATTERN "*.h")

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

# The programs that the scripts in tools/ call.
if (EXCGRID_TOP_LEVEL)
    add_executable(excgrid-kernel-probe tools/kernel_probe.cpp)
    target_link_libraries(excgrid-kernel-probe PRIVATE excgrid)
    target_compile_features(excgrid-kernel-probe PRIVATE cxx_std_23)
    excgrid_set_fp_contract_off(excgrid-kernel-probe)

    add_executable(excgrid-grid-budget tools/grid_budget_probe.cpp)
    target_link_libraries(excgrid-grid-budget PRIVATE excgrid)
    target_compile_features(excgrid-grid-budget PRIVATE cxx_std_23)
    excgrid_set_fp_contract_off(excgrid-grid-budget)

    add_executable(excgrid-xc-remainder-probe tools/xc_remainder_probe.cpp)
    target_link_libraries(excgrid-xc-remainder-probe PRIVATE excgrid)
    target_compile_features(excgrid-xc-remainder-probe PRIVATE cxx_std_23)
    excgrid_set_fp_contract_off(excgrid-xc-remainder-probe)

    add_executable(excgrid-xc-spin-remainder-probe tools/xc_spin_remainder_probe.cpp)
    target_link_libraries(excgrid-xc-spin-remainder-probe PRIVATE excgrid)
    target_compile_features(excgrid-xc-spin-remainder-probe PRIVATE cxx_std_23)
    excgrid_set_fp_contract_off(excgrid-xc-spin-remainder-probe)

    add_executable(excgrid-dispersion-counts tools/dispersion_operation_counts.cpp)
    target_link_libraries(excgrid-dispersion-counts PRIVATE excgrid)
    target_compile_features(excgrid-dispersion-counts PRIVATE cxx_std_23)
    excgrid_set_fp_contract_off(excgrid-dispersion-counts)

    # The D4 convention-variant energies driver behind the 0.26.1 record.
    add_executable(excgrid-d4-variant-energies tools/d4_variant_energies.cpp)
    target_link_libraries(excgrid-d4-variant-energies PRIVATE excgrid)
    target_compile_features(excgrid-d4-variant-energies PRIVATE cxx_std_23)
    excgrid_set_fp_contract_off(excgrid-d4-variant-energies)

endif()

# The measuring programs, described in docs/measuring.md.
if (EXCGRID_BUILD_MEASURE)
    add_executable(excgrid-accuracy measure/accuracy.cpp)
    target_link_libraries(excgrid-accuracy PRIVATE excgrid)
    math(EXPR last "${EXCGRID_SHARD_COUNT} - 1")
    foreach (shard RANGE ${last})
        set(file "${PROJECT_BINARY_DIR}/accuracy/accuracy_shard_${shard}.cpp")
        file(CONFIGURE OUTPUT "${file}" CONTENT
            "#define EXCGRID_SHARD @shard@\n#include \"accuracy_shard.inc\"\n" @ONLY)
        target_sources(excgrid-accuracy PRIVATE "${file}")
    endforeach()
    target_include_directories(excgrid-accuracy PRIVATE src measure)
    target_compile_definitions(excgrid-accuracy PRIVATE
        EXCGRID_VECTOR_PLAIN_INLINE "${EXCGRID_FUNCTIONAL_CHOICE}")
    excgrid_set_fp_contract_off(excgrid-accuracy)

    add_executable(excgrid-speed measure/speed.cpp)
    target_link_libraries(excgrid-speed PRIVATE excgrid)
    excgrid_set_fp_contract_off(excgrid-speed)

    if (EXCGRID_BUILD_CUDA)
        add_executable(excgrid-device-speed measure/device_speed.cpp)
        target_include_directories(excgrid-device-speed PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/cuda)
        target_link_libraries(excgrid-device-speed PRIVATE excgrid excgrid-xc-device CUDA::cudart)
        excgrid_set_fp_contract_off(excgrid-device-speed)
    endif()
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

if (EXCGRID_BUILD_EXAMPLES)
    foreach (example dispersion exchange_energy many_points own_functional)
        add_executable(excgrid-example-${example} examples/${example}.cpp)
        target_link_libraries(excgrid-example-${example} PRIVATE excgrid)
        excgrid_set_fp_contract_off(excgrid-example-${example})
    endforeach()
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
        tests/arrays_test.cpp
        tests/batch_test.cpp
        tests/block_grid_partition_test.cpp
        tests/block_grid_test.cpp
        tests/contract_test.cpp
        tests/cuda_batch_test.cpp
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
        tests/grid_symmetry_test.cpp
        tests/grid_derivs_test.cpp
        tests/interval_enclosure_test.cpp
        tests/kernel_test.cpp
        tests/meta_gga_reference.cpp
        tests/meta_gga_reference_test.cpp
        tests/partition_function_test.cpp
        tests/radial_grid_test.cpp
        tests/libxc_values_test.cpp
        tests/registry_test.cpp
        tests/sr_b88_test.cpp
        tests/second_derivative_test.cpp
        tests/third_derivative_test.cpp
        tests/tpss_test.cpp
        tests/scan_test.cpp
        tests/xc_math_backend_test.cpp
        tests/xc_remainder_test.cpp
        tests/xc_spin_interval_test.cpp
        tests/xc_spin_remainder_test.cpp)
    target_include_directories(excgrid-tests PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/tests ${CMAKE_CURRENT_SOURCE_DIR}/measure)
    target_compile_definitions(excgrid-tests PRIVATE
        EXCGRID_GENERATED_DIR="${CMAKE_CURRENT_SOURCE_DIR}/generated")
    target_link_libraries(excgrid-tests PRIVATE excgrid excgrid-xc-device gtest gtest_main)
    target_include_directories(excgrid-tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
    excgrid_set_fp_contract_off(excgrid-tests)
    target_compile_definitions(excgrid-tests PRIVATE
        "${EXCGRID_PLAIN_INLINE}" "${EXCGRID_FUNCTIONAL_CHOICE}")
    if (EXCGRID_BUILD_CUDA)
        # The kCudaNotBuilt checks are CPU-build assertions; a CUDA build's
        # suite must instead see the backend answer (kSuccess or kNoDevice).
        target_compile_definitions(excgrid-tests PRIVATE EXCGRID_TEST_HAS_CUDA_BACKEND=1)
        target_link_libraries(excgrid-tests PRIVATE CUDA::cudart)
    endif()
    include(GoogleTest)
    gtest_discover_tests(excgrid-tests)

    if (EXCGRID_BUILD_CUDA)
        add_executable(excgrid-cuda-tests cuda/tests/device_test.cpp)
        target_include_directories(excgrid-cuda-tests PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR}/src
            ${CMAKE_CURRENT_SOURCE_DIR}/cuda)
        target_link_libraries(excgrid-cuda-tests PRIVATE
            excgrid excgrid-xc-device CUDA::cudart gtest gtest_main)
        excgrid_set_fp_contract_off(excgrid-cuda-tests)
        # Without a GPU the tests report that they were skipped.
        gtest_discover_tests(excgrid-cuda-tests DISCOVERY_MODE PRE_TEST)
    endif()

    if (EXCGRID_BUILD_MEASURE)
        # Compares the rounding errors of every functional with the published ones.
        add_test(NAME excgrid-accuracy COMMAND excgrid-accuracy --check)
        set_tests_properties(excgrid-accuracy PROPERTIES TIMEOUT 900)
    endif()
endif()
