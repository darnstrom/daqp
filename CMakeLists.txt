cmake_minimum_required(VERSION 3.10)
project(daqp VERSION 0.12.1)

set(CMAKE_POSITION_INDEPENDENT_CODE ON)

include(GNUInstallDirs)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/codegen)
# The structure-exploiting solver for multistage QPs (as in optimal control)
# (src/multistage.c, include/multistage.h), which uses matrices in the format of HPIPM and
# acados directly. It requires BLASFEO: the blasfeo target (as in acados, where
# it is then built by default) or an installed BLASFEO. The rest of DAQP has no
# dependencies
if(TARGET blasfeo)
  set(DAQP_MULTISTAGE_DEFAULT ON)
else()
  set(DAQP_MULTISTAGE_DEFAULT OFF)
endif()
option(DAQP_MULTISTAGE "Solver for multistage QPs, as in optimal control (requires BLASFEO)" ${DAQP_MULTISTAGE_DEFAULT})
add_subdirectory(src)
add_subdirectory(include)
add_subdirectory(codegen)


if(TEST)
  include(CTest)
  enable_testing()
elseif(BENCHMARK)
  include(CTest)
  enable_testing()
endif()

option (PROFILING "Enable profiling" ON)
if(PROFILING)
  add_compile_definitions(PROFILING)
endif()

option (SOFT_WEIGHTS "Allow individual weights for the soft constraints" ON)
if(NOT SOFT_WEIGHTS)
  add_compile_definitions(DAQP_NO_SOFT_WEIGHTS)
endif()

option (FASTER_MATH "Enable some faster math" ON)
if(FASTER_MATH)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -fassociative-math -fno-signed-zeros -fno-trapping-math")
endif()

option (NATIVE_OPTIMIZATION "Optimize for the building machine's CPU" OFF)
if(NATIVE_OPTIMIZATION)
    include(CheckCCompilerFlag)
    # GCC accepts the deprecated -mcpu=native on x86 as a tuning-only alias,
    # so prefer -march=native there to enable the native instruction set.
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|i[3-6]86)$")
        check_c_compiler_flag("-march=native" DAQP_HAS_MARCH_NATIVE)
        if(DAQP_HAS_MARCH_NATIVE)
            set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -march=native")
        else()
            message(WARNING "NATIVE_OPTIMIZATION requested but -march=native is not supported by the compiler")
        endif()
    else()
        check_c_compiler_flag("-mcpu=native" DAQP_HAS_MCPU_NATIVE)
        if(DAQP_HAS_MCPU_NATIVE)
            set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -mcpu=native")
        else()
            check_c_compiler_flag("-march=native" DAQP_HAS_MARCH_NATIVE)
            if(DAQP_HAS_MARCH_NATIVE)
                set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -march=native")
            else()
                message(WARNING "NATIVE_OPTIMIZATION requested but neither -mcpu=native nor -march=native is supported by the compiler")
            endif()
        endif()
    endif()
endif()

option (BENCHMARK "Enable performance benchmark tests (compares current version with git tag)" OFF)
if(BENCHMARK)
  if(NOT JULIA)
    message(WARNING "BENCHMARK requires Julia interface (-DJULIA=ON), but JULIA is not enabled")
  endif()
endif()


add_library(daqpstat STATIC ${daqp_src} ${daqp_headers} ${daqp_codegen_src} ${daqp_codegen_headers})
add_library(daqp::daqpstat ALIAS daqpstat)
target_include_directories(daqpstat PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:$<INSTALL_PREFIX>/${CMAKE_INSTALL_INCLUDEDIR}>
)

add_library(daqp SHARED ${daqp_src} ${daqp_headers} ${daqp_codegen_src} ${daqp_codegen_headers})
add_library(daqp::daqp ALIAS daqp)
set_target_properties(daqp PROPERTIES
  VERSION ${PROJECT_VERSION}
  SOVERSION ${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR}
)
target_include_directories(daqp PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:$<INSTALL_PREFIX>/${CMAKE_INSTALL_INCLUDEDIR}>
)

set(CMAKE_C_STANDARD_LIBRARIES "${CMAKE_C_STANDARD_LIBRARIES}") # math for C api
set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -O3 -Wall -Wextra")

target_link_libraries(daqpstat daqp)
if(DAQP_MULTISTAGE)
  if(NOT TARGET blasfeo)
    find_package(blasfeo REQUIRED)
  endif()
  target_link_libraries(daqp blasfeo)
  target_link_libraries(daqpstat blasfeo)
  target_compile_definitions(daqp PUBLIC DAQP_MULTISTAGE)
  target_compile_definitions(daqpstat PUBLIC DAQP_MULTISTAGE)
endif()

# C tests (random problems: number of tests and seed as arguments)
if(TEST)
  add_executable(soft_duplicates_test test/soft_duplicates_test.c)
  target_link_libraries(soft_duplicates_test daqpstat $<$<NOT:$<C_COMPILER_ID:MSVC>>:m>)
  add_test(NAME SoftDuplicates COMMAND soft_duplicates_test 1000 1)
  add_executable(linear_slack_test test/linear_slack_test.c)
  target_link_libraries(linear_slack_test daqpstat $<$<NOT:$<C_COMPILER_ID:MSVC>>:m>)
  add_test(NAME LinearSlack COMMAND linear_slack_test 500 1)
  add_executable(refine_step_test test/refine_step_test.c)
  target_link_libraries(refine_step_test daqpstat $<$<NOT:$<C_COMPILER_ID:MSVC>>:m>)
  add_test(NAME RefineStep COMMAND refine_step_test 400 1)
  add_executable(sensitivity_test test/sensitivity_test.c)
  target_link_libraries(sensitivity_test daqpstat $<$<NOT:$<C_COMPILER_ID:MSVC>>:m>)
  add_test(NAME Sensitivity COMMAND sensitivity_test 1000 1)
  add_executable(bounds_update_test test/bounds_update_test.c)
  target_link_libraries(bounds_update_test daqpstat $<$<NOT:$<C_COMPILER_ID:MSVC>>:m>)
  add_test(NAME BoundsUpdate COMMAND bounds_update_test)
  add_executable(zero_row_test test/zero_row_test.c)
  target_link_libraries(zero_row_test daqpstat $<$<NOT:$<C_COMPILER_ID:MSVC>>:m>)
  add_test(NAME ZeroRow COMMAND zero_row_test)
  # Compiles the solver again, in single precision (without the multistage solver, which needs BLASFEO)
  set(daqp_single_src ${daqp_src})
  list(FILTER daqp_single_src EXCLUDE REGEX "multistage")
  add_executable(single_precision_test test/single_precision_test.c ${daqp_single_src})
  target_compile_definitions(single_precision_test PRIVATE DAQP_SINGLE_PRECISION)
  target_link_libraries(single_precision_test $<$<NOT:$<C_COMPILER_ID:MSVC>>:m>)
  add_test(NAME SinglePrecision COMMAND single_precision_test 20000 1)
  if(DAQP_MULTISTAGE)
    add_executable(multistage_test test/multistage_test.c)
    target_link_libraries(multistage_test daqpstat $<$<NOT:$<C_COMPILER_ID:MSVC>>:m>)
    add_test(NAME Multistage COMMAND multistage_test 1000 1)
  endif()
endif()

# Install
install(TARGETS daqpstat EXPORT  ${PROJECT_NAME}Config
  ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
  LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
  RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
install(TARGETS daqp EXPORT  ${PROJECT_NAME}Config
  ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
  LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
  RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
install(FILES ${daqp_headers} ${daqp_codegen_headers} DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/daqp")

install(EXPORT ${PROJECT_NAME}Config DESTINATION cmake)

if(EIGEN)
  add_subdirectory(interfaces/daqp-eigen)
endif()


if(MATLAB)
  find_package(Matlab REQUIRED MAIN_PROGRAM)
  set(MATLAB_INTERFACE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/interfaces/daqp-matlab")
  matlab_add_mex(NAME daqpmex SRC ${MATLAB_INTERFACE_DIR}/daqpmex.c LINK_TO daqpstat)
  set_target_properties(daqpmex PROPERTIES LIBRARY_OUTPUT_DIRECTORY ${MATLAB_INTERFACE_DIR})
  matlab_add_unit_test(NAME MATLAB UNITTEST_FILE ${MATLAB_INTERFACE_DIR}/test/core_test.m ADDITIONAL_PATH ${MATLAB_INTERFACE_DIR} ${MATLAB_INTERFACE_DIR}/utils)
endif()

if(JULIA)
    set(JULIA_INTERFACE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/interfaces/daqp-julia")
    set(JULIA_BINARY_DIR "${CMAKE_CURRENT_BINARY_DIR}/interfaces/daqp-julia")

    add_custom_target(sync_julia_interface ALL
        COMMAND ${CMAKE_COMMAND} -E copy_directory "${JULIA_INTERFACE_DIR}" "${JULIA_BINARY_DIR}"
        COMMAND ${CMAKE_COMMAND} -E copy $<TARGET_FILE:daqp> "${JULIA_BINARY_DIR}/libdaqp${CMAKE_SHARED_LIBRARY_SUFFIX}"
        COMMAND ${CMAKE_COMMAND} -E copy_directory "${CMAKE_CURRENT_SOURCE_DIR}/src" "${JULIA_BINARY_DIR}/csrc/src"
        COMMAND ${CMAKE_COMMAND} -E copy_directory "${CMAKE_CURRENT_SOURCE_DIR}/include" "${JULIA_BINARY_DIR}/csrc/include"
        DEPENDS daqp
        COMMENT "Syncing Julia files and library..."
    )

    add_dependencies(sync_julia_interface daqp)

    if(TEST)
        add_test(NAME Julia COMMAND sh -c "julia --color=yes --project=${CMAKE_CURRENT_BINARY_DIR}/interfaces/daqp-julia -e \"using Pkg; Pkg.test()\"")
    endif()

    if(BENCHMARK)
        # Add benchmark comparison test (git-based)
        add_test(
            NAME JuliaBenchmark
            COMMAND bash "${JULIA_INTERFACE_DIR}/test/benchmark_comparison_git.sh"
                "${JULIA_BINARY_DIR}"
                "v0.8.0"
                "medium"
                "5"
                "${CMAKE_CURRENT_BINARY_DIR}/benchmark_results"
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
        )
        set_tests_properties(JuliaBenchmark PROPERTIES
            TIMEOUT 600
            LABELS "benchmark"
        )
    endif()
endif()

if(PYTHON)
    set(PYTHON_INTERFACE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/interfaces/daqp-python")
    set(PYTHON_BINARY_DIR "${CMAKE_CURRENT_BINARY_DIR}/interfaces/daqp-python")
    set(PYTHON_VENV_DIR "${PYTHON_BINARY_DIR}/venv")

    add_custom_target(sync_python_interface ALL
        COMMAND ${CMAKE_COMMAND} -E copy_directory "${PYTHON_INTERFACE_DIR}" "${PYTHON_BINARY_DIR}"
        COMMAND ${CMAKE_COMMAND} -E copy_directory "${CMAKE_CURRENT_SOURCE_DIR}/src" "${PYTHON_BINARY_DIR}/csrc/src"
        COMMAND ${CMAKE_COMMAND} -E copy_directory "${CMAKE_CURRENT_SOURCE_DIR}/include" "${PYTHON_BINARY_DIR}/csrc/include"
        COMMAND ${CMAKE_COMMAND} -E copy_directory "${CMAKE_CURRENT_SOURCE_DIR}/codegen" "${PYTHON_BINARY_DIR}/csrc/codegen"
        COMMAND ${CMAKE_COMMAND} -E copy "${CMAKE_CURRENT_SOURCE_DIR}/CMakeLists.txt" "${PYTHON_BINARY_DIR}/csrc/"
        COMMAND ${CMAKE_COMMAND} -E copy "${CMAKE_CURRENT_SOURCE_DIR}/LICENSE" "${PYTHON_BINARY_DIR}/"
        COMMAND ${CMAKE_COMMAND} -E copy $<TARGET_FILE:daqp> "${PYTHON_BINARY_DIR}/libdaqp${CMAKE_SHARED_LIBRARY_SUFFIX}"
        DEPENDS daqp
        COMMENT "Syncing Python files and library..."
    )

    add_dependencies(sync_python_interface daqp)

    add_test(NAME Python COMMAND sh -c "cd ${PYTHON_BINARY_DIR} && python -m venv venv && ${PYTHON_VENV_DIR}/bin/pip install -e . && ${PYTHON_VENV_DIR}/bin/python -m unittest discover -s test -p '*_test.py' -v")
endif()
