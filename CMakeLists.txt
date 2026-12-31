cmake_minimum_required(VERSION 3.20)
set_property(
  DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
  "${CMAKE_CURRENT_SOURCE_DIR}/VERSION"
)
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/VERSION" VCFTOOLS_NG_VERSION
     LIMIT_COUNT 1)
# CMake requires numeric components. Keep the development suffix in the
# generated version header and in the package name.
string(REGEX REPLACE "-dev$" "" VCFTOOLS_NG_PROJECT_VERSION "${VCFTOOLS_NG_VERSION}")
project(vcftools_ng VERSION "${VCFTOOLS_NG_PROJECT_VERSION}" LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Older x86-64 glibc headers (including manylinux2014) expose the Linux
# OFD lock commands only in large-file mode. Keep scheduler support in
# portable builds and use the same file ABI for the tests and executable.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_SIZEOF_VOID_P EQUAL 8)
  add_compile_definitions(_FILE_OFFSET_BITS=64)
endif()

set(HTSLIB_ROOT "" CACHE PATH "HTSlib installation or build directory")
option(VCFTOOLS_NG_ENABLE_IPO "Enable supported release IPO/LTO" ON)
set(VCFTOOLS_NG_PGO "OFF" CACHE STRING "PGO mode: OFF, GENERATE, or USE")
set_property(CACHE VCFTOOLS_NG_PGO PROPERTY STRINGS OFF GENERATE USE)
set(VCFTOOLS_NG_PGO_DIR "${CMAKE_BINARY_DIR}/pgo" CACHE PATH
    "Directory containing compiler profile data")

find_path(
  HTSLIB_INCLUDE_DIR
  NAMES htslib/vcf.h
  HINTS "${HTSLIB_ROOT}" ENV HTSLIB_ROOT
  PATH_SUFFIXES include
  REQUIRED
)

find_library(
  HTSLIB_LIBRARY
  NAMES hts libhts
  HINTS "${HTSLIB_ROOT}" ENV HTSLIB_ROOT
  PATH_SUFFIXES lib
  REQUIRED
)

find_package(Threads REQUIRED)
find_package(LAPACK REQUIRED)
find_package(ZLIB REQUIRED)
include(GNUInstallDirs)

# A threaded BLAS can start workers in its ELF constructors, before main()
# can restrict CPU affinity or set the BLAS thread limits. Only PCA needs
# LAPACK. For ordinary Linux shared LAPACK/OpenBLAS, load that same ABI by
# SONAME after applying the limits. Keep other toolchains and static or
# vendor-specific link lines on the normal link path.
option(VCFTOOLS_NG_DEFER_LAPACK "Load shared Linux LAPACK on first PCA solve" ON)
set(lapack_link ${LAPACK_LIBRARIES})
set(lapack_soname "")
if(VCFTOOLS_NG_DEFER_LAPACK AND CMAKE_SYSTEM_NAME STREQUAL "Linux"
   AND CMAKE_READELF AND LAPACK_LIBRARIES)
  list(GET LAPACK_LIBRARIES 0 lapack_file)
  if(lapack_file MATCHES "/lib(lapack|openblas)\\.so(\\.[0-9]+)*$")
    execute_process(
      COMMAND "${CMAKE_READELF}" -d "${lapack_file}"
      OUTPUT_VARIABLE lapack_dynamic ERROR_QUIET
    )
    if(lapack_dynamic MATCHES "\\(SONAME\\)[^\n]*\\[(lib(lapack|openblas)\\.so(\\.[0-9]+)*)\\]")
      set(lapack_soname "${CMAKE_MATCH_1}")
      set(lapack_link ${CMAKE_DL_LIBS})
      get_filename_component(lapack_dir "${lapack_file}" DIRECTORY)
      message(STATUS "Deferring ${lapack_soname} until PCA")
    endif()
  endif()
endif()

configure_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/src/version.h.in"
  "${CMAKE_CURRENT_BINARY_DIR}/generated/version.h"
  @ONLY
)

add_executable(
  vcftools-ng
  src/exact_hwe.cpp
  src/fast_counts.cpp
  src/input_source.cpp
  src/main.cpp
  src/output_transaction.cpp
  src/run_logger.cpp
)

target_include_directories(
  vcftools-ng
  PRIVATE
    "${HTSLIB_INCLUDE_DIR}"
    "${CMAKE_CURRENT_BINARY_DIR}/generated"
)
target_link_libraries(
  vcftools-ng
  PRIVATE
    "${HTSLIB_LIBRARY}"
    Threads::Threads
    ${lapack_link}
    ZLIB::ZLIB
)
target_compile_options(vcftools-ng PRIVATE -Wall -Wextra -Wpedantic)

if(VCFTOOLS_NG_ENABLE_IPO)
  include(CheckIPOSupported)
  check_ipo_supported(RESULT VCFTOOLS_NG_IPO_SUPPORTED
                      OUTPUT VCFTOOLS_NG_IPO_ERROR)
  if(VCFTOOLS_NG_IPO_SUPPORTED)
    set_property(TARGET vcftools-ng PROPERTY
                 INTERPROCEDURAL_OPTIMIZATION_RELEASE TRUE)
    set_property(TARGET vcftools-ng PROPERTY
                 INTERPROCEDURAL_OPTIMIZATION_RELWITHDEBINFO TRUE)
    set_property(TARGET vcftools-ng PROPERTY
                 INTERPROCEDURAL_OPTIMIZATION_MINSIZEREL TRUE)
  else()
    message(STATUS "IPO/LTO disabled: ${VCFTOOLS_NG_IPO_ERROR}")
  endif()
endif()

string(TOUPPER "${VCFTOOLS_NG_PGO}" VCFTOOLS_NG_PGO_MODE)
if(NOT VCFTOOLS_NG_PGO_MODE MATCHES "^(OFF|GENERATE|USE)$")
  message(FATAL_ERROR "VCFTOOLS_NG_PGO must be OFF, GENERATE, or USE")
endif()
if(NOT VCFTOOLS_NG_PGO_MODE STREQUAL "OFF")
  file(MAKE_DIRECTORY "${VCFTOOLS_NG_PGO_DIR}")
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    if(VCFTOOLS_NG_PGO_MODE STREQUAL "GENERATE")
      set(VCFTOOLS_NG_PGO_FLAGS "-fprofile-generate=${VCFTOOLS_NG_PGO_DIR}")
    else()
      set(VCFTOOLS_NG_PGO_FLAGS
          "-fprofile-use=${VCFTOOLS_NG_PGO_DIR}" -fprofile-correction)
    endif()
  elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    if(VCFTOOLS_NG_PGO_MODE STREQUAL "GENERATE")
      set(VCFTOOLS_NG_PGO_FLAGS
          "-fprofile-instr-generate=${VCFTOOLS_NG_PGO_DIR}/default-%p.profraw")
    else()
      set(VCFTOOLS_NG_PGO_FLAGS
          "-fprofile-instr-use=${VCFTOOLS_NG_PGO_DIR}/merged.profdata")
    endif()
  else()
    message(FATAL_ERROR
            "PGO is currently supported only with GCC and Clang")
  endif()
  target_compile_options(vcftools-ng PRIVATE ${VCFTOOLS_NG_PGO_FLAGS})
  target_link_options(vcftools-ng PRIVATE ${VCFTOOLS_NG_PGO_FLAGS})
endif()

get_filename_component(HTSLIB_LIBRARY_DIR "${HTSLIB_LIBRARY}" DIRECTORY)
set_target_properties(
  vcftools-ng
  PROPERTIES
    BUILD_RPATH "${HTSLIB_LIBRARY_DIR}"
)
if(lapack_soname)
  target_compile_definitions(vcftools-ng PRIVATE
    VCFTOOLS_NG_LAPACK_SONAME="${lapack_soname}")
  if(NOT lapack_dir IN_LIST CMAKE_CXX_IMPLICIT_LINK_DIRECTORIES)
    set_property(TARGET vcftools-ng APPEND PROPERTY BUILD_RPATH "${lapack_dir}")
  endif()
endif()

install(
  TARGETS vcftools-ng
  RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
)
install(
  FILES LICENSE NOTICE README.md README.zh-CN.md
  DESTINATION "${CMAKE_INSTALL_DOCDIR}"
)

include(CTest)
if(BUILD_TESTING)
  add_executable(
    resource_budget_test
    tests/resource_budget.cpp
    src/input_source.cpp
  )
  target_include_directories(
    resource_budget_test
    PRIVATE
      "${CMAKE_CURRENT_SOURCE_DIR}/src"
      "${HTSLIB_INCLUDE_DIR}"
  )
  target_link_libraries(
    resource_budget_test PRIVATE "${HTSLIB_LIBRARY}" Threads::Threads
  )
  target_compile_options(
    resource_budget_test PRIVATE -Wall -Wextra -Wpedantic
  )
  add_test(NAME resource_budget COMMAND resource_budget_test)
  set_tests_properties(resource_budget PROPERTIES TIMEOUT 60)
  add_executable(cpu_layout_test tests/cpu_layout.cpp)
  target_include_directories(cpu_layout_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
  target_compile_options(cpu_layout_test PRIVATE -Wall -Wextra -Wpedantic)
  add_test(NAME cpu_layout COMMAND cpu_layout_test)
  add_executable(bgzf_planner_test tests/bgzf_planner.cpp)
  target_include_directories(bgzf_planner_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
  target_compile_options(bgzf_planner_test PRIVATE -Wall -Wextra -Wpedantic)
  target_link_libraries(bgzf_planner_test PRIVATE Threads::Threads)
  add_test(NAME bgzf_planner COMMAND bgzf_planner_test)
  find_package(Python3 QUIET COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_test(NAME bgzf_ranges COMMAND "${Python3_EXECUTABLE}" -B
             "${CMAKE_CURRENT_SOURCE_DIR}/tests/bgzf_ranges.py" "$<TARGET_FILE:vcftools-ng>")
    set_tests_properties(bgzf_ranges PROPERTIES TIMEOUT 60)
  endif()
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND Python3_Interpreter_FOUND)
    add_test(NAME numa_batch COMMAND "${Python3_EXECUTABLE}" -B
             "${CMAKE_CURRENT_SOURCE_DIR}/tests/numa_batch.py")
    set_tests_properties(numa_batch PROPERTIES TIMEOUT 60)
    if(Python3_VERSION VERSION_GREATER_EQUAL 3.10)
      foreach(check IN ITEMS install_shared v1_release)
        add_test(NAME "${check}" COMMAND "${Python3_EXECUTABLE}" -B
                 "${CMAKE_CURRENT_SOURCE_DIR}/tests/${check}.py")
        set_tests_properties("${check}" PROPERTIES TIMEOUT 30)
      endforeach()
    endif()
    add_executable(reader_gate_test tests/reader_gate.cpp)
    target_include_directories(reader_gate_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
    target_compile_options(reader_gate_test PRIVATE -Wall -Wextra -Wpedantic)
    target_link_libraries(reader_gate_test PRIVATE Threads::Threads)
    add_test(NAME reader_gate COMMAND "${Python3_EXECUTABLE}" -B
             "${CMAKE_CURRENT_SOURCE_DIR}/tests/auto_cpu.py" --gate "$<TARGET_FILE:reader_gate_test>")
    set_tests_properties(reader_gate PROPERTIES TIMEOUT 30 SKIP_RETURN_CODE 77)
    add_test(NAME auto_cpu COMMAND "${Python3_EXECUTABLE}" -B
             "${CMAKE_CURRENT_SOURCE_DIR}/tests/auto_cpu.py" "$<TARGET_FILE:vcftools-ng>")
    set_tests_properties(auto_cpu PROPERTIES TIMEOUT 60 SKIP_RETURN_CODE 77)
    set_tests_properties(auto_cpu reader_gate PROPERTIES RESOURCE_LOCK sparse_cpu_group)
  endif()
  foreach(test_name IN ITEMS plain_shard_queue ld_popcount ld_input recode_mask_spans
                             thread_start_failure)
    add_test(
      NAME ${test_name}
      COMMAND
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/${test_name}.sh"
        "$<TARGET_FILE:vcftools-ng>"
    )
    set_tests_properties(${test_name} PROPERTIES TIMEOUT 90)
  endforeach()

  find_program(BCFTOOLS_EXECUTABLE NAMES bcftools)
  add_test(
    NAME help_output
    COMMAND
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/help_output.sh"
      "$<TARGET_FILE:vcftools-ng>"
  )
  if(BCFTOOLS_EXECUTABLE)
    set_tests_properties(
      thread_start_failure PROPERTIES ENVIRONMENT "BCFTOOLS=${BCFTOOLS_EXECUTABLE}"
    )
    add_test(
      NAME run_logging
      COMMAND
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/run_logging.sh"
        "$<TARGET_FILE:vcftools-ng>"
        "${CMAKE_CURRENT_SOURCE_DIR}"
    )
    set_tests_properties(
      run_logging PROPERTIES
      ENVIRONMENT "BCFTOOLS=${BCFTOOLS_EXECUTABLE}"
    )
    add_test(
      NAME indexed_contig_end
      COMMAND
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/indexed_contig_end.sh"
        "$<TARGET_FILE:vcftools-ng>"
        "${BCFTOOLS_EXECUTABLE}"
    )
    add_test(
      NAME bcf_stream_recode
      COMMAND
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/bcf_stream_recode.sh"
        "$<TARGET_FILE:vcftools-ng>"
        "${BCFTOOLS_EXECUTABLE}"
    )
    add_test(
      NAME ld_compressed
      COMMAND
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/ld_compressed.sh"
        "$<TARGET_FILE:vcftools-ng>"
        "${BCFTOOLS_EXECUTABLE}"
    )
    add_test(
      NAME ld_dynamic_shards
      COMMAND
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/ld_dynamic_shards.sh"
        "$<TARGET_FILE:vcftools-ng>"
        "${BCFTOOLS_EXECUTABLE}"
    )
    foreach(selection_test sparse_positions recode_header indexed_samples selection_ratios selection_shards fast_genotypes indexed_recode bcf_site_blocks)
      add_test(
        NAME ${selection_test}
        COMMAND
          "${CMAKE_CURRENT_SOURCE_DIR}/tests/${selection_test}.sh"
          "$<TARGET_FILE:vcftools-ng>"
          "${BCFTOOLS_EXECUTABLE}"
      )
      set_tests_properties(${selection_test} PROPERTIES TIMEOUT 60)
    endforeach()
    # Includes indexed/streamed equivalence, damaged files and cancellation.
    set_tests_properties(bcf_site_blocks PROPERTIES TIMEOUT 180)
    add_test(
      NAME indexed_shard_queue
      COMMAND
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/indexed_shard_queue.sh"
        "$<TARGET_FILE:vcftools-ng>"
        "${BCFTOOLS_EXECUTABLE}"
    )
    set_tests_properties(indexed_contig_end bcf_stream_recode ld_compressed
                         ld_dynamic_shards indexed_shard_queue PROPERTIES TIMEOUT 60)
    # Sanitizer helper threads aren't part of the application's CPU budget.
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND
       NOT CMAKE_CXX_FLAGS MATCHES "fsanitize" AND Python3_Interpreter_FOUND)
      add_test(
        NAME thread_budget
        COMMAND
          "${CMAKE_CURRENT_SOURCE_DIR}/tests/thread_budget.sh"
          "$<TARGET_FILE:vcftools-ng>"
          "${BCFTOOLS_EXECUTABLE}"
      )
      set_tests_properties(thread_budget PROPERTIES
        ENVIRONMENT "PYTHON=${Python3_EXECUTABLE}")
      if(lapack_soname)
        # Deliberately request a pool before startup. A premature load would
        # leave worker threads outside the restricted CPU mask.
        set_property(TEST thread_budget APPEND PROPERTY ENVIRONMENT
                     "OPENBLAS_NUM_THREADS=8")
      endif()
    elseif(NOT Python3_Interpreter_FOUND)
      message(STATUS "Python 3 unavailable: Linux thread_budget test disabled")
    endif()
  else()
    message(STATUS "bcftools not found: run_logging test is disabled")
  endif()

  add_test(
    NAME reliability_regression
    COMMAND
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/reliability_regression.sh"
      "$<TARGET_FILE:vcftools-ng>"
      "${CMAKE_CURRENT_SOURCE_DIR}"
  )

  if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/osmanthus412.23chr_100k.bcf")
    add_test(
      NAME input_backend_differential
      COMMAND
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/input_backends.sh"
        "$<TARGET_FILE:vcftools-ng>"
        "${CMAKE_CURRENT_SOURCE_DIR}"
    )
    add_test(
      NAME differential_compatibility
      COMMAND
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/differential.sh"
        "$<TARGET_FILE:vcftools-ng>"
        "${CMAKE_CURRENT_SOURCE_DIR}"
    )
    add_test(
      NAME adaptive_counts
      COMMAND
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/adaptive_counts.sh"
        "$<TARGET_FILE:vcftools-ng>"
        "${CMAKE_CURRENT_SOURCE_DIR}"
    )
    add_test(
      NAME adaptive_index_policy
      COMMAND
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/adaptive_index_policy.sh"
        "$<TARGET_FILE:vcftools-ng>"
        "${CMAKE_CURRENT_SOURCE_DIR}"
    )
  else()
    message(STATUS "large local fixtures absent: real-data tests are disabled")
  endif()
endif()
