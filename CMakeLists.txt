cmake_minimum_required(VERSION 3.28)
cmake_policy(SET CMP0144 NEW)

project(
  "pic-mpi"
  LANGUAGES Fortran C
  VERSION 0.6.9
  DESCRIPTION "ADD YOUR DESCRIPTION HERE")

set(project_name pic-mpi)
set(main_lib ${project_name})
set(exe_name ${project_name}.exe)
set(all_targets ${main_lib})

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
include(GNUInstallDirs)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake/modules")

# see cmake/ subdirectory for this
add_subdirectory(cmake)
include(demo_status)

#
# Build without MPI at all.
#
# The point is not to run serially where MPI would do -- it is that a build
# should be possible where MPI is not. A CI runner without one, a laptop, a
# compiler whose vendor MPI is awkward to obtain: today each of those means no
# build, because there was nothing for `pic_mpi_lib` to select but the two MPI
# backends.
#
# OFF keeps every existing build exactly as it was.
#
option(PIC_ENABLE_MPI "Link against MPI. OFF builds the single-rank backend" ON)

option(PIC_USE_LEGACY_MPI "Use the old mpi module" OFF)
option(ENABLE_TESTING "Enable testing for ${project_name}" OFF)
option(PIC_USE_VAPAA "Use vapaa to link to a C mpi library" OFF)

#
# Standalone example drivers under app/.
#
# pic-mpi is a library: a consumer that pulls it in wants pic_mpi_lib, not extra
# executables in its build. The programs are still worth compiling -- that is
# the only thing that proves they keep tracking the library API -- so CI turns
# this ON and everyone else never sees them.
#
option(PMPI_BUILD_STANDALONE
       "Build the standalone example executables under app/" OFF)
option(PIC_MPICH_PERLMUTTER
       "Workaround for MPICH on Perlmutter: disable MPI_Win_allocate wrappers"
       OFF)
mark_as_advanced(PIC_USE_VAPAA)

if(PIC_USE_LEGACY_MPI AND PIC_USE_VAPAA)
  message(
    FATAL_ERROR
      "PIC_USE_LEGACY_MPI and PIC_USE_VAPAA are mutually exclusive. Please enable only one."
  )
endif()

if(NOT PIC_ENABLE_MPI)
  foreach(_opt PIC_USE_LEGACY_MPI PIC_USE_VAPAA PIC_MPICH_PERLMUTTER)
    if(${_opt})
      message(
        FATAL_ERROR
          "${_opt} selects how to talk to MPI, and PIC_ENABLE_MPI=OFF means "
          "there is none to talk to. Enable one or the other.")
    endif()
  endforeach()
endif()

add_library(${main_lib} STATIC)

if(PIC_USE_LEGACY_MPI)
  target_compile_definitions(${main_lib} PRIVATE USE_LEGACY)
endif()

if(NOT PIC_ENABLE_MPI)
  target_compile_definitions(${main_lib} PRIVATE USE_SERIAL)
endif()

if(PIC_MPICH_PERLMUTTER)
  target_compile_definitions(${main_lib} PRIVATE MPICH_PERLMUTTER)
endif()

# vapaa provides no MPI_Win_allocate_shared, MPI_Win_shared_query or
# MPI_Win_sync, so the shared-memory windows are compiled out of mpi_f08.
if(PIC_ENABLE_MPI AND PIC_USE_VAPAA)
  target_compile_definitions(${main_lib} PRIVATE PIC_VAPAA)
endif()

set(libraries_to_link)

if(NOT TARGET test-drive::test-drive AND ENABLE_TESTING)
  enable_testing()
  find_package("test-drive" REQUIRED)
endif()

if(NOT TARGET pic::pic)
  find_package("pic" REQUIRED)
endif()

if(PIC_ENABLE_MPI)
  if(PIC_USE_VAPAA)
    if(NOT TARGET vapaa::vapaa)
      find_package("vapaa" REQUIRED)
      list(APPEND libraries_to_link vapaa::vapaa)
    endif()
    set(language_component C)
  else()
    set(language_component Fortran)
  endif()

  find_package(
    MPI
    COMPONENTS ${language_component}
    REQUIRED)
else()
  # Nothing to find. This is the whole benefit of the option: a consumer with no
  # MPI installed gets a configure that succeeds rather than one that fails
  # inside FindMPI.
  message(STATUS "MPI: disabled, building the single-rank backend")
endif()

# Enable position-independent code for shared-library linking support
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

add_subdirectory(src)

if(ENABLE_TESTING)
  add_subdirectory(test)
endif()

if(PMPI_BUILD_STANDALONE)
  add_subdirectory(app)
endif()

# PROJECT_BINARY_DIR, not CMAKE_BINARY_DIR: the two are the same directory in a
# standalone build, but under FetchContent CMAKE_BINARY_DIR is the *consumer's*
# top-level build tree, so pic-mpi would write its .mod files into the
# consumer's module directory instead of its own.
set_target_properties(${main_lib} PROPERTIES Fortran_MODULE_DIRECTORY
                                             ${PROJECT_BINARY_DIR}/modules)

# Carry that directory to anyone who links the target, so a consumer never has
# to know where pic-mpi puts its .mod files -- and so moving them later is not a
# breaking change. BUILD_INTERFACE only: the install side is covered by the
# `INCLUDES DESTINATION include/${project_name}` on the install(TARGETS) call
# below, which is where the installed .mod files land. Fortran_MODULE_DIRECTORY
# is not created until build time on some CMake versions. Create it now, so a
# consumer configuring from a clean tree does not fail CMake's check that an
# interface include directory exists:
#
# Imported target "pic-mpi::pic-mpi" includes non-existent path
# ".../_deps/pic-mpi-build/modules" in its INTERFACE_INCLUDE_DIRECTORIES.
#
# CMake 3.28 pre-creates it and does not need this; the consumer that reported
# the failure runs one that does not. pic-blas carries the same line for the
# same reason.
file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/modules)

target_include_directories(
  ${main_lib} INTERFACE $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/modules>)

list(APPEND libraries_to_link pic::pic)
if(PIC_ENABLE_MPI)
  list(APPEND libraries_to_link MPI::MPI_${language_component})
endif()

target_link_libraries(${main_lib} ${libraries_to_link})

foreach(tgt ${all_targets})
  message(STATUS "${tgt}")
  install(
    TARGETS ${tgt}
    EXPORT ${project_name}Targets
    ARCHIVE DESTINATION lib
    INCLUDES
    DESTINATION include/${project_name})
endforeach()

install(
  DIRECTORY ${PROJECT_BINARY_DIR}/modules/
  DESTINATION include/${project_name}
  FILES_MATCHING
  PATTERN "*.mod")

install(
  EXPORT ${project_name}Targets
  FILE ${project_name}Targets.cmake
  NAMESPACE ${project_name}::
  DESTINATION lib/cmake/${project_name})

include(CMakePackageConfigHelpers)

# RENAME YOUR sampleConfig.cmake.in to match ${project_name}Config.cmake
configure_package_config_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/${project_name}Config.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/${project_name}Config.cmake"
  INSTALL_DESTINATION lib/cmake/${project_name})

write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/${project_name}ConfigVersion.cmake"
  VERSION ${PROJECT_VERSION}
  COMPATIBILITY AnyNewerVersion)

install(FILES "${CMAKE_CURRENT_BINARY_DIR}/${project_name}Config.cmake"
              "${CMAKE_CURRENT_BINARY_DIR}/${project_name}ConfigVersion.cmake"
        DESTINATION lib/cmake/${project_name})

install(
  FILES "${CMAKE_CURRENT_BINARY_DIR}/${project_name}Config.cmake"
  DESTINATION lib/cmake/${project_name}
  RENAME ${project_name}-config.cmake)

print_summary()

if(CMAKE_BUILD_TYPE STREQUAL "Coverage")
  add_custom_target(
    coverage
    COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure
    COMMAND ${CMAKE_COMMAND} -E remove -f coverage.info
    COMMAND lcov --directory . --capture --output-file coverage.info
    COMMAND lcov --ignore-errors unused --remove coverage.info '/usr/*'
            '*/build/*' --output-file coverage_filtered.info
    COMMAND genhtml coverage_filtered.info --output-directory coverage_report
    WORKING_DIRECTORY ${PROJECT_BINARY_DIR}
    COMMENT "Generating code coverage report")
endif()
