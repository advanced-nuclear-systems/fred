# Install script for directory: /data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/src/sundials

# Set the install prefix
if(NOT DEFINED CMAKE_INSTALL_PREFIX)
  set(CMAKE_INSTALL_PREFIX "/data/project/general/ans/COD/SUNDIALS/INSTDIR")
endif()
string(REGEX REPLACE "/$" "" CMAKE_INSTALL_PREFIX "${CMAKE_INSTALL_PREFIX}")

# Set the install configuration name.
if(NOT DEFINED CMAKE_INSTALL_CONFIG_NAME)
  if(BUILD_TYPE)
    string(REGEX REPLACE "^[^A-Za-z0-9_]+" ""
           CMAKE_INSTALL_CONFIG_NAME "${BUILD_TYPE}")
  else()
    set(CMAKE_INSTALL_CONFIG_NAME "RelWithDebInfo")
  endif()
  message(STATUS "Install configuration: \"${CMAKE_INSTALL_CONFIG_NAME}\"")
endif()

# Set the component getting installed.
if(NOT CMAKE_INSTALL_COMPONENT)
  if(COMPONENT)
    message(STATUS "Install component: \"${COMPONENT}\"")
    set(CMAKE_INSTALL_COMPONENT "${COMPONENT}")
  else()
    set(CMAKE_INSTALL_COMPONENT)
  endif()
endif()

# Install shared libraries without execute permission?
if(NOT DEFINED CMAKE_INSTALL_SO_NO_EXE)
  set(CMAKE_INSTALL_SO_NO_EXE "0")
endif()

# Is this installation the result of a crosscompile?
if(NOT DEFINED CMAKE_CROSSCOMPILING)
  set(CMAKE_CROSSCOMPILING "FALSE")
endif()

# Set default install directory permissions.
if(NOT DEFINED CMAKE_OBJDUMP)
  set(CMAKE_OBJDUMP "/usr/bin/objdump")
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  MESSAGE("
Install shared components
")
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib64" TYPE STATIC_LIBRARY FILES "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/src/sundials/libsundials_core.a")
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  foreach(file
      "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib64/libsundials_core.so.7.1.1"
      "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib64/libsundials_core.so.7"
      )
    if(EXISTS "${file}" AND
       NOT IS_SYMLINK "${file}")
      file(RPATH_CHECK
           FILE "${file}"
           RPATH "/data/project/general/ans/COD/SUNDIALS/INSTDIR/lib64")
    endif()
  endforeach()
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib64" TYPE SHARED_LIBRARY FILES
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/src/sundials/libsundials_core.so.7.1.1"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/src/sundials/libsundials_core.so.7"
    )
  foreach(file
      "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib64/libsundials_core.so.7.1.1"
      "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib64/libsundials_core.so.7"
      )
    if(EXISTS "${file}" AND
       NOT IS_SYMLINK "${file}")
      file(RPATH_CHANGE
           FILE "${file}"
           OLD_RPATH "::::::::::::::::::::::::::::::::::::::::::::::::::::"
           NEW_RPATH "/data/project/general/ans/COD/SUNDIALS/INSTDIR/lib64")
      if(CMAKE_INSTALL_DO_STRIP)
        execute_process(COMMAND "/usr/bin/strip" "${file}")
      endif()
    endif()
  endforeach()
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  if(EXISTS "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib64/libsundials_core.so" AND
     NOT IS_SYMLINK "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib64/libsundials_core.so")
    file(RPATH_CHECK
         FILE "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib64/libsundials_core.so"
         RPATH "/data/project/general/ans/COD/SUNDIALS/INSTDIR/lib64")
  endif()
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib64" TYPE SHARED_LIBRARY FILES "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/src/sundials/libsundials_core.so")
  if(EXISTS "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib64/libsundials_core.so" AND
     NOT IS_SYMLINK "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib64/libsundials_core.so")
    file(RPATH_CHANGE
         FILE "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib64/libsundials_core.so"
         OLD_RPATH "::::::::::::::::::::::::::::::::::::::::::::::::::::"
         NEW_RPATH "/data/project/general/ans/COD/SUNDIALS/INSTDIR/lib64")
    if(CMAKE_INSTALL_DO_STRIP)
      execute_process(COMMAND "/usr/bin/strip" "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib64/libsundials_core.so")
    endif()
  endif()
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/include/sundials" TYPE FILE FILES
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_adaptcontroller.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_band.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_base.hpp"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_context.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_context.hpp"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_convertibleto.hpp"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_core.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_core.hpp"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_dense.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_direct.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_errors.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_futils.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_iterative.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_linearsolver.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_linearsolver.hpp"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_logger.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_math.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_matrix.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_matrix.hpp"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_memory.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_memory.hpp"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_mpi_types.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_nonlinearsolver.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_nonlinearsolver.hpp"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_nvector.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_nvector.hpp"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_profiler.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_profiler.hpp"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_types_deprecated.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_types.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/sundials_version.h"
    )
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/include/sundials/priv" TYPE FILE FILES
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/priv/sundials_context_impl.h"
    "/data/project/general/ans/COD/SUNDIALS/BUILDDIR/ida-7.1.1/include/sundials/priv/sundials_errors_impl.h"
    )
endif()

if(NOT CMAKE_INSTALL_LOCAL_ONLY)
  # Include the install script for the subdirectory.
  include("/data/project/general/ans/COD/SUNDIALS/BUILDDIR/src/sundials/fmod_int64/cmake_install.cmake")
endif()

