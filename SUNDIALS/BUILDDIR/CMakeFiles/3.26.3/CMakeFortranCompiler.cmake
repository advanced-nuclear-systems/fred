set(CMAKE_Fortran_COMPILER "/opt/psi/Programming/gcc/13.1.0/bin/gfortran")
set(CMAKE_Fortran_COMPILER_ARG1 "")
set(CMAKE_Fortran_COMPILER_ID "GNU")
set(CMAKE_Fortran_COMPILER_VERSION "13.1.0")
set(CMAKE_Fortran_COMPILER_WRAPPER "")
set(CMAKE_Fortran_PLATFORM_ID "")
set(CMAKE_Fortran_SIMULATE_ID "")
set(CMAKE_Fortran_COMPILER_FRONTEND_VARIANT "GNU")
set(CMAKE_Fortran_SIMULATE_VERSION "")




set(CMAKE_AR "/usr/bin/ar")
set(CMAKE_Fortran_COMPILER_AR "/opt/psi/Programming/gcc/13.1.0/bin/gcc-ar")
set(CMAKE_RANLIB "/usr/bin/ranlib")
set(CMAKE_Fortran_COMPILER_RANLIB "/opt/psi/Programming/gcc/13.1.0/bin/gcc-ranlib")
set(CMAKE_COMPILER_IS_GNUG77 1)
set(CMAKE_Fortran_COMPILER_LOADED 1)
set(CMAKE_Fortran_COMPILER_WORKS TRUE)
set(CMAKE_Fortran_ABI_COMPILED TRUE)

set(CMAKE_Fortran_COMPILER_ENV_VAR "FC")

set(CMAKE_Fortran_COMPILER_SUPPORTS_F90 1)

set(CMAKE_Fortran_COMPILER_ID_RUN 1)
set(CMAKE_Fortran_SOURCE_FILE_EXTENSIONS f;F;fpp;FPP;f77;F77;f90;F90;for;For;FOR;f95;F95)
set(CMAKE_Fortran_IGNORE_EXTENSIONS h;H;o;O;obj;OBJ;def;DEF;rc;RC)
set(CMAKE_Fortran_LINKER_PREFERENCE 20)
if(UNIX)
  set(CMAKE_Fortran_OUTPUT_EXTENSION .o)
else()
  set(CMAKE_Fortran_OUTPUT_EXTENSION .obj)
endif()

# Save compiler ABI information.
set(CMAKE_Fortran_SIZEOF_DATA_PTR "8")
set(CMAKE_Fortran_COMPILER_ABI "")
set(CMAKE_Fortran_LIBRARY_ARCHITECTURE "x86_64-linux-gnu")

if(CMAKE_Fortran_SIZEOF_DATA_PTR AND NOT CMAKE_SIZEOF_VOID_P)
  set(CMAKE_SIZEOF_VOID_P "${CMAKE_Fortran_SIZEOF_DATA_PTR}")
endif()

if(CMAKE_Fortran_COMPILER_ABI)
  set(CMAKE_INTERNAL_PLATFORM_ABI "${CMAKE_Fortran_COMPILER_ABI}")
endif()

if(CMAKE_Fortran_LIBRARY_ARCHITECTURE)
  set(CMAKE_LIBRARY_ARCHITECTURE "x86_64-linux-gnu")
endif()





set(CMAKE_Fortran_IMPLICIT_INCLUDE_DIRECTORIES "/afs/psi.ch/sys/psi.merlin/Programming/gcc/13.1.0/lib/gcc/x86_64-pc-linux-gnu/13.1.0/finclude;/afs/psi.ch/sys/psi.pmod6/Programming/intel/19.5/compilers_and_libraries_2019.5.281/linux/ipp/include;/afs/psi.ch/sys/psi.pmod6/Programming/intel/19.5/compilers_and_libraries_2019.5.281/linux/mkl/include;/afs/psi.ch/sys/psi.pmod6/Programming/intel/19.5/compilers_and_libraries_2019.5.281/linux/pstl/include;/afs/psi.ch/sys/psi.pmod6/Programming/intel/19.5/compilers_and_libraries_2019.5.281/linux/tbb/include;/afs/psi.ch/sys/psi.pmod6/Programming/intel/19.5/compilers_and_libraries_2019.5.281/linux/daal/include;/opt/psi/Programming/Python/3.9.10/include;/opt/psi/Compiler/openmpi/4.1.5_slurm/gcc/13.1.0/include;/opt/psi/Programming/gcc/13.1.0/include;/afs/psi.ch/sys/psi.merlin/Programming/gcc/13.1.0/lib/gcc/x86_64-pc-linux-gnu/13.1.0/include;/afs/psi.ch/sys/psi.merlin/Programming/gcc/13.1.0/lib/gcc/x86_64-pc-linux-gnu/13.1.0/include-fixed;/usr/local/include;/usr/include")
set(CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES "gfortran;m;gcc_s;gcc;quadmath;m;gcc_s;gcc;c;gcc_s;gcc")
set(CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES "/afs/psi.ch/sys/psi.merlin/Programming/gcc/13.1.0/lib/gcc/x86_64-pc-linux-gnu/13.1.0;/afs/psi.ch/sys/psi.merlin/Programming/gcc/13.1.0/lib/gcc;/opt/psi/Programming/Python/3.9.10/lib64;/opt/psi/Compiler/openmpi/4.1.5_slurm/gcc/13.1.0/lib64;/opt/psi/Programming/gcc/13.1.0/lib64;/afs/psi.ch/sys/psi.merlin/Programming/gcc/13.1.0/lib64;/lib64;/usr/lib64;/opt/psi/Programming/Python/3.9.10/lib;/opt/psi/Compiler/openmpi/4.1.5_slurm/gcc/13.1.0/lib;/opt/psi/Programming/gcc/13.1.0/lib;/afs/psi.ch/sys/psi.pmod6/Programming/intel/19.5/compilers_and_libraries_2019.5.281/linux/mpi/intel64/libfabric/lib;/afs/psi.ch/sys/psi.pmod6/Programming/intel/19.5/compilers_and_libraries_2019.5.281/linux/ipp/lib/intel64;/afs/psi.ch/sys/psi.pmod6/Programming/intel/19.5/compilers_and_libraries_2019.5.281/linux/compiler/lib/intel64_lin;/afs/psi.ch/sys/psi.pmod6/Programming/intel/19.5/compilers_and_libraries_2019.5.281/linux/mkl/lib/intel64_lin;/afs/psi.ch/sys/psi.pmod6/Programming/intel/19.5/compilers_and_libraries_2019.5.281/linux/tbb/lib/intel64/gcc4.7;/afs/psi.ch/sys/psi.pmod6/Programming/intel/19.5/compilers_and_libraries_2019.5.281/linux/daal/lib/intel64_lin;/afs/psi.ch/sys/psi.pmod6/Programming/intel/19.5/compilers_and_libraries_2019.5.281/linux/tbb/lib/intel64_lin/gcc4.4;/usr/lib/x86_64-linux-gnu;/afs/psi.ch/sys/psi.merlin/Programming/gcc/13.1.0/lib")
set(CMAKE_Fortran_IMPLICIT_LINK_FRAMEWORK_DIRECTORIES "")
