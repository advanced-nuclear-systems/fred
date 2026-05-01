SHELL = sh

# ATTENTION: path to SUNDIALS installation directory
prefix     = $(CURDIR)/SUNDIALS/INSTDIR
includedir = ${prefix}/fortran
libdir     = ${prefix}/lib64

# ATTENTION: path to FORTRAN compiler
F90      = gfortran
F90FLAGS = -O3 
F90LIBS  = -lm

# ------------------------------------------------------------------------------

INCLUDES  = -I${includedir}

# Explicit static paths avoid accidentally picking up the incomplete .so for fcore_mod.
# --start-group/--end-group resolves circular references between SUNDIALS static archives.
SUNDIALS_STATIC = \
    ${libdir}/libsundials_fida_mod.a \
    ${libdir}/libsundials_ida.a \
    ${libdir}/libsundials_fnvecserial_mod.a \
    ${libdir}/libsundials_nvecserial.a \
    ${libdir}/libsundials_fsunmatrixdense_mod.a \
    ${libdir}/libsundials_sunmatrixdense.a \
    ${libdir}/libsundials_fsunlinsoldense_mod.a \
    ${libdir}/libsundials_sunlinsoldense.a \
    ${libdir}/libsundials_fsunnonlinsolnewton_mod.a \
    ${libdir}/libsundials_sunnonlinsolnewton.a \
    ${libdir}/libsundials_fcore_mod.a \
    ${libdir}/libsundials_core.a

LIBRARIES = -Wl,--start-group ${SUNDIALS_STATIC} -Wl,--end-group ${F90LIBS}
LINKFLAGS = -no-pie

# ------------------------------------------------------------------------------

FILES =  main
FILES_DEPENDENCIES = globals FRED math

OBJECTS = ${FILES:=.o}
OBJECTS_DEPENDENCIES = ${FILES_DEPENDENCIES:=.o}

EXE = FRED1.5.0.x

# ------------------------------------------------------------------------------

.SUFFIXES : .o .f90

.f90.o :
	${F90} ${F90FLAGS} ${INCLUDES} -c $<

# ------------------------------------------------------------------------------

all: ${OBJECTS_DEPENDENCIES} ${OBJECTS}
	@for i in ${FILES} ; do \
	  echo "${F90} -o ${EXE} $${i}.o ${OBJECTS_DEPENDENCIES} ${F90FLAGS} ${INCLUDES} -L${libdir} ${LIBRARIES} ${LINKFLAGS}" ; \
	  ${F90} -o ${EXE} $${i}.o ${OBJECTS_DEPENDENCIES} ${F90FLAGS} ${INCLUDES} -L${libdir} ${LIBRARIES} ${LINKFLAGS} ; \
	done
