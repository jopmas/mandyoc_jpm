ifndef PETSC_DIR
$(error PETSC_DIR environment variable is not set. Please, set/export it before continue.)
endif

include ${PETSC_DIR}/lib/petsc/conf/variables
include ${PETSC_DIR}/lib/petsc/conf/rules

INCFLAGS = -I${PETSC_DIR}/include -I${PETSC_DIR}/${PETSC_ARCH}/include

# [jopmas/Claude] Zarr output (src/zarr_output.cpp) needs zlib
ZARR_LIBS = -lz

SRC = src
SOURCEC = $(SRC)/main.cpp \
        $(SRC)/options.cpp \
	$(SRC)/calc_drho.cpp \
	$(SRC)/calc_visc.cpp \
	$(SRC)/density_table.cpp \
	$(SRC)/DM1_2d.cpp \
	$(SRC)/DM1_3d.cpp \
	$(SRC)/DM1_v.cpp \
	$(SRC)/DMT.cpp \
	$(SRC)/DMv.cpp \
	$(SRC)/DMSwarm_2d.cpp \
	$(SRC)/DMSwarm_3d.cpp \
	$(SRC)/DMSwarm2mesh.cpp \
	$(SRC)/DMSwarm_move.cpp \
	$(SRC)/magmatic.cpp \
	$(SRC)/oceanic_crust.cpp \
	$(SRC)/thermal_Ke.cpp \
	$(SRC)/reader.cpp \
	$(SRC)/veloc_total.cpp \
	$(SRC)/sp.cpp \
	$(SRC)/mesh.cpp \
	$(SRC)/annulus.cpp \
	$(SRC)/hdf5_output.cpp \
	$(SRC)/zarr_output.cpp \
	$(SRC)/netcdf_output.cpp # [jopmas/Claude]
OBJECTS = $(SOURCEC:%.cpp=%.o)
PREFIX = $(HOME)/.local
INSTALL_PATH = $(PREFIX)/bin
BUILDDIR = bin
MANDYOC = $(BUILDDIR)/mandyoc

GIT_VERSION := $(shell git describe --long  --always --dirty)

.PHONY: help all install clear test test_zarr

help:
	@echo ""
	@echo "Commands:"
	@echo ""
	@echo "  all		Build Mandyoc."
	@echo "  install	Install MANDYOC in ~/.local/bin/"
	@echo "  test		Run the MANDYOC tests using 1 core. It takes several minutes."
	@echo "  test_zarr	Run the MANDYOC tests with Zarr output (needs the zarr Python package)."
	@echo "  clear		Removes the files produced when building MANDYOC."
	@echo ""

all: $(MANDYOC)

install: $(MANDYOC)
	install $< $(INSTALL_PATH)/mandyoc

test: all
	@echo -e "\nRunning MANDYOC tests.\nIt will take several minutes to complete all tests.\n"
	MANDYOC="$(shell pwd)/${MANDYOC}" MPIEXEC="${MPIEXEC}" bash ./tests/run_tests.sh

# [jopmas/Claude] The same scenarios, comparing the Zarr stores with the expected results
test_zarr: all
	@echo -e "\nRunning MANDYOC tests with Zarr output.\nIt will take several minutes to complete all tests.\n"
	MANDYOC="$(shell pwd)/${MANDYOC}" MPIEXEC="${MPIEXEC}" bash ./tests/run_tests_zarr.sh

clear:
	rm -f $(SRC)/*.o
	rm -rf $(BUILDDIR)

clean:: clear

%.o: %.cpp
	${PCC} -DGIT_VERSION="\"${GIT_VERSION}\"" -Wall -fdiagnostics-color -c $< -o $@ ${INCFLAGS}

$(BUILDDIR):
	mkdir $@

# [jopmas/Claude] Link with PETSc's C++ linker: zarr_output.cpp and hdf5_output.cpp
# use the C++ standard library, which the C linker (CLINKER) does not pull in.
$(MANDYOC): ${OBJECTS} | $(BUILDDIR)
	${CXXLINKER} -o $@ ${OBJECTS} ${PETSC_LIB} ${ZARR_LIBS}

