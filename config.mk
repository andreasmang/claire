#directories
override APP_DIR := ./apps
override SRC_DIR := ./src
override OBJ_DIR := ./obj
override LIB_DIR := ./lib
override EXSRC_DIR := ./3rdparty
INCLUDES = ./include ./deps/3rdparty

BUILD_DIR = ./bin

INCLUDES += $(EXSRC_DIR)

#programs
CXX = mpicxx
NVCC = nvcc
RM = rm -f
MKDIR = mkdir -p

LIBRARIES = $(LIB_DIR)
LDFLAGS += -fopenmp

#locate dependencies
MPI_DIR = $(abspath $(subst bin,,$(dir $(shell which $(CXX)))))
INCLUDES += $(MPI_DIR)/include
INCLUDES += $(MPI_DIR)/include/mpi
LIBRARIES += $(MPI_DIR)/lib

CXXFLAGS += -g $(CXX_FLAGS)
LDFLAGS += -g $(LD_FLAGS)

ifeq ($(WITH_DEVELOP), yes)
	CXXFLAGS += -DZEITGEIST -DWITH_DEVELOP
endif

ifeq ($(WITH_DEVELOP_EXTRA), yes)
	CXXFLAGS += -DZEITGEIST_DEV
endif

# CUDA-aware MPI: only in the GPU build (in the CPU build, REG_HAS_MPICUDA would select GPU code)
ifeq ($(BUILD_GPU)$(WITH_CUDA_MPI), yesyes)
	CXXFLAGS += -DREG_HAS_MPICUDA
endif

ifeq ($(BUILD_TARGET), POWER9)
	CXXFLAGS += -DREG_HAS_MPICUDA
	CXXFLAGS += -DPOWER9
endif

ifeq ($(BUILD_GPU), yes)
	ifeq ($(WITH_DOUBLE), yes)
$(error GPU build only supports single precision)
	endif
	CUDA_DIR = $(abspath $(subst bin,,$(dir $(shell which $(NVCC)))))
	INCLUDES += $(CUDA_DIR)/include
	LIBRARIES += $(CUDA_DIR)/lib
	LIBRARIES += $(CUDA_DIR)/lib64
	LDFLAGS += -lcuda -lcudart -lcufft -lcublas -lcusparse -lcusolver
	# -Wno-deprecated-gpu-targets: nvcc 12.9 warns for each file that it will stop compiling for
	# compute capability below 7.5 (V100: 7.0) in a future release (as for PETSc, deps/makefile)
	NVCCFLAGS += -Xcompiler "$(CXXFLAGS)" --std=$(CPP_VERSION) -O3 -c -Wno-deprecated-gpu-targets $(NVCC_FLAGS)
	CXXFLAGS += -DREG_HAS_CUDA
	CXXFLAGS += -DREG_FFT_CUDA
	ifeq ($(WITH_DEBUG),yes)
		CXXFLAGS += -DREG_DBG_CUDA
		LDFLAGS += -lnvToolsExt
	endif
	# GPU_VERSION: one compute capability (e.g., 80), or a comma-separated list for several
	# GPU types (e.g., 70,80,90; the container images), as for PETSc (deps/makefile)
	ifdef GPU_VERSION
		comma := ,
		CXXFLAGS += -DREG_GPU_VERSION=$(subst $(comma),_,$(GPU_VERSION))
		NVCCFLAGS += $(foreach v,$(subst $(comma), ,$(GPU_VERSION)),-gencode arch=compute_$(v),code=sm_$(v))
	endif
else
$(error This branch only supports GPU build)
endif

PETSC_DIR ?= ./deps/lib
#INCLUDES += $(PETSC_DIR)/include
#LIBRARIES += $(PETSC_DIR)/lib
INCLUDES += $(PETSC_DIR)/$(PETSC_ARCH_SINGLE)/include
LIBRARIES += $(PETSC_DIR)/$(PETSC_ARCH_SINGLE)/lib
LDFLAGS += -lpetsc -lf2clapack -lf2cblas

#python build needs shared library
BUILD_SHARED ?= no
ifeq ($(BUILD_PYTHON),yes)
	override BUILD_SHARED = yes
    # headers of Python and NumPy (for numpy.i), by default those of the python3 in the PATH
    ifndef PYTHON_DIR
        PYTHON_DIR := $(shell python3 -c "import sysconfig; print(sysconfig.get_paths()['include'])") \
                      $(shell python3 -c "import numpy; print(numpy.get_include())")
    endif
	INCLUDES += $(PYTHON_DIR)
endif

# the version (--version, logs): git describe, or without git (e.g., a release archive) the
# version in CITATION.cff; the makefile recompiles the files that print it when it changes
GIT_VERSION := $(shell git describe --abbrev=4 --always --tags 2>/dev/null)
ifeq ($(GIT_VERSION),)
	GIT_VERSION := $(shell sed -n 's/^version: *//p' CITATION.cff 2>/dev/null)
endif
CXXFLAGS += -DGIT_VERSION=$(GIT_VERSION)

# -Wformat-security: a message as the format string (a % in it); on by default in the GCC of Ubuntu
CXXFLAGS += -Wall -Wformat-security -Wno-unused-function -c -std=$(CPP_VERSION)

ifeq ($(WITH_DEBUG), yes)
	CXXFLAGS += -g
else
	CXXFLAGS += -O3
	#CXXFLAGS += -march=native
	CXXFLAGS += -fopenmp
endif

#link ACCFFT and FFTW if not building for GPUs
ifneq ($(BUILD_GPU), yes)
	FFTW_DIR ?= ./
	ACCFFT_DIR ?= ./
	INCLUDES += $(FFTW_DIR)/include
	INCLUDES += $(ACCFFT_DIR)/include
	LIBRARIES += $(FFTW_DIR)/lib
	LIBRARIES += $(ACCFFT_DIR)/lib
	LDFLAGS += -lfftw3_threads -lfftw3 -laccfft -laccfft_utils
	ifneq ($(WITH_DOUBLE), yes)
		LDFLAGS += -lfftw3f_threads -lfftw3f
	endif
endif

ifeq ($(BUILD_SHARED), yes)
	CXXFLAGS += -fPIC
	#LDFLAGS += -shared
endif

ifeq ($(WITH_NIFTI), yes)
	CXXFLAGS += -DREG_HAS_NIFTI
	NIFTI_DIR ?= ./deps/lib
	ZLIB_DIR ?= ./
	INCLUDES += $(NIFTI_DIR)/include/nifti
	LIBRARIES += $(NIFTI_DIR)/lib
	LIBRARIES += $(ZLIB_DIR)/lib
	LDFLAGS += -lnifticdf -lniftiio -lznz -lz
endif

ifeq ($(WITH_PNETCDF), yes)
	CXXFLAGS += -DREG_HAS_PNETCDF
	PNETCDF_DIR ?= ./deps/lib
	INCLUDES += $(PNETCDF_DIR)/include/
	LIBRARIES += $(PNETCDF_DIR)/lib/
	LDFLAGS += -lpnetcdf
endif

ifeq ($(BUILD_SHARED),yes)
	# the run path lets the programs and pyclaire find lib/libclaire.so without LD_LIBRARY_PATH
	LDFLAGS += -lclaire -Wl,-rpath,$(abspath $(LIB_DIR))
endif

# settings of the build (saved in make.cache by 'all'). If they differ from the last build,
# the old build files are removed while make reads the makefiles, before anything is compiled.
# (A 'clean' prerequisite is not enough: in parallel builds make has already seen the old
# objects and treats them as up to date after they are deleted.) The settings name the
# operating system and the compilers, not the host, so a job on another node of the same
# cluster reuses the build.
CACHE = "$(BUILD_GPU) $(BUILD_TEST) $(BUILD_PYTHON) $(WITH_NIFTI) $(WITH_PNETCDF) $(WITH_DOUBLE) $(WITH_DEBUG) $(WITH_DEVELOP) $(WITH_CUDA_MPI) $(BUILD_SHARED) $(BUILD_TARGET) $(GPU_VERSION) $(CPP_VERSION) $(shell uname -sm) $(shell command -v $(CXX)) $(shell command -v $(NVCC))"

OLD_CACHE = "$(shell cat make.cache 2>/dev/null)"

# goals that compile nothing do not remove the build
NO_BUILD_GOALS = clean config test-options
ifneq ($(strip $(OLD_CACHE)), $(strip $(CACHE)))
ifneq ($(filter-out $(NO_BUILD_GOALS),$(or $(MAKECMDGOALS),all)),)
$(info build settings changed: removing old build files)
$(shell $(RM) -r $(LIB_DIR) $(BUILD_DIR) $(OBJ_DIR) make.cache)
endif
endif
