# PETSc 3.21.0 is tested with CUDA 12.9 (the code needs PETSc >= 3.17)
BUILD_PETSC   = 3.21.0
# the CLAIRE makefile builds with nifti by default (WITH_NIFTI = yes)
BUILD_NIFTI   = yes
BUILD_PNETCDF = no
BUILD_ACCFFT  = no

BUILD_GPU     = yes
BUILD_DEBUG   = no
BUILD_DOUBLE  = no

WITH_CUDA_MPI = yes
WITH_PETSC_OPTS =

WITH_BATCH = no

BUILD_DIR = $(PWD)/lib

GPU_VERSION =

CC = mpicc
CXX = mpicxx
MPICC = mpicc
MPICXX = mpicxx
NVCC = nvcc

ifneq ($(BUILD_PETSC), no)
	TARGETS += petsc
endif

ifneq ($(BUILD_NIFTI), no)
	TARGETS += nifti
endif

ifneq ($(BUILD_PNETCDF), no)
	TARGETS += pnetcdf
endif

PETSC_OPTIONS += --with-mkl_sparse=0
PETSC_OPTIONS += --download-f2cblaslapack
PETSC_OPTIONS += --with-fortran-bindings=0
PETSC_OPTIONS += --with-valgrind=0
PETSC_OPTIONS += --with-c2html=0
PETSC_OPTIONS += --with-64-bit-indices
PETSC_OPTIONS += --with-x=0
PETSC_OPTIONS += --with-fc=0
PETSC_OPTIONS += --with-ssl=0
PETSC_OPTIONS += --COPTFLAGS='-O3'
PETSC_OPTIONS += --CXXOPTFLAGS='-O3'
PETSC_OPTIONS += --with-precision=single
PETSC_OPTIONS += --with-cc=$(CC)
PETSC_OPTIONS += --with-cxx=$(CXX)
PETSC_OPTIONS += --with-shared=1

# WITH_CUDA_MPI: -use_gpu_aware_mpi is a PETSc runtime option (passing it to configure
# has no effect); with WITH_CUDA_MPI=no, env_source.sh sets it via PETSC_OPTIONS

ifeq ($(WITH_BATCH), yes)
	PETSC_OPTIONS += --with-batch=1
endif

NIFTI_OPTIONS += -DCMAKE_CXX_COMPILER=$(CXX)
NIFTI_OPTIONS += -DCMAKE_C_COMPILER=$(CC)
NIFTI_OPTIONS += -Wno-dev
NIFTI_OPTIONS += -DBUILD_SHARED_LIBS:BOOL=ON

PNETCDF_OPTIONS += --disable-fortran
PNETCDF_OPTIONS += --enable-netcdf4
PNETCDF_OPTIONS += --with-netcdf4=$(BUILD_DIR)

NETCDF_OPTIONS += --disable-shared

CURL_OPTIONS += --enable-ldap


ifeq ($(BUILD_GPU), yes)
	# CUDA toolkit: $(CUDA_HOME) if set (most module systems), else derived from nvcc
	CUDA_DIR ?= $(if $(CUDA_HOME),$(CUDA_HOME),$(abspath $(dir $(shell command -v $(firstword $(NVCC))))/..))
ifeq ($(wildcard $(CUDA_DIR)/include/cuda_runtime.h),)
$(error CUDA toolkit not found (CUDA_DIR=$(CUDA_DIR)); load a CUDA module or set CUDA_DIR)
endif
	PETSC_ARCH = gpu
	PETSC_OPTIONS += --with-cuda=1
#	PETSC_OPTIONS += --download-cusp=yes
	PETSC_OPTIONS += --CUDAOPTFLAGS='-O3'
	# -Wno-deprecated-gpu-targets: CUDA >= 12.9 warns about old default GPU targets on
	# every call, and PETSc's configure treats any compiler message as a failed check
	PETSC_OPTIONS += --with-cudac='$(NVCC) -Wno-deprecated-gpu-targets -ccbin=$(CXX)'
	# Give PETSc the headers and libraries explicitly: CUDA >= 12.9 no longer ships
	# libnvToolsExt, which PETSc links by default. include/nvtx3 (listed first) holds the
	# header-only NVTX that needs no library; it exists in CUDA 11 and 12.
	PETSC_OPTIONS += --with-cuda-include='[$(CUDA_DIR)/include/nvtx3,$(CUDA_DIR)/include]'
	PETSC_OPTIONS += --with-cuda-lib='[-L$(CUDA_DIR)/lib64,-lcudart,-lcufft,-lcublas,-lcusparse,-lcusolver,-lcurand,-L$(CUDA_DIR)/lib64/stubs,-lcuda]'
# without GPU_VERSION, PETSc detects the GPU itself (configure must then run on a GPU node)
ifdef GPU_VERSION
	PETSC_OPTIONS += --with-cuda-arch=$(GPU_VERSION)
endif
else
	PETSC_ARCH =cpu
	PETSC_OPTIONS += --with-cuda=0
endif

ifeq ($(BUILD_DOUBLE), yes)
	PETSC_ARCH :=$(PETSC_ARCH)_double
else
	PETSC_ARCH :=$(PETSC_ARCH)_single
endif

ifeq ($(BUILD_DEBUG), yes)
	PETSC_ARCH :=$(PETSC_ARCH)_debug
	PETSC_OPTIONS += --with-debugging=1
else
	PETSC_OPTIONS += --with-debugging=0
endif

PETSC_OPTIONS += $(WITH_PETSC_OPTS)

BASE_DIR=$(PWD)

all: config $(TARGETS)
	@echo "================================================================================"
	@echo "done"
	@echo "================================================================================"

config:
	@echo "export LD_LIBRARY_PATH=$(BUILD_DIR)/lib:\$$LD_LIBRARY_PATH" > env_source.sh
ifneq ($(WITH_CUDA_MPI), yes)
	@echo "export PETSC_OPTIONS=\"-use_gpu_aware_mpi 0 \$$PETSC_OPTIONS\"" >> env_source.sh
endif
	@echo "================================================================================"
	@echo "options"
	@echo "================================================================================"
	@echo "build PETSc:      $(BUILD_PETSC)"
	@echo "build NIFTI:      $(BUILD_NIFTI)"
	@echo "build PNETCDF:    $(BUILD_PNETCDF)"
	@echo "================================================================================"
	@echo "build with DEBUG:          $(BUILD_DEBUG)"
	@echo "build with DOUBLE:         $(BUILD_DOUBLE)"
	@echo "build with batch system:   $(WITH_BATCH)"
	@echo "build with CUDA-aware MPI: $(WITH_CUDA_MPI)"
	@echo "build for GPU:             $(BUILD_GPU)"
	@echo "build with DEBUG:          $(BUILD_DEBUG)"
	@echo "build directory:           $(BUILD_DIR)"
	@echo "================================================================================"
	@echo "using CC:   $(CC)"
	@echo "using CXX:  $(CXX)"
	@echo "using NVCC: $(NVCC)"
	@echo "using CUDA: $(CUDA_DIR)"
	@echo "================================================================================"

petsc: petsc-lite-$(BUILD_PETSC).tar.gz
	@echo "================================================================================"
	@echo "building PETSc: $(BUILD_PETSC)"
	@echo "configure with: $(PETSC_OPTIONS)"
	@echo "================================================================================"
	cd $(BASE_DIR)
	rm -rf $(BUILD_DIR)/src/petsc
	mkdir -p $(BUILD_DIR)/src/petsc
	tar -xzf petsc-lite-$(BUILD_PETSC).tar.gz -C $(BUILD_DIR)/src/petsc --strip-components=1
	@echo "================================================================================"
	cd $(BUILD_DIR)/src/petsc; ./configure --prefix=$(BUILD_DIR) $(PETSC_OPTIONS) PETSC_DIR=$(BUILD_DIR)/src/petsc PETSC_ARCH=$(PETSC_ARCH)
	@echo "================================================================================"
	cd $(BUILD_DIR)/src/petsc; make PETSC_DIR=$(BUILD_DIR)/src/petsc PETSC_ARCH=$(PETSC_ARCH) all
	cd $(BUILD_DIR)/src/petsc; make PETSC_DIR=$(BUILD_DIR)/src/petsc PETSC_ARCH=$(PETSC_ARCH) install
	@echo "================================================================================"
	@echo "export PETSC_DIR=$(BUILD_DIR)" >> env_source.sh

petsc-lite-$(BUILD_PETSC).tar.gz:
	@echo "================================================================================"
	@echo "download PETSc Lite $(BUILD_PETSC)"
	cd $(BASE_DIR)
	wget https://web.cels.anl.gov/projects/petsc/download/release-snapshots/petsc-lite-${BUILD_PETSC}.tar.gz
	@echo "================================================================================"
	
nifti: nifticlib-2.0.0.tar.gz
	@echo "================================================================================"
	@echo "building NIFTI"
	@echo "configure with: $(NIFTI_OPTIONS)"
	@echo "================================================================================"
	cd $(BASE_DIR)
	rm -rf $(BUILD_DIR)/src/nifti
	mkdir -p $(BUILD_DIR)/src/nifti
	tar -xzf nifticlib-2.0.0.tar.gz -C $(BUILD_DIR)/src/nifti --strip-components=1
	@echo "================================================================================"
	cd $(BUILD_DIR)/src/nifti; cmake -DCMAKE_INSTALL_PREFIX=$(BUILD_DIR) $(NIFTI_OPTIONS)
	@echo "================================================================================"
	cd $(BUILD_DIR)/src/nifti; make
	cd $(BUILD_DIR)/src/nifti; make install
	@echo "================================================================================"
	@echo "export NIFTI_DIR=$(BUILD_DIR)" >> env_source.sh
	
nifticlib-2.0.0.tar.gz:
	@echo "================================================================================"
	@echo "download Nifti C Lib"
	cd $(BASE_DIR)
	wget http://downloads.sourceforge.net/project/niftilib/nifticlib/nifticlib_2_0_0/nifticlib-2.0.0.tar.gz
	@echo "================================================================================"

pnetcdf: pnetcdf-1.12.2.tar.gz netcdf
	@echo "================================================================================"
	@echo "building PNETCDF"
	@echo "configure with: $(PNETCDF_OPTIONS)"
	@echo "================================================================================"
	cd $(BASE_DIR)
	rm -rf $(BUILD_DIR)/src/pnetcdf
	mkdir -p $(BUILD_DIR)/src/pnetcdf
	tar -xzf pnetcdf-1.12.2.tar.gz -C $(BUILD_DIR)/src/pnetcdf --strip-components=1
	@echo "================================================================================"
	cd $(BUILD_DIR)/src/pnetcdf; ./configure --prefix=$(BUILD_DIR) $(PNETCDF_OPTIONS)
	@echo "================================================================================"
	cd $(BUILD_DIR)/src/pnetcdf; make -j && make install
	@echo "================================================================================"
	@echo "export PNETCDF_DIR=$(BUILD_DIR)" >> env_source.sh

pnetcdf-1.12.2.tar.gz:
	@echo "================================================================================"
	@echo "download PNETCDF Lib"
	cd $(BASE_DIR)
	wget https://parallel-netcdf.github.io/Release/pnetcdf-1.12.2.tar.gz
	@echo "================================================================================"

netcdf: netcdf-c-4.8.0.tar.gz hdf5
	@echo "================================================================================"
	@echo "building NETCDF-C"
	@echo "configure with: $(NETCDF_OPTIONS)"
	@echo "================================================================================"
	cd $(BASE_DIR)
	rm -rf $(BUILD_DIR)/src/netcdf
	mkdir -p $(BUILD_DIR)/src/netcdf
	tar -xzf netcdf-c-4.8.0.tar.gz -C $(BUILD_DIR)/src/netcdf --strip-components=1
	@echo "================================================================================"
	cd $(BUILD_DIR)/src/netcdf; ./configure --prefix=$(BUILD_DIR) $(NETCDF_OPTIONS) LDFLAGS=-L$(BUILD_DIR)/lib CPPFLAGS=-I$(BUILD_DIR)/include LIBS=-ldl CC=$(CC)
	@echo "================================================================================"
	cd $(BUILD_DIR)/src/netcdf; make -j8; make install
	@echo "================================================================================"
	@echo "export NETCDF_DIR=$(BUILD_DIR)" >> env_source.sh
	
netcdf-c-4.8.0.tar.gz:
	@echo "================================================================================"
	@echo "download NETCDF-C Lib"
	cd $(BASE_DIR)
	wget https://www.unidata.ucar.edu/downloads/netcdf/ftp/netcdf-c-4.8.0.tar.gz
	@echo "================================================================================"
	
hdf5: CMake-hdf5-1.8.22.tar.gz curl
	@echo "================================================================================"
	@echo "building HDF5"
	@echo "configure with: $(HDF5_OPTIONS)"
	@echo "================================================================================"
	cd $(BASE_DIR)
	rm -rf $(BUILD_DIR)/src/hdf5
	mkdir -p $(BUILD_DIR)/src/hdf5
	tar -xzf CMake-hdf5-1.8.22.tar.gz -C $(BUILD_DIR)/src/hdf5/ --strip-components=2
	@echo "================================================================================"
	cd $(BUILD_DIR)/src/hdf5/; ctest -S HDF5config.cmake,BUILD_GENERATOR=Unix,INSTALLDIR=$(BUILD_DIR),MPI=true -C Release -V -O hdf5.log
	@echo "================================================================================"
	cd $(BUILD_DIR)/src/hdf5/build; make install
	cd $(BUILD_DIR)/src/hdf5/build/ZLIB-prefix/src/ZLIB-build; make install
	cd $(BUILD_DIR)/src/hdf5/build/SZIP-prefix/src/SZIP-build; make install
	@echo "================================================================================"
	@echo "export HDF5_DIR=$(BUILD_DIR)" >> env_source.sh
	
CMake-hdf5-1.8.22.tar.gz:
	@echo "================================================================================"
	@echo "download HDF5 Lib"
	cd $(BASE_DIR)
	wget https://support.hdfgroup.org/ftp/HDF5/releases/hdf5-1.8/hdf5-1.8.22/src/CMake-hdf5-1.8.22.tar.gz
	@echo "================================================================================"
	
curl: curl-7.76.1.tar.gz
	@echo "================================================================================"
	@echo "building CURL"
	@echo "configure with: $(CURL_OPTIONS)"
	@echo "================================================================================"
	cd $(BASE_DIR)
	rm -rf $(BUILD_DIR)/src/curl
	mkdir -p $(BUILD_DIR)/src/curl
	tar -xzf curl-7.76.1.tar.gz -C $(BUILD_DIR)/src/curl --strip-components=1
	@echo "================================================================================"
	cd $(BUILD_DIR)/src/curl; ./configure --prefix=$(BUILD_DIR) $(CURL_OPTIONS)
	@echo "================================================================================"
	cd $(BUILD_DIR)/src/curl; make -j
	cd $(BUILD_DIR)/src/curl; make install
	@echo "================================================================================"
	@echo "export CURL_DIR=$(BUILD_DIR)" >> env_source.sh
	
curl-7.76.1.tar.gz:
	@echo "================================================================================"
	@echo "download CURL Lib"
	cd $(BASE_DIR)
	wget https://curl.se/download/curl-7.76.1.tar.gz
	@echo "================================================================================"
	

.PHONY: config
