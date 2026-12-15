#build code for GPUs (yes, no)
BUILD_GPU = yes
#build unit tests (yes, no)
BUILD_TEST = no
#build Python bindings (yes, no)
BUILD_PYTHON = no

#additional options
#enable nifti support (yes, no)
WITH_NIFTI = yes
#enable pnetcdf support (yes, no)
WITH_PNETCDF = no
#enable double precision (yes, no)
WITH_DOUBLE = no
#enable debugging information (yes, no)
WITH_DEBUG = no

WITH_DEVELOP = no

#MPI is CUDA-aware (yes, no; GPU build only): the ranks exchange their data (FFT, interpolation)
#in GPU memory; with no, through host memory (the same default as deps/makefile)
WITH_CUDA_MPI = yes

#BUILD_TARGET = POWER9
#GPU_VERSION = 70
#CPP_VERSION = c++11
CPP_VERSION = c++14


include config.mk
include filelist.mk

# header dependencies: the compilers write <object>.d next to each object file, so that
# changing a header rebuilds every object that includes it (included at the end of this
# file, so that 'all' stays the default goal)
DEPFLAGS = -MMD -MP -MF $@.d -MT $@

all: .PRIMARY $(BINS)
	@echo "================================================================================"
	@echo "writing cache"
	@echo $(CACHE) > make.cache
	@echo "done"
	@echo "================================================================================"

.PRIMARY: config
	@echo "Building"
	@echo "================================================================================"

# run all unit test groups: make BUILD_TEST=yes test
# TEST_LAUNCH starts each run, e.g. on Slurm: TEST_LAUNCH="srun --overlap -n 1 --mpi=pmix"
# (-n 2 or more tests the multi-rank code paths); TEST_ARGS are passed to every run,
# e.g. TEST_ARGS="--grid-size 64"
TEST_GROUPS = interpolation forward trajectory gradient hessian regularization differentiation spectral \
              jacobian registration
TEST_LAUNCH ?=
TEST_ARGS ?=
TEST_LOG_DIR = $(BUILD_DIR)/test-logs

# unit test of the command line option table; needs only a C++ compiler (no PETSc, MPI or
# CUDA), e.g. 'make test-options CXX=c++' on a laptop
$(BUILD_DIR)/testoptions: $(SRC_DIR)/OptionTable.cpp $(SRC_DIR)/UnitTests/TestOptionTable.cpp include/OptionTable.hpp
	-@$(MKDIR) $(dir $@)
	@echo linking $@
	@$(CXX) -std=$(CPP_VERSION) -O1 -Wall -Iinclude $(SRC_DIR)/OptionTable.cpp $(SRC_DIR)/UnitTests/TestOptionTable.cpp -o $@

test-options: $(BUILD_DIR)/testoptions
	@cd $(BUILD_DIR) && ./testoptions

# end-to-end tests of the command lines (claire, claire-tools, ...) on a small synthetic
# problem: exit codes, error messages, old and new option names, config files (needs a GPU;
# outputs and logs in $(BUILD_DIR)/test-cli); also part of 'make test'
test-cli: all
	@echo "running command line tests"
	@./scripts/test-cli.sh "$(BUILD_DIR)" "$(TEST_LAUNCH)"

# registrations, outputs and unit tests under compute-sanitizer, the memory checker of CUDA (needs
# a GPU; slower, not part of 'make test'): fails if a GPU kernel reads or writes outside its
# arrays; logs in $(BUILD_DIR)/test-memcheck
test-memcheck: all
	@echo "running memory checks (compute-sanitizer)"
	@./scripts/test-memcheck.sh "$(BUILD_DIR)" "$(TEST_LAUNCH)"

# test of the Python bindings (BUILD_PYTHON=yes; on the ranks of TEST_LAUNCH): registers images with
# pyclaire and checks the outputs and errors; also part of 'make test' if BUILD_PYTHON=yes. It runs
# in another folder and without LD_LIBRARY_PATH: _pyclaire.so must find lib/libclaire.so by its run path
TEST_PYTHON = (cd $(BUILD_DIR) && $(TEST_LAUNCH) python3 $(abspath scripts/test-pyclaire.py) \
              $(abspath $(LIB_DIR)))
ifeq ($(BUILD_PYTHON), yes)
test-python: all
	@echo "running Python test"
	@$(TEST_PYTHON)
else
test-python:
	$(error 'make test-python' needs the Python bindings; run 'make BUILD_PYTHON=yes test-python')
endif

ifeq ($(BUILD_TEST), yes)
test: all test-options
	@mkdir -p $(TEST_LOG_DIR)
	@echo "running unit tests (logs in $(TEST_LOG_DIR))"
	@failed=""; \
	for t in $(TEST_GROUPS); do \
	  $(TEST_LAUNCH) $(BUILD_DIR)/claire-test $$t $(TEST_ARGS) > $(TEST_LOG_DIR)/$$t.log 2>&1; rc=$$?; \
	  summary=`grep "unit test summary" $(TEST_LOG_DIR)/$$t.log | sed 's/unit test summary: //'`; \
	  printf "  %-15s exit %d  %s\n" $$t $$rc "$$summary"; \
	  if [ $$rc -ne 0 ]; then failed="$$failed $$t"; fi; \
	done; \
	if [ -n "$$failed" ]; then echo "FAILED:$$failed"; else echo "all unit test groups passed"; fi; \
	echo "running command line tests"; \
	./scripts/test-cli.sh "$(BUILD_DIR)" "$(TEST_LAUNCH)" || failed="$$failed command-line"; \
	$(if $(filter yes,$(BUILD_PYTHON)),echo "running Python test"; $(TEST_PYTHON) || failed="$$failed python";) \
	if [ -n "$$failed" ]; then echo "FAILED:$$failed"; exit 1; fi
else
test:
	$(error 'make test' needs the unit tests; run 'make BUILD_TEST=yes test')
endif

$(BUILD_DIR)/%: $(OBJ_DIR)/$(APP_DIR)/%.o $(OBJS)
	-@$(MKDIR) $(dir $@)
ifdef VERBOSE
	$(CXX) $(addprefix -L,$(LIBRARIES)) $^ $(LDFLAGS) -o $@
else
	@echo linking $@
	@$(CXX) $(addprefix -L,$(LIBRARIES)) $^ $(LDFLAGS) -o $@
endif

# the soname makes the programs and _pyclaire.so (linked with lib/libclaire.so) load
# "libclaire.so" through their run path; without it they load "lib/libclaire.so", which is
# relative to the current folder, so they only started in the CLAIRE folder
$(LIB_DIR)/libclaire.so: $(CPU_OBJS) $(GPU_OBJS)
	-@$(MKDIR) $(dir $@)
	@echo "export LD_LIBRARY_PATH=$(abspath $(LIB_DIR)):\$$LD_LIBRARY_PATH" > env_source.sh
ifdef VERBOSE
	$(CXX) $(addprefix -L,$(LIBRARIES)) $^ $(subst -lclaire,,$(LDFLAGS)) -shared -Wl,-soname,libclaire.so -o $@
else
	@echo linking $@
	@$(CXX) $(addprefix -L,$(LIBRARIES)) $^ $(subst -lclaire,,$(LDFLAGS)) -shared -Wl,-soname,libclaire.so -o $@
endif

$(LIB_DIR)/_pyclaire.so: $(LIB_DIR)/libclaire.so $(SWIG_OBJS)
	-@$(MKDIR) $(dir $@)
ifdef VERBOSE
	$(CXX) $(addprefix -L,$(LIBRARIES)) $^ $(subst -lclaire,,$(LDFLAGS)) -lclaire -shared -o $@
else
	@echo linking $@
	@$(CXX) $(addprefix -L,$(LIBRARIES)) $^ $(subst -lclaire,,$(LDFLAGS)) -lclaire -shared -o $@
endif

$(OBJ_DIR)/%.co: %.cu
	-@$(MKDIR) $(dir $@)
ifdef VERBOSE
	$(NVCC) -ccbin $(CXX) $(NVCCFLAGS) $(addprefix -I,$(INCLUDES)) $< -o $@ $(DEPFLAGS)
else
	@echo building $@
	@$(NVCC) -ccbin $(CXX) $(NVCCFLAGS) $(addprefix -I,$(INCLUDES)) $< -o $@ $(DEPFLAGS)
endif

# the files that print the version (GIT_VERSION, see config.mk) are recompiled when it changes
# (e.g., after a git pull), and only then: the recipe rewrites the file only for a new version
VERSION_OBJS = $(filter %/RegOpt.o %/RegOptOptions.o %/RegToolsOpt.o %/BenchmarkOpt.o,$(CPU_OBJS))
$(VERSION_OBJS): $(OBJ_DIR)/version
$(OBJ_DIR)/version: FORCE
	-@$(MKDIR) $(dir $@)
	@echo '$(GIT_VERSION)' | cmp -s - $@ || echo '$(GIT_VERSION)' > $@
FORCE:

$(OBJ_DIR)/%.o: %.cpp
	-@$(MKDIR) $(dir $@)
ifdef VERBOSE
	$(CXX) $(CXXFLAGS) $(addprefix -I,$(INCLUDES)) $< -o $@ $(DEPFLAGS)
else
	@echo building $@
	@$(CXX) $(CXXFLAGS) $(addprefix -I,$(INCLUDES)) $< -o $@ $(DEPFLAGS)
endif

%_wrap.swig.cpp: %.i
ifdef VERBOSE
	swig -c++ -python -cppext swig.cpp $(addprefix -I,$(INCLUDES)) -outdir $(dir $^) $^
	-@$(MKDIR) $(LIB_DIR)
	mv $(basename $^).py $(LIB_DIR)/
else
	@echo building SWIG interface
	@swig -c++ -python -cppext swig.cpp $(addprefix -I,$(INCLUDES)) -outdir $(dir $^) $^
	-@$(MKDIR) $(LIB_DIR)
	@mv $(basename $^).py $(LIB_DIR)/
endif 

config:
	@echo "================================================================================"
	@echo "Options"
	@echo "================================================================================"
	@echo "BUILD_GPU:    $(BUILD_GPU); [yes, no]"
	@echo "BUILD_TEST:   $(BUILD_TEST); [yes, no]"
	@echo "BUILD_PYTHON: $(BUILD_PYTHON); [yes, no]"
	@echo "================================================================================"
	@echo "WITH_NIFTI:    $(WITH_NIFTI); [yes, no]"
	@echo "WITH_PNETCDF:  $(WITH_PNETCDF); [yes, no]"
	@echo "WITH_DOUBLE:   $(WITH_DOUBLE); [yes, no]"
	@echo "WITH_DEBUG:    $(WITH_DEBUG); [yes, no]"
	@echo "WITH_DEVELOP:  $(WITH_DEVELOP); [yes, no]"
	@echo "WITH_CUDA_MPI: $(WITH_CUDA_MPI); [yes, no]"
	@echo "================================================================================"
	@echo "BUILD_DIR:    $(BUILD_DIR)"
	@echo "================================================================================"
	@echo "CXX:           $(CXX)"
	@echo "NVCC:          $(NVCC)"
	@echo "================================================================================"
ifdef VERBOSE
	@echo "internal build options"
	@echo "================================================================================"
	@echo "BUILD_SHARED:  $(BUILD_SHARED); [yes, no]"
	@echo "BUILD_TARGET:  $(BUILD_TARGET); [POWER9, X86]"
	@echo "================================================================================"
	@echo "MPI_DIR:       $(MPI_DIR)"
	@echo "CUDA_DIR:      $(CUDA_DIR)"
	@echo "PETSC_DIR:     $(PETSC_DIR)"
	@echo "NIFTI_DIR:     $(NIFTI_DIR)"
	@echo "ZLIB_DIR:      $(ZLIB_DIR)"
	@echo "PNETCDF_DIR:   $(PNETCDF_DIR)"
	@echo "PYTHON_DIR:    $(PYTHON_DIR)"
	@echo "================================================================================"
	@echo "GPU_VERSION:   $(GPU_VERSION)"
	@echo "CPP_VERSION:   $(CPP_VERSION)"
	@echo "================================================================================"
endif
ifdef VVERBOSE
	@echo "APP_DIR:      $(APP_DIR)"
	@echo "SRC_DIR:      $(SRC_DIR)"
	@echo "OBJ_DIR:      $(OBJ_DIR)"
	@echo "LIB_DIR:      $(LIB_DIR)"
	@echo "EXSRC_DIR:    $(EXSRC_DIR)"
	@echo "================================================================================"
	@echo "CXX_FLAGS:    $(CXX_FLAGS)"
	@echo "NVCC_FLAGS:   $(NVCC_FLAGS)"
	@echo "LD_FLAGS:     $(LD_FLAGS)"
	@echo "================================================================================"
endif

clean:
	@echo "================================================================================"
	@echo "Cleaning up build"
	@echo "================================================================================"
	$(RM) -r $(LIB_DIR)
	$(RM) -r $(BUILD_DIR)
	$(RM) -r $(OBJ_DIR)
	$(RM) *~ */*~
	$(RM) make.cache
	@echo "================================================================================"

rebuild: | clean  all

.PHONY: config clean test test-options test-cli test-memcheck test-python

.PRECIOUS: %.o %.cpp $(OBJ_DIR)/%.o

# header dependencies written by the compilers (see DEPFLAGS)
-include $(shell find $(OBJ_DIR) -name '*.d' 2>/dev/null)
