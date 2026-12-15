# CLAIRE with CUDA 12.9, Open MPI (CUDA-aware), PETSc, nifticlib and PnetCDF, for the GPU types in
# GPU_VERSION (container/build.sh). Build from the root of the repository:
#   docker build -f container/Dockerfile -t claire .
# Run (see doc/README-INSTALL.md#container):
#   docker run --rm --gpus all -v "$PWD":/data -w /data claire claire --synthetic 0
# The same steps as container/claire.def (Apptainer).

ARG CUDA_VERSION=12.9.1
ARG OS=ubuntu24.04

FROM nvidia/cuda:${CUDA_VERSION}-devel-${OS} AS build
# the GPU types (compute capabilities, e.g. --build-arg GPU_VERSION=80,90); default: container/build.sh
ARG GPU_VERSION
COPY apps /opt/claire/src/apps
COPY include /opt/claire/src/include
COPY src /opt/claire/src/src
COPY deps/makefile /opt/claire/src/deps/makefile
COPY deps/3rdparty /opt/claire/src/deps/3rdparty
COPY makefile config.mk filelist.mk CITATION.cff /opt/claire/src/
COPY container/build.sh /opt/claire/src/container/build.sh
RUN GPU_VERSION=${GPU_VERSION} bash /opt/claire/src/container/build.sh build

FROM nvidia/cuda:${CUDA_VERSION}-runtime-${OS}
COPY container/build.sh /opt/claire/build.sh
RUN bash /opt/claire/build.sh runtime && rm /opt/claire/build.sh
COPY --from=build /opt/openmpi /opt/openmpi
COPY --from=build /opt/claire/bin /opt/claire/bin
COPY --from=build /opt/claire/lib /opt/claire/lib
COPY --from=build /opt/claire/deps/lib /opt/claire/deps/lib
COPY doc/data /opt/claire/data
COPY LICENSE /opt/claire/LICENSE
ENV PATH=/opt/claire/bin:/opt/openmpi/bin:${PATH} \
    LD_LIBRARY_PATH=/opt/claire/lib:/opt/claire/deps/lib:/opt/openmpi/lib:${LD_LIBRARY_PATH} \
    PYTHONPATH=/opt/claire/lib \
    OMPI_ALLOW_RUN_AS_ROOT=1 \
    OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
WORKDIR /data
