#!/bin/bash
set -e

SCRIPT_DIR=$(realpath $(dirname ${BASH_SOURCE[0]}))
WALBERLA_ROOT=$(realpath ${SCRIPT_DIR}/../..)

TMP=${SCRIPT_DIR}/.tmp
WALBERLA_BUILD=${TMP}/walberla-build
PROJECT=${TMP}/project
INSTALL_PREFIX=${TMP}/prefix

rm -rf ${TMP}
mkdir ${TMP}

#   Build and install waLBerla
cmake -S ${WALBERLA_ROOT} -B ${WALBERLA_BUILD} \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX=${INSTALL_PREFIX} \
        -DWALBERLA_BUILD_WITH_OPENMP=${OPENMP:-ON} \
        -DWALBERLA_BUILD_WITH_CUDA=${CUDA:-OFF} \
        -DWALBERLA_BUILD_WITH_HIP=${HIP:-OFF} \
        -DWALBERLA_BUILD_WITH_METIS=${METIS:-ON} \
        -DWALBERLA_BUILD_WITH_PARMETIS=${PARMETIS:-ON} \
        -DWALBERLA_BUILD_WITH_OPENMESH=${OPENMESH:-ON} \
        -DWALBERLA_BUILD_WITH_PYTHON=ON \
        -DWALBERLA_BUILD_WITH_CODEGEN=ON \
        -DWALBERLA_ENABLE_V8CORE=ON \
        -DWALBERLA_ENABLE_SWEEPGEN=ON \
        -DWALBERLA_BUILD_TESTS=OFF \
        -DWALBERLA_BUILD_BENCHMARKS=OFF \
        -DWALBERLA_BUILD_TUTORIALS=OFF \
        -DWALBERLA_BUILD_SHOWCASES=OFF \
        -DWALBERLA_BUILD_TOOLS=OFF \
        -DWALBERLA_BUILD_EXAMPLES=OFF \
        -DWALBERLA_USE_FETCHCONTENT=OFF

cmake --build ${WALBERLA_BUILD} --target install -j
rm -rf ${WALBERLA_BUILD}  # Make sure all build artefacts are purged

#   Prepare the test project
mkdir -p ${PROJECT}
cp ${SCRIPT_DIR}/CMakeLists.txt ${PROJECT}/CMakeLists.txt
ln -s ${WALBERLA_ROOT}/apps/examples ${PROJECT}/examples

#   Build the test project
cmake -S ${PROJECT} -B ${PROJECT}/build -DCMAKE_PREFIX_PATH=${INSTALL_PREFIX}
cmake --build ${PROJECT}/build -j

#   Run tests
ctest --test-dir ${PROJECT}/build --output-on-failure
