#!/usr/bin/env bash

set -e # exit on first error
set -u # Treat unset variables as error
set -x # echo commands

esp=ESP

rm -rf include lib udc pyESP/py*

cp -r ${esp}/EngSketchPad/pyESP/pyCAPS pyESP
cp ${esp}/EngSketchPad/src/CAPS/udunits/*.xml pyESP/pyCAPS
patch -p1 < pycaps.patch
cp -r ${esp}/EngSketchPad/pyESP/pyEGADS pyESP
patch -p1 < pyEGADS.patch
cp -r ${esp}/EngSketchPad/pyESP/pyOCSM pyESP

mkdir -p lib
cp ${esp}/OpenCASCADE-*/lib/lib* lib
# MIT ships libTK* without a search path; give them libegads' so their own dependencies resolve.
# patchelf 0.12 (EPEL 8) and 0.18 (Ubuntu 24.04) corrupt MIT's 8.0.1 libTK*; 0.19.3 does not.
patchelf_version=$(patchelf --version 2>/dev/null | awk '{print $2}')
printf '0.19\n%s\n' "${patchelf_version:-0}" | sort -V -C || { echo "stage.sh needs patchelf 0.19 or newer" >&2; exit 1; }
patchelf --force-rpath --set-rpath '$ORIGIN:$ORIGIN/../lib' lib/libTK*.so*

export ESP_ROOT=${PWD}/ESP/EngSketchPad
export ESP_ARCH=LINUX64
export CASREV=8.0
export CASROOT=${PWD}/ESP/OpenCASCADE-${CASREV}.1

export RPATH=-Wl,-rpath='$$ORIGIN:$$ORIGIN/../lib',--disable-new-dtags

( cd ${esp}/EngSketchPad/src/EGADS/src && \
  make clean && \
  make -j ${ESP_ROOT}/lib/libegads.so RPATH=\'${RPATH}\' )
( cd ${esp}/EngSketchPad/src/CAPS/src && \
  make clean && \
  make -j ${ESP_ROOT}/lib/libcaps.so RPATH=\'${RPATH}\' )
( cd ${esp}/EngSketchPad/src/OpenCSM && \
  make clean && \
  make -j ${ESP_ROOT}/lib/libocsm.so RPATH=\'${RPATH}\' )
( cd PlugIn/EdgeAttr && \
  make clean && \
  make RPATH=\'${RPATH}\' )

cp ${esp}/EngSketchPad/lib/* lib
cp -r ${esp}/EngSketchPad/include include
cp -r ${esp}/OpenCASCADE-*/include/opencascade include/opencascade
cp -r ${esp}/EngSketchPad/udc udc
