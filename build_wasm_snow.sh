#!/bin/bash
# Build the Kobayashi snowflake (phase-field) WASM demo.
set -e; cd "$(dirname "$0")"
EMSDK="${EMSDK:-/c/prog/emsdk/emsdk}"
export EM_CONFIG="$EMSDK/.emscripten"
export PATH="$EMSDK/upstream/emscripten:$EMSDK/upstream/bin:$EMSDK/node/22.16.0_64bit/bin:$EMSDK/python/3.13.3_64bit:$PATH"
OUT="${OUT:-wasmdist}"; mkdir -p "$OUT"
emcc -O3 -std=c++17 wasm_snow.cpp \
  -sMODULARIZE=1 -sEXPORT_NAME=createSnow -sENVIRONMENT=web -sALLOW_MEMORY_GROWTH=1 \
  -sEXPORTED_FUNCTIONS=_snow_init,_snow_n,_snow_steps,_snow_set_J,_snow_set_alpha,_snow_set_delta,_snow_set_K,_snow_set_ebar,_snow_set_theta0,_snow_step,_snow_render,_snow_solid,_malloc,_free \
  -sEXPORTED_RUNTIME_METHODS=cwrap,HEAPU8 \
  -o "$OUT/snow.js"
echo "built $OUT/snow.js (+.wasm)"
