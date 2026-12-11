#!/bin/sh
# Rebuild both engines.  usage: build_wasm.sh <prodigal-2.6.3 dir> <muscle3-3.8.1551 dir> <output dir>
set -e
H=$(cd "$(dirname "$0")" && pwd)
F="-O3 --no-entry -s MODULARIZE=1 -s ALLOW_MEMORY_GROWTH=1 -s EXIT_RUNTIME=1 -s FORCE_FILESYSTEM=1 -s TOTAL_STACK=5242880 -s EXPORTED_FUNCTIONS=['_run_tool','_malloc'] -s EXPORTED_RUNTIME_METHODS=['FS','ccall','stackAlloc','allocateUTF8OnStack','setValue'] -s ENVIRONMENT=web,worker,node"
T=$(mktemp -d)
for f in bitmap dprog gene metagenomic node sequence training; do emcc -O3 -c "$1/$f.c" -o "$T/$f.o"; done
emcc -O3 -Dmain=tool_main -c "$1/main.c" -o "$T/main.o"
emcc -O3 -c "$H/shim.c" -o "$T/shim.o"
emcc $F -s EXPORT_NAME=createProdigal -s INITIAL_MEMORY=67108864 "$T"/*.o -lm -o "$3/prodigal.js"
rm "$T"/*.o
for f in "$2"/*.cpp; do
  n=$(basename "$f" .cpp); D=""; [ "$n" = main ] && D="-Dmain=tool_main"
  em++ -O3 -w -DNDEBUG -fexceptions $D -c "$f" -o "$T/$n.o"
done
em++ -O3 -fexceptions -c "$H/shim.cpp" -o "$T/zz_shim.o"
em++ -fexceptions $F -s EXPORT_NAME=createMuscle "$T"/*.o -o "$3/muscle.js"
rm -rf "$T"
