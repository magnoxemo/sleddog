#!/bin/bash
# h/p/CRAM sweep for the 1D iron benchmark. run from build/benchmark.
BIN=./one_d_iron; CHAIN=../../test_files/chain_endfb81_thermal.xml
OUT=../../benchmark/results; mkdir -p $OUT/profiles

for c in 16 48; do for n in 1 2 4 8 16 32 64; do for p in $(seq 0 14); do
  echo "$BIN $CHAIN $n $p $c $OUT/profiles/n${n}_p${p}_c${c}.csv 20 | grep RESULT"
done; done; done | xargs -P 14 -I{} bash -c "{}" > $OUT/sweep.txt
