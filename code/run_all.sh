#!/bin/sh
# Regenerates every file in ../data from the programs in this directory (about 30 s on one core).
set -e
cd "$(dirname "$0")"
cc -O2 -o survival survival.c -lm
cc -O2 -o pasim pasim.c -lm
python3 params.py > ../data/params.txt
( ./survival 2 8 0.01 20 30 40 50 60 80 100 160 320 640 1280
  ./survival 2 8 0.02 80 320 1280
  ./survival 3 1 0.01 20 40 80 160 320 640 1280
  ./survival 2 1 0.01 40 80 160 320 640 1280 ) > ../data/survival_shoot.txt
python3 extrapolate.py ../data/survival_shoot.txt > ../data/survival_extrapolation.txt
( ./pasim d 2 8 0.114835622795748 12 21 16 20261208
  ./pasim a 2 8 0.114835622795748 12 21 16 20261209 ) > ../data/pasim_pc.txt
rm -f survival pasim
