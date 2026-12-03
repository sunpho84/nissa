#!/bin/bash
rm -f gauge_obs
cp ref/conf .

mpirun -np 1 ../../../build_cuda_opt/bin/generate ref/input

cat gauge_obs
cat ref/gauge_obs
