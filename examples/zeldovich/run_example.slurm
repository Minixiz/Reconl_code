#!/bin/bash -l
# Zel'dovich example: 256^3 particles, L = 1000 Mpc/h, G = 256 (3.9 Mpc/h cells), both schemes. Minutes on one node.
# Edit the partition/account lines and the module and Python setup for your machine, then: sbatch run_example.slurm
#SBATCH -J reconl_example
#SBATCH --nodes 1
#SBATCH --ntasks 64
#SBATCH --cpus-per-task 1
#SBATCH -t 00:30:00
#SBATCH -o reconl_example.%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
PY=${PY:-python3}                       # a Python with numpy, scipy, numba, h5py
export NUMBA_NUM_THREADS=${SLURM_NTASKS} OMP_NUM_THREADS=1
[ -d data ] || $PY make_zeldovich.py --n 256 --box 1000 --out data
for s in fv fd; do $PY -m reconl config_$s.py; done
$PY check_example.py output_fv output_fd
