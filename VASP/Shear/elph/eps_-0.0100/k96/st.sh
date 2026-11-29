#!/bin/bash
#SBATCH -J t96_-0.0100
#SBATCH -N 1
#SBATCH --ntasks-per-node=128
#SBATCH --threads-per-core=1
#SBATCH --time=04:00:00
#SBATCH --partition=zen3_0512
#SBATCH --qos=zen3_0512

set -e
export OMP_NUM_THREADS=1
export I_MPI_PIN_RESPECT_CPUSET=0
export MPIR_CVAR_CH4_OFI_TAG_BITS=24
export MPIR_CVAR_CH4_OFI_RANK_BITS=16

source /etc/profile.d/modules.sh 2>/dev/null || true
source "/gpfs/data/fs72870/shah_soap/FILES/VASP/6.6.0/modules"

cp ../phelel_params.hdf5 .
cp ../CONTCAR_ELPH POSCAR
cp ../POTCAR .
mpirun -n $SLURM_NTASKS "/gpfs/data/fs72870/shah_soap/FILES/VASP/6.6.0/bin/vasp_std" > log.vasp 2>&1
grep -q "General timing and accounting" OUTCAR

echo OK
