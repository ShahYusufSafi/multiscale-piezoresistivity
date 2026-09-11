

To use the MPI correctly follow this: 


The chain from jobscript to NBANDS:

```bash
#SBATCH -N 1                  # 1 node
#SBATCH --tasks-per-node=64   # 64 tasks (= ranks) on that node
#SBATCH --threads-per-core=1  # no hyperthreading → one rank per physical core
# Slurm then sets SLURM_NTASKS = 1 × 64 = 64
mpirun -n $SLURM_NTASKS "$VASPBIN"   # launches 64 ranks of vasp_std
```

Also we have to set the `NBANDS` and `NCORE` in `INCAR` files, to be synced with the calculations in cluster: 
```bash
NBANDS=4
NCORE=4
```

This results in `VASP`

