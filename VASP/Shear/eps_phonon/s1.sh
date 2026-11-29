#!/bin/bash
#SBATCH -J phonon_relax
#SBATCH --array=1-7%8
#SBATCH --ntasks=8
#SBATCH --mem=16G
#SBATCH --threads-per-core=1
#SBATCH --time=00:10:00
#SBATCH --partition=zen3_0512
#SBATCH --qos=zen3_0512_devel

set -e
VASPBIN=/gpfs/data/fs72870/shah_soap/FILES/VASP/6.6.0/bin/vasp_std
MODFILE=/gpfs/data/fs72870/shah_soap/FILES/VASP/6.6.0/modules
source /etc/profile.d/modules.sh 2>/dev/null || true
source "$MODFILE"

d=$(sed -n "${SLURM_ARRAY_TASK_ID}p" dirlist.txt)
cd "$d"

cp INCAR.relax INCAR
cp KPOINTS.prim KPOINTS
echo "=== $d relaxing on $SLURM_NTASKS ranks ==="
mpirun -n $SLURM_NTASKS "$VASPBIN" > log.relax 2>&1
cp CONTCAR POSCAR.relaxed
grep -q "reached required accuracy" OUTCAR && echo "OK   $d" || echo "FAIL $d"
