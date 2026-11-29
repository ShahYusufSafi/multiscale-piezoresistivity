#!/bin/bash
#SBATCH -J phonon_force
#SBATCH --array=1-7%8
#SBATCH --ntasks=16
#SBATCH --mem=32G
#SBATCH --threads-per-core=1
#SBATCH --time=00:10:00
#SBATCH --partition=zen3_0512
#SBATCH --qos=zen3_0512_devel

set -e
VASPBIN=/gpfs/data/fs72870/shah_soap/FILES/VASP/6.6.0/bin/vasp_std
MODFILE=/gpfs/data/fs72870/shah_soap/FILES/VASP/6.6.0/modules
VENV=/gpfs/data/fs72870/shah_soap/venvs/thesis

source /etc/profile.d/modules.sh 2>/dev/null || true
source "$MODFILE"
module load python/3.12.8-gcc-12.2.0-4y5tbpr
source "$VENV/bin/activate"

python -c "import phonopy; print('phonopy', phonopy.__version__)"


d=$(sed -n "${SLURM_ARRAY_TASK_ID}p" dirlist.txt)
cd "$d"

rm -f POSCAR-0* vasprun-*.xml FORCE_SETS phonopy_disp.yaml

cp INCAR.force INCAR
cp KPOINTS.sc KPOINTS

phonopy -d --dim 2 2 2 -c POSCAR.relaxed

NDISP=$(ls POSCAR-0* 2>/dev/null | wc -l)
echo "=== $d displacements: $NDISP ==="
[ "$NDISP" -eq 0 ] && { echo "no displacements, stopping"; exit 1; }

for f in POSCAR-0*; do
    n=${f#POSCAR-}
    cp "$f" POSCAR
    mpirun -n $SLURM_NTASKS "$VASPBIN" > log.force-$n 2>&1
    grep -q "General timing" OUTCAR || { echo "  VASP failed on $n"; exit 1; }
    cp vasprun.xml vasprun-$n.xml
    echo "  done: $n"
done

phonopy -f vasprun-*.xml
ls -l FORCE_SETS && echo "SUCCESS $d" || echo "FAILED $d"
