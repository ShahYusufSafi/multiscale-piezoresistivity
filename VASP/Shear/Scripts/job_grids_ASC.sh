#!/bin/bash
set -euo pipefail

source "../../../ASC.env"
check_agent

SSH="ssh -p ${PORT} ${USER}@${HOST}"
SCP="scp -P ${PORT}"
RUN_BASE="${REMOTE}/Strain_Sweeps/Shear/Mass"

STRAINS=(-0.0100 -0.0050 -0.0020 +0.0000 +0.0020 +0.0050 +0.0100)

cat > jobscript << 'EOF'
#!/bin/bash
#SBATCH -J grid-shear-vasp-vsc5
#SBATCH -N 1
#SBATCH --tasks-per-node=64
#SBATCH --threads-per-core=1
#SBATCH --time=00:10:00
#SBATCH --partition=zen3_0512
#SBATCH --qos=zen3_0512_devel

source /etc/profile.d/modules.sh 2>/dev/null || true
: "${VASP:?not exported}" "${MODULES:?not exported}"
source "$MODULES"

cp INCAR.band INCAR
cp KPOINTS.grid KPOINTS
cp CHGCAR.scf CHGCAR            # VASP reads CHGCAR, not CHGCAR.scf
mpirun -n $SLURM_NTASKS "$VASP" > log.mass 2>&1
grep -q "General timing" OUTCAR && echo "VASP OK" || echo "VASP FAILED"
EOF

jids=()
for e in "${STRAINS[@]}"; do
    SRC="../eps_${e}/mass_val"
    RUN="${RUN_BASE}/eps_${e}"

    echo "=== submitting eps_${e} ==="
    $SSH "mkdir -p ${RUN}"
    cp jobscript "${SRC}/"
    $SCP ${SRC}/{POSCAR,POTCAR,INCAR.band,KPOINTS.grid,CHGCAR.scf,jobscript} \
         ${USER}@${HOST}:${RUN}/

    jid=$($SSH "cd ${RUN} && sbatch --parsable --export=ALL,VASP=${VASP},MODULES=${MODULES} jobscript")
    jid=${jid%%;*}
    jids+=("${jid}")
    echo "  job [${jid}]"
done

# one barrier on all seven
dep=$(IFS=:; echo "${jids[*]}")
echo "waiting on: ${dep}"
$SSH "sbatch -p zen3_0512 --qos=zen3_0512_devel --dependency=afterany:${dep} \
      --mem=1G --time=00:05:00 --wait --wrap='echo barrier-released'" \
  && echo "all jobs finished — retrieving"

for e in "${STRAINS[@]}"; do
    SRC="../eps_${e}/mass_val"
    RUN="${RUN_BASE}/eps_${e}"
    echo "=== retrieving eps_${e} ==="
    for f in OUTCAR OSZICAR vasprun.xml EIGENVAL log.mass; do
        $SCP ${USER}@${HOST}:${RUN}/${f} ${SRC}/ 2>/dev/null || echo "  missing: ${f}"
    done
done
echo "=== done ==="