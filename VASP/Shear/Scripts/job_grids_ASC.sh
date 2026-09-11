#!/bin/bash
set -euo pipefail

source "../../../ASC.env"
check_agent

RUN="${REMOTE}/Strain_Sweeps/Shear/Mass"

SSH="ssh -p ${PORT} ${USER}@${HOST}"
SCP="scp -P ${PORT}"

STRAIN="../eps_+0.0000"                        # temporary test for unstrained cell
SRC="${STRAIN}/mass_val"                    # local: inputs here, outputs land here

cat > jobscript << 'EOF'
#!/bin/bash
#SBATCH -J gird-shear-vasp-vsc5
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
mpirun -n $SLURM_NTASKS "$VASP" > log.mass 2>&1
grep -q "General timing" OUTCAR && echo "VASP OK" || echo "VASP FAILED"
EOF

# isolated mass dir on the server; upload everything INCLUDING CHGCAR
$SSH "mkdir -p ${RUN}"

cp jobscript ${SRC}
$SCP ${SRC}/{POSCAR,POTCAR,INCAR.band,KPOINTS.grid,CHGCAR.scf,jobscript} \
     ${USER}@${HOST}:${RUN}/

# run
jid=$($SSH "cd ${RUN} && sbatch --parsable --export=ALL,VASP=${VASP},MODULES=${MODULES} jobscript")
jid=${jid%%;*}
echo "submitted job [${jid}]"                      # NEW

 
BARRIER="sbatch -p zen3_0512 --qos=zen3_0512_devel --dependency=afterany:${jid} --mem=1G --time=00:05:00 --wait --wrap='echo barrier-released'"

if $SSH "$BARRIER"; then
    echo "all jobs finished — retrieving outputs"
fi

# retrieve into the same local mass_val
for f in OUTCAR OSZICAR vasprun.xml EIGENVAL log.mass; do
    $SCP ${USER}@${HOST}:${RUN}/${f} ${SRC}/ 2>/dev/null || echo "missing: ${f}"
done
echo "=== done, outputs in ${SRC}/ ==="