#!/bin/bash
# 1. Stop on any error (-e)  2. Fail on undefined variables (-u)  3. Catch pipeline errors
set -euo pipefail


# Route to environment variables
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
source "${SCRIPT_DIR}/../../ASC.env"
# Key setting option for cluster loggin
check_agent

LOCAL_RUN="${LOCAL}/Equilibirium_run/outputs/"

SSH="ssh -p ${PORT} ${USER}@${HOST}"
SCP="scp -P ${PORT} "

cat > "${LOCAL_RUN}/jobscript" << 'EOF'
#!/bin/bash
#SBATCH -J eq-vasp-vsc5
#SBATCH -N 1
#SBATCH --tasks-per-node=64
#SBATCH --threads-per-core=1
#SBATCH --time=00:10:00
#SBATCH --partition=zen3_0512
#SBATCH --qos=zen3_0512_devel

set -e 

source /etc/profile.d/modules.sh 2>/dev/null || true
source "$MODULES"

rm -f OUTCAR* OSZICAR* vasprun*.xml log.scf log.band # remove old stale files


# Stage A - SCF on the uniform mesh -> CHGCAR
cp INCAR.scf   INCAR    || { echo "Missing INCAR.scf";    exit 1; }
cp KPOINTS.mesh KPOINTS || { echo "Missing KPOINTS.mesh"; exit 1; }
mpirun -n $SLURM_NTASKS "$VASP" > log.scf
grep -q "aborting loop because EDIFF is reached" OUTCAR || { echo "ERROR: SCF did not converge"; exit 1; }  
cp OUTCAR OUTCAR.scf ; cp vasprun.xml vasprun.scf.xml

# Stage B - non-SCF bands on the line path, reads the CHGCAR from Stage A
cp INCAR.band  INCAR    || { echo "Missing INCAR.band";   exit 1; }
cp KPOINTS.line KPOINTS || { echo "Missing KPOINTS.line"; exit 1; }
mpirun -n $SLURM_NTASKS "$VASP" > log.band
grep -q "aborting loop because EDIFF is reached" OUTCAR || { echo "ERROR: SCF did not converge"; exit 1; }  
cp OUTCAR OUTCAR.band ; cp vasprun.xml vasprun.band.xml
EOF

echo "=== uploading ==="
$SSH "mkdir -p ${REMOTE}/Strain_Sweeps/Equilibrium"

$SCP ${LOCAL_RUN}/{INCAR.scf,INCAR.band,KPOINTS.mesh,KPOINTS.line,POSCAR,POTCAR,jobscript} \
     ${USER}@${HOST}:${REMOTE}/Strain_Sweeps/Equilibrium/


# Barrier
deplist=""
echo "=== running ==="
jid=$($SSH "cd ${REMOTE}/Strain_Sweeps/Equilibrium && sbatch --parsable --export=ALL,VASP='${VASP}',MODULES='${MODULES}' jobscript")
jid=${jid%%;*}
deplist=":${jid}"

if $SSH "sbatch -p zen3_0512 --qos=zen3_0512_devel --dependency=afterany${deplist} --mem=1G --time=00:05:00 --wait --wrap=\"echo done\""; then
    echo "all jobs finished"
else
    echo "barrier failed; retrieving anyway"
fi

echo "=== retrieving ==="
for f in OUTCAR.scf OUTCAR.band OUTCAR vaspout.h5 vasprun.scf.xml vasprun.band.xml OSZICAR log.scf log.band; do
    $SCP ${USER}@${HOST}:${REMOTE}/Strain_Sweeps/Equilibrium/${f} ${LOCAL_RUN}/ 2>/dev/null || echo "  missing: ${f}"
done

echo "=== done ==="