#!/bin/bash
{                                                        
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
source "${SCRIPT_DIR}/../../../ASC.env"                      
check_agent

RUN="${REMOTE}/Strain_Sweeps/Shear"                       

SSH="ssh -p ${PORT} ${USER}@${HOST}"                      
SCP="scp -P ${PORT}"

cat > jobscript << 'EOF'
#!/bin/bash
#SBATCH -J Shear-vasp-vsc5
#SBATCH -N 1
#SBATCH --tasks-per-node=64
#SBATCH --threads-per-core=1
#SBATCH --time=00:10:00
#SBATCH --partition=zen3_0512
#SBATCH --qos=zen3_0512_devel

set -e

source /etc/profile.d/modules.sh 2>/dev/null || true
: "${VASP:?not exported}" "${MODULES:?not exported}"
source "$MODULES"

# Stage A - ionic relaxation (Kleinman displacement under shear)
cp INCAR.relax INCAR    || { echo "Missing INCAR.relax";  exit 1; }
cp KPOINTS.mesh KPOINTS || { echo "Missing KPOINTS.mesh"; exit 1; }
mpirun -n $SLURM_NTASKS "$VASP" > log.relax
cp OUTCAR OUTCAR.relax ; cp OSZICAR OSZICAR.relax ; cp CONTCAR CONTCAR.relax
grep -q "reached required accuracy" log.relax || { echo "ERROR: relaxation not converged"; exit 1; }
cp CONTCAR POSCAR

# Stage B - SCF on uniform mesh -> CHGCAR
cp INCAR.scf INCAR      || { echo "Missing INCAR.scf";    exit 1; }
cp KPOINTS.mesh KPOINTS || { echo "Missing KPOINTS.mesh"; exit 1; }
mpirun -n $SLURM_NTASKS "$VASP" > log.scf
cp OUTCAR OUTCAR.scf ; cp vasprun.xml vasprun.scf.xml ; cp OSZICAR OSZICAR.scf ; cp CHGCAR CHGCAR.scf
grep -q "aborting loop because EDIFF is reached" OUTCAR || { echo "ERROR: SCF not converged"; exit 1; }

# Stage C - non-SCF bands on the k-path, reads CHGCAR
cp INCAR.band INCAR     || { echo "Missing INCAR.band";   exit 1; }
cp KPOINTS.line KPOINTS || { echo "Missing KPOINTS.line"; exit 1; }
mpirun -n $SLURM_NTASKS "$VASP" > log.band
cp OUTCAR OUTCAR.band ; cp vasprun.xml vasprun.band.xml
grep -q "aborting loop because EDIFF is reached" OUTCAR || { echo "ERROR: bands not converged"; exit 1; }
EOF

# Phase 1: upload and submit each strain
deplist=""
for d in ../eps_+0.0000/; do
    [[ "$d" == "eps_phonon/" ]] && continue                # skip phonon
    cp jobscript ${d}
    name="${d%/}"
    name="${name##*/}" 
    echo "=== ${name} ==="
    $SSH "rm -rf ${RUN}/${name} && mkdir -p ${RUN}/${name}"
    $SCP ${d}{INCAR.relax,INCAR.scf,INCAR.band,KPOINTS.mesh,KPOINTS.line,POSCAR,POTCAR,jobscript} \
        ${USER}@${HOST}:${RUN}/${name}/
    jid=$($SSH "cd ${RUN}/${name} && sbatch --parsable --export=ALL,VASP=${VASP},MODULES=${MODULES} jobscript")
    jid=${jid%%;*}
    deplist="${deplist}:${jid}"
    echo "  submitted job [${jid}]"
done

# Barrier: releases only after every job above has ended
BARRIER="sbatch -p zen3_0512 --qos=zen3_0512_devel --dependency=afterany${deplist} --mem=1G --time=00:05:00 --wait --wrap='echo barrier-released'"
if $SSH "$BARRIER"; then
    echo "all jobs finished — retrieving outputs"
else
    echo "barrier FAILED — not retrieving"; exit 1
fi

# Phase 2: retrieve outputs
for d in ../eps_+0.0000/; do
    [[ "$d" == "eps_phonon/" ]] && continue
    name="${d%/}"
    name="${name##*/}" 
    echo "=== retrieving ${name} ==="
    for f in OUTCAR.relax OSZICAR.relax CONTCAR.relax OUTCAR.scf OSZICAR.scf vasprun.scf.xml CHGCAR.scf \
             OUTCAR.band vasprun.band.xml log.relax log.scf log.band; do
        $SCP ${USER}@${HOST}:${RUN}/${name}/${f} "${d}" 2>/dev/null || echo "  missing: ${f}"
    done
done

echo "=== all done ==="
exit
}