#!/bin/bash
set -euo pipefail


# Route to environment variables
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
source "${SCRIPT_DIR}/../../../ASC.env"
# Key setting option for cluster loggin
check_agent

RUN="${REMOTE}/Strain_Sweeps/Uniaxial"

SSH="ssh -p ${PORT} ${USER}@${HOST}"
SCP="scp -P ${PORT}"


cat > jobscript << 'EOF'
#!/bin/bash

#SBATCH -J Uniaxial-vasp-vsc5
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

# Stage A - ionic relaxation (shear only; skipped if INCAR.relax absent)
if [ -f INCAR.relax ]; then
    cp INCAR.relax INCAR
    cp KPOINTS.mesh KPOINTS
    mpirun -n $SLURM_NTASKS "$VASP" > log.relax
    cp CONTCAR POSCAR
fi

# Stage B - SCF on uniform mesh -> CHGCAR  (STRESS TENSOR)
cp INCAR.scf INCAR      || { echo "Missing INCAR.scf";    exit 1; }
cp KPOINTS.mesh KPOINTS || { echo "Missing KPOINTS.mesh"; exit 1; }
mpirun -n $SLURM_NTASKS "$VASP" > log.scf
grep -q "aborting loop because EDIFF is reached" OUTCAR || echo "WARNING: SCF not converged"
cp OUTCAR OUTCAR.scf ; cp vasprun.xml vasprun.scf.xml     # <-- preserve before Stage C
cp vaspout.h5 vaspout.scf.h5 || echo "no vaspout.h5 after SCF"      # full-precision eigenvalues

# Stage C - non-SCF bands on the k-path, reads CHGCAR
cp INCAR.band INCAR     || { echo "Missing INCAR.band";   exit 1; }
cp KPOINTS.line KPOINTS || { echo "Missing KPOINTS.line"; exit 1; }
mpirun -n $SLURM_NTASKS "$VASP" > log.band
cp OUTCAR OUTCAR.band ; cp vasprun.xml vasprun.band.xml
cp vaspout.h5 vaspout.band.h5 || echo "no vaspout.h5 after bands"
EOF


# Phase 1: upload and run each strain
deplist=""
for d in ../mass_eps0; do
    cp jobscript ${d}
    
    name="${d%/}" # remove suffix
    name="${name##*/}" # remove prefix
    echo "=== $name ==="
    $SSH "rm -rf ${RUN}/${name} && mkdir -p ${RUN}/${name}"   # 2. wipe+recreate
    #$SCP ${d}{INCAR.relax,INCAR.scf,INCAR.band,KPOINTS.mesh,KPOINTS.line,POSCAR,POTCAR,jobscript} \
    #    ${USER}@${HOST}:${RUN}/${name}/ 2>/dev/null || true

    $SCP ${d}/{INCAR.scf,INCAR.band,KPOINTS.mesh,KPOINTS.line,POSCAR,POTCAR,jobscript} \
        ${USER}@${HOST}:${RUN}/${name}/ 2>/dev/null || true       # 3. upload (jobscript incl.)
    echo "files copied"
    jid=$($SSH "cd ${RUN}/${name} && sbatch --parsable --export=ALL,VASP=${VASP},MODULES=${MODULES} jobscript")
    jid=${jid%%;*}
    deplist="${deplist}:${jid}"
    echo "submitted all tasks as ${jid}"
done
 
BARRIER="sbatch -p zen3_0512 --qos=zen3_0512_devel --dependency=afterany${deplist} --mem=1G --time=00:05:00 --wait --wrap='echo barrier-released'"
if $SSH "$BARRIER"; then
    echo "all jobs finished — retrieving outputs"
fi

# Phase 2: retrieve outputs
for d in ../mass_eps0; do
    name="${d%/}"
    name="${name##*/}"

    echo "=== retrieving $name ==="
    for f in OUTCAR.scf OUTCAR.band vasprun.scf.xml vasprun.band.xml vaspout.scf.h5 vaspout.band.h5 OSZICAR CONTCAR log.relax log.scf log.band; do
        $SCP ${USER}@${HOST}:${RUN}/${name}/${f} ${d} \
            2>/dev/null || echo "  missing: ${f}"
    done
done

echo "=== all done ==="