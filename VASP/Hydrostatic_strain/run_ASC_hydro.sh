#!/bin/bash
set -euo pipefail

source "../../ASC.env"
check_agent

RUN="${REMOTE}/Strain_Sweeps/Hydrostatic"

SSH="ssh -p ${PORT} ${USER}@${HOST}"
SCP="scp -P ${PORT}"          # capital P for scp

$SSH "mkdir -p ${RUN}"                                    # CHANGED: Run -> RUN

cat > jobscript << 'EOF'
#!/bin/bash
#SBATCH -J hydrostatic-vasp-vsc5
#SBATCH -N 1
#SBATCH --tasks-per-node=64
#SBATCH --threads-per-core=1
#SBATCH --time=00:10:00
#SBATCH --partition=zen3_0512
#SBATCH --qos=zen3_0512_devel

set -e 
# VASPBIN=/home/fs72870/shah_soap/VASP/6.6.0/bin/vasp_std
# MODFILE=/home/fs72870/shah_soap/VASP/6.6.0/modules

source /etc/profile.d/modules.sh 2>/dev/null || true
: "${VASP:?not exported}" "${MODULES:?not exported}"      # NEW
source "$MODULES"

# Stage A - ionic relaxation (skipped if INCAR.relax absent)
if [ -f INCAR.relax ]; then
    cp INCAR.relax INCAR   || { echo "Missing INCAR.relax"; exit 1; }
    cp KPOINTS.mesh KPOINTS || { echo "Missing KPOINTS.mesh"; exit 1; }
    mpirun -n $SLURM_NTASKS "$VASP" > log.relax           # CHANGED: was $VASPBIN
    cp CONTCAR POSCAR
fi

# Stage B - SCF on uniform mesh -> writes CHGCAR
cp INCAR.scf INCAR     || { echo "Missing INCAR.scf"; exit 1; }
cp KPOINTS.mesh KPOINTS || { echo "Missing KPOINTS.mesh"; exit 1; }
mpirun -n $SLURM_NTASKS "$VASP" > log.scf
cp OUTCAR OUTCAR.scf ; cp vasprun.xml vasprun.scf.xml ; cp OSZICAR OSZICAR.scf
grep -q "aborting loop because EDIFF is reached" OUTCAR || { echo "ERROR: SCF not converged"; exit 1; }

# Stage C - non-SCF bands on the k-path, reads CHGCAR
cp INCAR.band INCAR     || { echo "Missing INCAR.band"; exit 1; }
cp KPOINTS.line KPOINTS || { echo "Missing KPOINTS.line"; exit 1; }
mpirun -n $SLURM_NTASKS "$VASP" > log.band
cp OUTCAR OUTCAR.band ; cp vasprun.xml vasprun.band.xml
grep -q "aborting loop because EDIFF is reached" OUTCAR || { echo "ERROR: bands not converged"; exit 1; }
EOF

# --- Phase 1: submit every strain, capturing each job ID ---
deplist=""
for d in eps_*/; do
    cp jobscript "${d}"
    name="${d%/}"
    echo "=== ${name} ==="
    $SSH "rm -rf ${RUN}/${name} && mkdir -p ${RUN}/${name}"           # CHANGED: REMOTE -> RUN
    $SCP ${d}{INCAR.scf,INCAR.band,KPOINTS.mesh,KPOINTS.line,POSCAR,POTCAR,jobscript} \
        ${USER}@${HOST}:${RUN}/${name}/                                 # CHANGED: REMOTE -> RUN
    echo "files copied"
    jid=$($SSH "cd ${RUN}/${name} && sbatch --parsable --export=ALL,VASP=${VASP},MODULES=${MODULES} jobscript")   # CHANGED

    jid=${jid%%;*}                     # keep only the number, drop any ;cluster suffix
    deplist="${deplist}:${jid}"        # accumulate as :id1:id2:id3...
    echo "  submitted as job ${jid}"
done

# --- Barrier: a tiny job that starts only after ALL the above end ---
BARRIER="sbatch -p zen3_0512 --qos=zen3_0512_devel --dependency=afterany${deplist} --mem=1G --time=00:05:00 --wait --wrap='echo barrier-released'"
if $SSH "$BARRIER"; then
    echo "all jobs finished — retrieving outputs"
fi

# --- Phase 2: retrieve outputs (now safe: jobs have ended) ---
for d in eps_*/; do
    name="${d%/}"
    echo "=== retrieving ${name} ==="
    for f in OUTCAR.scf OUTCAR.band vasprun.scf.xml vasprun.band.xml OSZICAR.scf CONTCAR log.relax log.scf log.band; do   
        $SCP ${USER}@${HOST}:${RUN}/${name}/${f} "${d}" \
            2>/dev/null || echo "  missing: ${f}"                       
    done
done

echo "=== all done ==="