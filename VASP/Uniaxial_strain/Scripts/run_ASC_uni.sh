#!/bin/bash
{
set -euo pipefail


SERIES="nonlinear"      # "linear" or "nonlinear"; must match SERIES in config_generate.py
case "$SERIES" in linear|nonlinear) ;; *) echo "SERIES must be linear or nonlinear"; exit 1 ;; esac
[ -d "../$SERIES" ] || { echo "No ../${SERIES}/ folder: run config_generate.py first"; exit 1; }   # script runs from Scripts/

source "../../../ASC.env"
check_agent

# remote folder per series; runs land in ${RUN}/eps_*
case "$SERIES" in
    linear)    RUN="${REMOTE}/Strain_Sweeps/Lin/Uniaxial" ;;
    nonlinear) RUN="${REMOTE}/Strain_Sweeps/Uniaxial" ;;      # original location of the nonlinear runs
esac


SSH="ssh -p ${PORT} ${USER}@${HOST}"
SCP="scp -P ${PORT} "


cat > jobscript << 'EOF'
#!/bin/bash
#SBATCH -J Uniaxial-vasp-vsc5
#SBATCH -N 1
#SBATCH --tasks-per-node=64
#SBATCH --threads-per-core=1
#SBATCH --time=00:10:00
#SBATCH --partition=zen3_0512
#SBATCH --qos=zen3_0512_devel

source /etc/profile.d/modules.sh 2>/dev/null || true
: "${VASP:?not exported}" "${MODULES:?not exported}"      # NEW
source "$MODULES"

# Stage A - ionic relaxation (shear only; skipped if INCAR.relax absent)
if [ -f INCAR.relax ]; then
    cp INCAR.relax INCAR
    cp KPOINTS.mesh KPOINTS
    mpirun -n $SLURM_NTASKS "$VASP" > log.relax
    cp CONTCAR POSCAR
fi

# Stage B - SCF on uniform mesh -> CHGCAR  (STRESS TENSOR LIVES HERE)
cp INCAR.scf INCAR      || { echo "Missing INCAR.scf";    exit 1; }
cp KPOINTS.mesh KPOINTS || { echo "Missing KPOINTS.mesh"; exit 1; }
mpirun -n $SLURM_NTASKS "$VASP" > log.scf
grep -q "reached required accuracy" log.scf || echo "WARNING: SCF not converged"
cp OUTCAR OUTCAR.scf ; cp vasprun.xml vasprun.scf.xml     # <-- preserve before Stage C
cp vaspout.h5 vaspout.scf.h5 || echo "no vaspout.h5 after SCF"      # full-precision eigenvalues

# Stage C - non-SCF bands on the k-path, reads CHGCAR
cp INCAR.band INCAR     || { echo "Missing INCAR.band";   exit 1; }
cp KPOINTS.line KPOINTS || { echo "Missing KPOINTS.line"; exit 1; }
mpirun -n $SLURM_NTASKS "$VASP" > log.band
grep -q "reached required accuracy" log.scf || echo "WARNING: SCF not converged"
cp OUTCAR OUTCAR.band ; cp vasprun.xml vasprun.band.xml
cp vaspout.h5 vaspout.band.h5 || echo "no vaspout.h5 after bands"
EOF



# Phase 1: upload and run each strain
deplist=""
for d in ../${SERIES}/eps_*/; do
    cp jobscript ${d}
    
    name="${d%/}"
    name="${name##*/}"
    echo "=== $name ==="
    $SSH "rm -rf ${RUN}/${name} && mkdir -p ${RUN}/${name}"   # 2. wipe+recreate
   
    $SCP ${d}{INCAR.scf,INCAR.band,KPOINTS.mesh,KPOINTS.line,POSCAR,POTCAR,jobscript} \
        ${USER}@${HOST}:${RUN}/${name}/     # 3. upload (jobscript incl.)
    echo "files copied"
    jid=$($SSH "cd ${RUN}/${name} && sbatch --parsable -J uni-${SERIES} --export=ALL,VASP=${VASP},MODULES=${MODULES} jobscript")
    jid=${jid%%;*}
    deplist="${deplist}:${jid}"
    
    echo " Submitted as job ${jid}"
done


# --- Barrier: a tiny job that starts only after ALL the above end ---
BARRIER="sbatch -p zen3_0512 --qos=zen3_0512_devel --dependency=afterany${deplist} --mem=1G --time=00:05:00 --wait --wrap='echo barrier-released'"
if $SSH "$BARRIER"; then
    echo "all jobs finished — retrieving outputs"
fi

# Phase 2: retrieve outputs
for d in ../${SERIES}/eps_*/; do
    
    name="${d%/}"
    name="${name##*/}"
    echo "=== retrieving $name ==="
    for f in OUTCAR.scf OUTCAR.band vasprun.scf.xml vasprun.band.xml vaspout.scf.h5 vaspout.band.h5 OSZICAR CONTCAR log.relax log.scf log.band; do
        $SCP ${USER}@${HOST}:${RUN}/${name}/${f} ${d} \
            2>/dev/null || echo "  missing: ${f}"
    done
done

echo "=== all done ==="
}