#!/bin/bash
# 1. Stop on any error (-e)  2. Fail on undefined variables (-u)  3. Catch pipeline errors
set -euo pipefail

# Route to environment variables
source "../../std2.env"

read -s -p "Password: " PASS; echo

SSH="sshpass -p ${PASS} ssh -o StrictHostKeyChecking=no -o UserKnownHostsFile=/dev/null ${USER}@${HOST}"
SCP="sshpass -p ${PASS} scp -o StrictHostKeyChecking=no -o UserKnownHostsFile=/dev/null"

cat > "${LOCAL}/jobscript" << 'EOF'
source /etc/profile.d/modules.sh 2>/dev/null || true
module load intel-oneapi-mkl

# Stage A - SCF on the uniform mesh -> CHGCAR
cp INCAR.scf   INCAR    || { echo "Missing INCAR.scf";    exit 1; }
cp KPOINTS.mesh KPOINTS || { echo "Missing KPOINTS.mesh"; exit 1; }
vasp > log.scf
grep -q "reached required accuracy" log.scf || echo "WARNING: SCF may not be converged"
cp OUTCAR OUTCAR.scf ; cp vasprun.xml vasprun.scf.xml

# Stage B - non-SCF bands on the line path, reads the CHGCAR from Stage A
cp INCAR.band  INCAR    || { echo "Missing INCAR.band";   exit 1; }
cp KPOINTS.line KPOINTS || { echo "Missing KPOINTS.line"; exit 1; }
vasp > log.band
cp OUTCAR OUTCAR.band ; cp vasprun.xml vasprun.band.xml
EOF

echo "=== uploading ==="
$SSH "rm -rf ${REMOTE} && mkdir -p ${REMOTE}"             # -p 
$SCP ${LOCAL}/{INCAR.scf,INCAR.band,KPOINTS.mesh,KPOINTS.line,POSCAR,POTCAR,jobscript} \
     ${USER}@${HOST}:${REMOTE}/

echo "=== running ==="
$SSH "cd ${REMOTE} && bash --login jobscript"

echo "=== retrieving ==="
for f in OUTCAR.scf OUTCAR.band vasprun.scf.xml vasprun.band.xml OSZICAR log.scf log.band; do
    $SCP ${USER}@${HOST}:${REMOTE}/${f} ${LOCAL}/ 2>/dev/null || echo "  missing: ${f}"
done

unset PASS
echo "=== done ==="