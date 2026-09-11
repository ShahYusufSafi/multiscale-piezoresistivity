import shutil
from pathlib import Path
import os, glob

EQ  = Path('../Equilibirium_run')
RUN = EQ / 'outputs'                      # The working directory
RUN.mkdir(exist_ok=True)
RESET_DIR=True

if RESET_DIR:
    for f in glob.glob(str(RUN/'*')):
        os.remove(f)
    

# structure + pseudopotential: copied, so the originals are never touched
shutil.copy(EQ / 'POSCAR', RUN / 'POSCAR')
shutil.copy(EQ / 'POTCAR', RUN / 'POTCAR')

# INCARs identical to the strain sweep -> energies directly comparable
(RUN / 'INCAR.scf').write_text(
"ISTART=0\nICHARG=2\nENCUT=320\nISMEAR=0\nSIGMA=0.05\nISYM=0\n"
"EDIFF=1E-6\nLCHARG=.TRUE.\nNSW=0\nGGA=PE\nNBANDS=16\nNCORE=4\n")

(RUN / 'INCAR.band').write_text(
"ISTART=0\nICHARG=11\nENCUT=320\nISMEAR=0\nSIGMA=0.05\nISYM=0\n"
"EDIFF=1E-6\nLORBIT=11\nGGA=PE\nNBANDS=16\nNCORE=4\n")

# Stage A: BZ-integration mesh (same as sweep) -> CHGCAR
(RUN / 'KPOINTS.mesh').write_text("auto\n0\nGamma\n8 8 8\n0 0 0\n")

# Stage B: standard FCC path L-Gamma-X-K-Gamma, 40 pts/segment
(RUN / 'KPOINTS.line').write_text(r"""band structure
40
Line-mode
Reciprocal
  0.500 0.500 0.500   ! L
  0.000 0.000 0.000   ! \Gamma

  0.000 0.000 0.000   ! \Gamma
  0.500 0.000 0.500   ! X

  0.500 0.000 0.500   ! X
  0.375 0.375 0.750   ! K

  0.375 0.375 0.750   ! K
  0.000 0.000 0.000   ! \Gamma
""")

print("wrote into", RUN, ":", *sorted(p.name for p in RUN.iterdir()))
