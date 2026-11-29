import numpy as np
from ase.io import read, write
import os, glob

import sys; sys.path.insert(0, "..")
import params  

EQ = '../Equilibirium_run/outputs'
atoms0 = read(f'{EQ}/POSCAR')
cell0  = np.array(atoms0.get_cell())
reset_dirs = False

SERIES  = "linear"    # "linear" or "nonlinear"; must match SERIES in run_ASC_uni.sh
strains = {"linear": params.STRAINS_LINEAR, "nonlinear": params.STRAINS_NONLINEAR}[SERIES]

INCAR_SCF = f"""ISTART=0
ICHARG=2
ENCUT={params.ENCUT}
ISMEAR={params.ISMEAR}
SIGMA={params.SIGMA}
ISYM=2
EDIFF={params.EDIFF}
PREC={params.PREC}
LCHARG=.TRUE.
NSW=0
GGA={params.GGA}
NBANDS={params.NBANDS}
NCORE=4
"""

INCAR_BAND = f"""ISTART=0
ICHARG=11
ENCUT={params.ENCUT}
PREC={params.PREC}
ISMEAR={params.ISMEAR}
SIGMA={params.SIGMA}
ISYM=2
LORBIT=11
GGA={params.GGA}
NBANDS={params.NBANDS}
NCORE=4
EDIFF={params.EDIFF}
"""

def write_line_kpoints(filepath, npts=params.KPATH_POINTS_PER_SEGMENT):
    segs = [((0.0, 0.5, 0.5), "X_par"),  ((0.0, 0.0, 0.0), "\\Gamma"),
            ((0.0, 0.0, 0.0), "\\Gamma"), ((0.5, 0.0, 0.5), "X_perp")]
    out = ["X_par - Gamma - X_perp", str(npts), "line", "reciprocal"]
    for i in range(0, len(segs), 2):
        (k1, l1), (k2, l2) = segs[i], segs[i+1]
        out.append(f"{k1[0]:.6f} {k1[1]:.6f} {k1[2]:.6f}  {l1}")
        out.append(f"{k2[0]:.6f} {k2[1]:.6f} {k2[2]:.6f}  {l2}")
        out.append("")
    open(filepath, "w").write("\n".join(out).rstrip() + "\n")

for eps in strains:
    M = np.diag([1+eps, 1+eps, 1+eps])          
    a = atoms0.copy()
    a.set_cell(cell0 @ M, scale_atoms=True)


    #d = params.eps_tag(eps)
    d = f"{SERIES}/{params.eps_tag(eps)}"            # each series in its own folder, old eps_* folders untouched
    os.makedirs(d, exist_ok=True)
    if reset_dirs:
        for f in glob.glob(f'{d}/*'):
            os.remove(f)

    write(f'{d}/POSCAR', a, format='vasp', direct=False)

    open(f'{d}/INCAR.scf',  'w').write(INCAR_SCF)     
    open(f'{d}/INCAR.band', 'w').write(INCAR_BAND)
    os.system(f'cp {EQ}/POTCAR {d}/')
    write_line_kpoints(f'{d}/KPOINTS.line')
    open(f'{d}/KPOINTS.mesh', 'w').write("auto\n0\nGamma\n8 8 8\n0 0 0\n")