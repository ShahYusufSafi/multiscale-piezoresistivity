# Effective-mass legs for unstrained Si (mass_eps0): two straight k-point lines through the
# conduction-band minimum k0, one along the valley axis (L -> m_l) and one across it (T -> m_t).
# Leg length, point count and the arithmetic behind them: uniaxial_theory.md, Sect. 2.4.

import numpy as np
from ase.io import read, write
import os, glob

import sys; sys.path.insert(0, "..")
import params

from pymatgen.io.vasp import BSVasprun
from pymatgen.electronic_structure.core import Spin


EQ = './nonlinear/eps_+0.0000'      # unstrained sweep run: structure, inputs and the path used to find k0
atoms0 = read(f'{EQ}/POSCAR')

d = 'mass_eps0'
os.makedirs(d, exist_ok=True)

reset_dirs = False                  # True deletes everything in d, including finished results
if reset_dirs:
    for f in glob.glob(f'{d}/*'):
        os.remove(f)
write(f'{d}/POSCAR', atoms0, format='vasp')

os.system(f'cp {EQ}/INCAR.scf {d}')
os.system(f'cp {EQ}/INCAR.band {d}')
os.system(f'cp {EQ}/KPOINTS.mesh {d}')
os.system(f'cp {EQ}/POTCAR {d}')


B    = np.array(atoms0.cell.reciprocal()) * 2*np.pi     # rows: reciprocal vectors [1/A]; fractional -> Cartesian
Binv = np.linalg.inv(B)                                  # Cartesian -> fractional

# leg half-width = one step of the sweep path (~0.0297 1/A)
gx    = np.linalg.norm(np.array([0.0, 0.5, 0.5]) @ B)    # |Gamma-X| = 2*pi/a
delta = gx / (params.KPATH_POINTS_PER_SEGMENT - 1)

# k0: lowest conduction-band point on the sweep path
bs = BSVasprun(f'{EQ}/vasprun.band.xml').get_band_structure(kpoints_filename=f'{EQ}/kpoints.line')
cbm_ind = bs.get_cbm()["band_index"][Spin.up][0]
E = bs.bands[Spin.up][cbm_ind] - bs.get_cbm()["energy"]
k_frac = bs.kpoints[np.argmin(E)].frac_coords
k_cart = np.round(bs.structure.lattice.reciprocal_lattice.get_cartesian_coords(k_frac), 4)

a_lat = np.linalg.norm(atoms0.cell[0]) * np.sqrt(2)
k0 = np.linalg.norm(k_cart) / (2 * np.pi/a_lat)
assert abs(k0 - 0.85) < 1e-2, f"Not at Delta minimum: k0={k0:.4f}"    # Si CBM at 0.85 of Gamma-X

# leg directions, in Cartesian space: the FCC reciprocal basis is not orthogonal, so a
# perpendicular step written in fractional coordinates would not be perpendicular
par_dir  = k_cart / np.linalg.norm(k_cart)          # valley axis -> m_l
perp_dir = np.cross(par_dir, [0.0, 0.0, 1.0])       # perpendicular to the axis -> m_t (x- and y-valleys only)
perp_dir /= np.linalg.norm(perp_dir)

L_cart = [k_cart - delta*par_dir,  k_cart + delta*par_dir]
T_cart = [k_cart - delta*perp_dir, k_cart + delta*perp_dir]
L_frac = [p @ Binv for p in L_cart]                 # KPOINTS.line takes fractional coordinates
T_frac = [p @ Binv for p in T_cart]

def line(a, b, l1, l2):
    return [f"{a[0]:.4f} {a[1]:.4f} {a[2]:.4f}  {l1}",
            f"{b[0]:.4f} {b[1]:.4f} {b[2]:.4f}  {l2}", ""]

out = ["mass legs: longitudinal then transverse", str(params.MASS_LEG_POINTS), "line", "reciprocal"]
out += line(L_frac[0], L_frac[1], "L-", "L+")       # along the valley axis -> m_l
out += line(T_frac[0], T_frac[1], "T-", "T+")       # across the valley axis -> m_t
open(f'{d}/KPOINTS.line', 'w').write("\n".join(out).rstrip() + "\n")
