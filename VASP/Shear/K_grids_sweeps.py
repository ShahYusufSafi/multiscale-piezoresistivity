import numpy as np
import sys, os, glob
from pymatgen.io.vasp import BSVasprun
from pymatgen.electronic_structure.core import Spin
from ase.io import read


# linear system solver


DIR = './'
res_dir = True # Keep this false unless you want to empty your mass directories

strains = [-0.010, -0.005, -0.002, 0.000, +0.002, +0.005, +0.010]
h = 0.039   # grid step size


def grid(k0, h = 0.039):
    # basis vectors
    hx = np.array([1.0 ,0.0, 0.0]) * h
    hy = np.array([0.0, 1.0, 0.0]) * h
    hz = np.array([0.0, 0.0, 1.0]) * h

    # Now we generate few points around k0 with such transformation
    points = []
    for x in range(-1, 2):
        for y in range(-1, 2):
            for z in range(-1, 2):
                px = hx * x  
                py = hy * y
                pz = hz * z  
                p  =  px + py + pz + k0
                points.append(p)

    return np.array(points) 

for e in strains:
    d = f'eps_{e:+.4f}'

    # find the k0 coordinate
    bs = BSVasprun(f'./{d}/vasprun.band.xml').get_band_structure(f'./{d}/KPOINTS.line', line_mode=True)

    cbm1 = bs.get_cbm()
    bi1  = cbm1["band_index"][Spin.up][0]
    E1   = bs.bands[Spin.up][bi1] - cbm1["energy"]  # energy allignment (subtracting a referenc from each run), although irrelevant here, since it is a shift and shift dies in second derivatives.
    imin1 = int(np.argmin(E1))

    # Track the actual CBM per strain
    kfrac_org = bs.kpoints[imin1].frac_coords
    kcart1 = bs.structure.lattice.reciprocal_lattice.get_cartesian_coords(kfrac_org)

    # band structure is sampled at discrete k-points along a line, but the true minimum sits somewhere between two of them.
    # Vertex slove: take a small window of points around the discrete minimum (w=3, so seven points), fit a parabola 
    # E = c2k^2+ c1k+ c0  through them, and ask where that parabola's vertex is.
    
    # vertex solve start
    kcart_line = np.array([
        bs.structure.lattice.reciprocal_lattice.get_cartesian_coords(kp.frac_coords)
        for kp in bs.kpoints
    ])

    # needs adjustment => 3-D vertex finding
    # On the X_par->Gamma segment the line is (t,0,0)_cart 
    w  = 3                                  # window half-width (points each side)
    sl = slice(max(imin1-w, 0), imin1+w+1)  # slice[start, end) - half open
    kx = kcart_line[sl, 0]
    Ew = E1[sl]

    c        = np.polyfit(kx, Ew, 2)        # E ~ c2 kx^2 + c1 kx + c0
    kx_star  = -c[1] / (2*c[0])             # vertex

    k0_cart = np.array([kx_star, kcart1[1], kcart1[2]]) # only x vertex correction
    # end Vertex solve
    #k0_cart = np.array([kcart1[0], kcart1[1], kcart1[2]]) # no vertex correction

    grid_pnts = grid(k0_cart, h)               # <- center on the vertex, not argmin

    # Cart -> Frac
    k_frac = np.array([bs.structure.lattice.reciprocal_lattice.get_fractional_coords(p) for p in grid_pnts])
    k0_frac = bs.structure.lattice.reciprocal_lattice.get_fractional_coords(k0_cart)    
    
    assert np.allclose(k_frac.mean(axis=0), k0_frac, atol=1e-15), "wrong conversion"
    print(f"The plane for {e} is on CBM and ready to be used as kpoints coordinates")
    
    # now we run a non-SCF VASP, with all previous files except kpoint
    
    new_DIR = f'{d}/mass_val'

    os.makedirs(new_DIR, exist_ok=True)

    if res_dir:
        for f in glob.glob(f'{new_DIR}/*'):
            os.remove(f)

    # copy files
    os.system(f'cp {d}/CONTCAR.relax {new_DIR}/POSCAR')
    os.system(f'cp {d}/POTCAR {new_DIR}')
    os.system(f'cp {d}/INCAR.band {new_DIR}')
    os.system(f'cp {d}/CHGCAR.scf {new_DIR}')

    # create KPOINT
    lines = f"Explicit k-points for mass patch\n{len(k_frac)}\nReciprocal\n"
    for k in k_frac:
        lines += f"{k[0]:.10f} {k[1]:.10f} {k[2]:.10f} 1\n"
    open(f'{new_DIR}/KPOINTS.grid', 'w').write(lines)