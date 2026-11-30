"""
io_handler.py

Readers for VASP output files, shared by all strain channels.
One copy of each parser, so a fix reaches every notebook.

Usage from a notebook one folder down (e.g. VASP/Hydrostatic_strain/):
    import sys; sys.path.insert(0, "..")
    from io_handler import extract_run, read_bands_h5, load_bs, kidx, core_alignment
"""

import re
from pathlib import Path

import h5py
import numpy as np
from pymatgen.io.vasp import BSVasprun


def _core_potential(text):
    """Mean of the "average (electrostatic) potential at core" block of an OUTCAR, or None."""
    m = re.search(r"average \(electrostatic\) potential at core.*?\n.*?\n"
                  r"((?:\s+\d+\s+[-\d.]+)+)", text, re.DOTALL)
    if m is None:
        return None
    return float(np.mean([float(x) for x in re.findall(r"-?\d+\.\d+", m.group(1))]))


def extract_run(outcar_path):
    """Parse one VASP OUTCAR. Returns a dict of scalars, or raises if the file
    is missing or malformed."""
    outcar_path = Path(outcar_path)
    if not outcar_path.exists():
        raise FileNotFoundError(f"No OUTCAR at {outcar_path.resolve()}")
    text = outcar_path.read_text()

    E_f   = float(re.search(r"E-fermi\s*:\s*([-\d.]+)", text).group(1))
    V     = float(re.findall(r"volume of cell :\s*([\d.]+)", text)[-1])
    TOTEN = float(re.findall(r"free  energy   TOTEN\s*=\s*([-\d.]+)", text)[-1])
    P     = float(re.findall(r"external pressure =\s*([-\d.]+)", text)[-1])   # kBar

    V_avg = _core_potential(text)   # average electrostatic potential at the cores, for cross-run alignment

    # eigenvalues: last SCF block only
    kpat = re.compile(
        r"k-point\s+\d+\s*:\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*\n"
        r"\s*band No\..*?\n((?:\s*\d+\s+[-\d.]+\s+[-\d.]+\s*\n)+)")
    matches = list(kpat.finditer(text))
    nk = int(re.search(r"NKPTS\s*=\s*(\d+)", text).group(1))

    eig, occ = [], []
    for m in matches[-nk:]:
        e, o = [], []
        for line in m.group(4).strip().split("\n"):
            p = line.split()
            e.append(float(p[1])); o.append(float(p[2]))
        eig.append(e); occ.append(o)
    eig, occ = np.array(eig), np.array(occ)

    VBM = float(eig[occ > 0.5].max())
    CBM = float(eig[occ <= 0.5].min())

    # NOTE: `is not None`, not truthiness -- a legitimate V_avg of 0.0 must not
    # silently become None.
    aligned = V_avg is not None

    return {
        "E_fermi": E_f, "volume": V, "TOTEN": TOTEN, "pressure": P,
        "V_avg": V_avg, "VBM": VBM, "CBM": CBM, "gap": CBM - VBM,
        "VBM_aligned": VBM - V_avg if aligned else None,
        "CBM_aligned": CBM - V_avg if aligned else None,
    }


def read_bands_h5(h5_path, spin=0):
    """Eigenvalues of one run from vaspout.h5, at full double precision.

    OUTCAR and vasprun.xml print eigenvalues with 4 decimals (0.1 meV); vaspout.h5 keeps
    the full value, which matters for band curvatures (effective masses) and for valley
    splittings of a few meV. Use vaspout.band.h5 for the k-path, vaspout.scf.h5 for the mesh.

    Returns a dict:
        E       (nk, nbands) eigenvalues [eV]
        occ     (nk, nbands) occupations, 0..1 per spin channel
        k_frac  (nk, 3)      k-points in fractional (reciprocal-lattice) coordinates
        k_cart  (nk, 3)      k-points in Cartesian coordinates [1/A], including 2*pi
        dist    (nk,)        cumulative distance along the k-list [1/A]; a jump between
                             two disconnected path segments is counted as a distance, so
                             split separate legs by index, not by distance
        VBM, CBM, gap        band edges [eV] from the occupations (> 0.5 = filled)
    """
    h5_path = Path(h5_path)
    if not h5_path.exists():
        raise FileNotFoundError(f"No vaspout file at {h5_path.resolve()}")
    with h5py.File(h5_path, "r") as f:
        g      = f["results/electron_eigenvalues"]
        E      = g["eigenvalues"][spin]               # (nk, nbands)
        occ    = g["fermiweights"][spin]
        k_frac = g["kpoint_coords"][:]
        A      = f["results/positions/lattice_vectors"][:] * f["results/positions/scale"][()]

    B      = 2 * np.pi * np.linalg.inv(A).T            # reciprocal lattice vectors as rows [1/A]
    k_cart = k_frac @ B
    dist   = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(k_cart, axis=0), axis=1))])

    VBM = float(E[occ > 0.5].max())
    CBM = float(E[occ <= 0.5].min())
    return {"E": E, "occ": occ, "k_frac": k_frac, "k_cart": k_cart, "dist": dist,
            "VBM": VBM, "CBM": CBM, "gap": CBM - VBM} 



def load_bs(run_dir, kpoints_file="KPOINTS.line"):
    """pymatgen band structure of the band run in run_dir (e.g. ".../nonlinear/eps_+0.0010")."""
    run_dir = Path(run_dir)
    return BSVasprun(str(run_dir / "vasprun.band.xml")).get_band_structure(
        kpoints_filename=str(run_dir / kpoints_file), line_mode=True)


def kidx(bs, frac, tol=2e-3):
    """Index of the first k-point of bs at fractional coordinates frac."""
    for i, kp in enumerate(bs.kpoints):
        if np.allclose(kp.frac_coords, frac, atol=tol):
            return i
    raise ValueError(f"k-point {frac} not on path")


def core_alignment(run_dir):
    """Average electrostatic potential at the cores in run_dir/OUTCAR.band [eV]:
    the common reference for comparing band energies across strained cells."""
    outcar = Path(run_dir) / "OUTCAR.band"
    V = _core_potential(outcar.read_text())
    if V is None:
        raise ValueError(f"no core-potential block in {outcar}")
    return V
