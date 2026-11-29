"""
Shared inputs and settings for all strain channels (hydrostatic, uniaxial, shear),
plus small helpers to use them consistently.

Inputs only: values computed from runs (DFT c44, deformation potentials, ...) live in
DPT_results.csv via results_io.py, so there is one source for each number.

Usage from a notebook one folder down (e.g. VASP/Shear/):
    import sys; sys.path.insert(0, "..")
    import params as P
After editing this file, restart the kernel or run importlib.reload(P).
"""


# ---------- strain ranges (tensor strain, dimensionless) ----------
# Nonlinear set: 0.3-1.6 GPa of shear stress (2*c44*eps). Kept for the large-stress regime.
STRAINS_NONLINEAR = [-0.010, -0.005, -0.002, 0.000, +0.002, +0.005, +0.010]

# Linear-response set for pi coefficients. Smith (1954) measured at 1-10 MPa, i.e. shear
# eps_xy ~ 6.5e-6 - 6.5e-5; that is below the numerical noise floor, so we go as low as
# a few 1e-4 and check that pi levels off as |eps| -> 0.
# Hydrostatic needs no new runs: it keeps the cubic symmetry, no degeneracy splits,
# and the response stays linear up to the larger strains.
STRAINS_LINEAR = [-0.0010, -0.0005, -0.0002, 0.0000, +0.0002, +0.0005, +0.0010]

EPS_REF = 0.0                       # reference (unstrained) run; rerun inside each series


def eps_tag(e):
    '''Folder label for a strain: 0.0005 -> "eps_+0.0005". 4 decimals: steps below 1e-4 would collide.'''
    return f"eps_{e:+.4f}"


# ---------- structure ----------
A0        = 5.43                    # Angstrom, lattice constant used for all strained cells
SUPERCELL = (2, 2, 2)               # e-ph step 1 (finite displacements), 16 atoms

# Occupied (valence) bands per spin in the 2-atom Si cell: 2 atoms x 4 valence electrons / 2 electrons per band.
# With 0-based band indices (numpy, pymatgen, vaspout.h5) the bands 0..3 are valence and index 4 is the
# lowest conduction band; in the 1-based OUTCAR numbering the lowest conduction band is band 5.
N_VALENCE_BANDS = 4


# ---------- k-points of the band-structure runs ----------
# Number of k-points on each segment of KPOINTS.line (X_par - Gamma and Gamma - X_perp) in the
# hydrostatic and uniaxial sweeps. With |Gamma-X| = 2*pi/a = 1.157 1/A this gives a step of
# 1.157/39 = 0.0297 1/A, which also sets the half-width of the effective-mass legs.
KPATH_POINTS_PER_SEGMENT = 40

# Number of k-points on each effective-mass leg (longitudinal and transverse) in mass_eps0/KPOINTS.line.
# Each leg spans 2*delta = 2*0.0297 1/A, so the spacing is 0.0593/29 = 0.0020 1/A; the parabola fit
# with half_window=5 then covers +-0.010 1/A, inside the range where m_l does not depend on the window.
MASS_LEG_POINTS = 30


# ---------- VASP INCAR settings (shared by relax / scf / band / e-ph) ----------
ENCUT  = 320                        # eV; transport runs must use the same ENCUT and PREC as step 1
PREC   = "Accurate"
GGA    = "PE"                       # PBE
ISMEAR = 0; SIGMA = 0.05            # Gaussian smearing, eV (relax/scf/step 1)
NBANDS = 16
EDIFF  = 1e-7                       # eV, electronic convergence (relax/scf/step 1)
EDIFF_TRANSPORT = 1e-8              # eV, e-ph transport runs

# Relaxation of the internal strain. The internal displacement is ~2.4 A per unit strain,
# i.e. ~5e-4 A at eps = 2e-4; with an optical force constant ~14 eV/A^2, a residual force
# of 1e-3 eV/A shifts the atom by ~7e-5 A (about 15 % of the signal). 1e-4 eV/A keeps it near 1 %.
EDIFFG_NONLINEAR = -1e-3            # eV/A, used for STRAINS_NONLINEAR
EDIFFG_LINEAR    = -1e-4            # eV/A, needed for STRAINS_LINEAR


# ---------- e-ph parameters ----------
POTIM           = 0.015             # A, finite-displacement step in step 1
MESHES          = [16, 32, 64, 96, 128]                              # KPOINTS_ELPH n x n x n
TIME_MESH       = {16: "00:10:00", 32: "01:00:00", 64: "00:40:00", 96: "02:00:00", 128: "10:00:00"}   # strain lowers symmetry -> more k-points
TEMPS           = [100.0, 300.0, 500.0]                              # K, ELPH_SELFEN_TEMPS
CARRIER_DEN     = [-1e17, 1e17]                                      # cm^-3, ELPH_SELFEN_CARRIER_DEN
CARRIER         = {1: "p-type", 2: "n-type"}                         # VASP channel N -> carrier, same order as CARRIER_DEN
SCATTERING      = "SERTA"                                            # ELPH_SCATTERING_APPROX
TRANSPORT_NEDOS = 401                                                # not yet convergence-tested (old runs: 701)


# ---------- constants ----------
HBAR = 6.582119569e-16              # eV s
KB   = 8.617333262e-5               # eV/K
C44_EXP = 79.6e9                    # Pa, Si, room temperature (experiment); DFT value is in DPT_results.csv
ME_C2   = 0.51099895e6              # eV,    m_e c^2
HBARC   = 1973.269804               # eV A,  hbar*c

HBAR2_OVER_2ME = HBARC**2 / (2 * ME_C2)   # hbar^2 / 2 m_e  [eV A^2]



B_SI_LIT = 97.9              # GPa, experimental bulk modulus of Si (reference values for sanity checks )

# Smith, Phys. Rev. 94, 42 (1954), room temperature, in 1e-11 Pa^-1 (n: 11.7 Ohm cm, p: 7.8 Ohm cm)
PI_SMITH = {"n": {"pi11": -102.2, "pi12": 53.4, "pi44": -13.6},
            "p": {"pi11": 6.6,    "pi12": -1.1, "pi44": 138.1}}
