# Equilibrium Si in VASP — inputs, outputs and units

This is the reference for the unstrained silicon run. It covers which files go in, what each setting does, where each number in `OUTCAR` comes from, and in which unit VASP prints it. The run is the $\varepsilon = 0$ point that every strain channel differences against, so its settings are the settings of every strained run. All values are from the synced ASC run on VSC-5 (VASP 6.6.0) unless they are marked as coming from the earlier stud2 run.

## 1. The run at a glance

| Property | Value | Note |
|---|---|---|
| Material | Si, diamond structure | 2 atoms in the primitive fcc cell |
| Lattice constant | $a = 5.43$ Å | experimental; the PBE minimum is near $5.47$ Å |
| Cell volume | $V = a^3/4 = 40.026$ Å$^3$ | the fcc primitive cell is a quarter of the cube |
| Symmetry | space group $Fd\bar3m$, point group $O_h$ (48 operations) | each Si sits on a $T_d$ site |
| Valence electrons | $N_{el} = 8$ (4 per Si) | 4 occupied bands, no spin |
| Functional | PBE, PAW | gives about half the experimental Si gap |
| Residual pressure | $19.04$ kB | comes from $a \neq a_0^{\text{PBE}}$ (§6) |
| Band gap | $\approx 0.57$ eV on the line path; $0.617$ eV on the SCF mesh | indirect, Γ → Δ; experiment $1.17$ eV at 0 K |
| Code, machine | VASP 6.6.0 on VSC-5 `zen3_0512`, 64 MPI ranks | `NCORE = 4`, `NBANDS = 16` |

The stud2 run used different settings. Its numbers differ from these in the last digits, and in the k-point count:

| Setting | stud2 run | ASC run | Visible effect |
|---|---|---|---|
| VASP, cores | 6.3.0, 1 core | 6.6.0, 64 ranks | NBANDS follows the rank count unless pinned (§3.2) |
| `SIGMA` | 0.1 | 0.05 | occupations of 1.99998 become 2.00000 |
| `EDIFF` (SCF) | 1E-4 | 1E-6 | tighter eigenvalues |
| Symmetry | on (default) | `ISYM = 0` | 29 → 260 mesh k-points |
| `NBANDS` | default (8 on 1 core) | 16, pinned | the same bands on any machine |

## 2. Workflow — SCF on a mesh, then bands on a path

A band structure needs k-points along a continuous path through the high-symmetry points. The density, however, needs an integral over the whole Brillouin zone. One k-set cannot do both, so the jobscript runs two stages in one job.

**Stage A — SCF.** A self-consistent run on the uniform $8\times8\times8$ mesh converges the density and writes it to `CHGCAR`. This stage owns every quantity that is a zone integral: the density, $E_F$, `TOTEN` and the stress.

**Stage B — non-SCF bands.** With `ICHARG = 11`, VASP reads that `CHGCAR`, keeps the density fixed, and solves for the eigenvalues along the line path. Without it, VASP would run a fresh SCF on the path. The path samples lines, not the zone, so that density would be wrong. With `ISTART = 0` the eigenvectors still start from random numbers and converge iteratively at every path point. Stage B can therefore fail to converge like any SCF, and it needs the same convergence guard as Stage A.

| | Stage A — SCF | Stage B — bands |
|---|---|---|
| `ICHARG` | 2, superposition of atomic densities | 11, read `CHGCAR` and freeze it |
| KPOINTS | $8\times8\times8$ Γ-centred mesh, 260 points | line path L–Γ–X–K–Γ, 160 points |
| Delivers | density, $E_F$, `TOTEN`, stress, $\bar V$ | $\varepsilon_n(\mathbf k)$, band edges, gap, $k_0$ |
| Kept as | `OUTCAR.scf`, `vasprun.scf.xml`, `OSZICAR.scf`, `CHGCAR` | `OUTCAR.band`, `vasprun.band.xml` |

VASP overwrites `OUTCAR`, `OSZICAR` and `vasprun.xml` in Stage B. The jobscript therefore copies the Stage-A files to `.scf` names before Stage B starts. It also deletes all old outputs before Stage A, because a stale file from an earlier run looks just as valid as a fresh one. `vaspout.h5`, written because this build has HDF5, is not copied per stage and holds the band run.

Every quantity has one file it belongs to:

| Quantity | Read from | Why |
|---|---|---|
| `ICHARG`, `NKPTS`, convergence | the stage's own `OUTCAR` | settings belong to their stage |
| $E_F$, `TOTEN`, stress, pressure | `OUTCAR.scf` | zone integrals; meaningless on a path |
| $\bar V$ | `OUTCAR.scf` | alignment reference (§4.8) |
| VBM, CBM, gap, $k_0$ | `OUTCAR.band`, `vasprun.band.xml` | only the path reaches the Δ minimum |
| DOS | `OUTCAR.scf` | needs the whole zone |

A quick check of which run a `vasprun.xml` came from: `Vasprun(...).actual_kpoints` has 260 entries for the SCF and 160 for the band run. Scattered points mean the mesh; a stepping path ($0.5, 0.5, 0.5 \to 0.487\ldots \to$ Γ) means the line run.

## 3. Input files

| File | Role |
|---|---|
| `POSCAR` | lattice vectors and atomic positions; strain is applied here |
| `POTCAR` | PAW_PBE Si potential; fixes the ionic potential and the valence count; never edited |
| `INCAR` | calculation settings, one file per stage: `INCAR.scf`, `INCAR.band` |
| `KPOINTS` | Brillouin-zone sampling, one file per stage: `KPOINTS.mesh`, `KPOINTS.line` |

### 3.1 POSCAR

```
Si diamond
5.43
 0.0 0.5 0.5
 0.5 0.0 0.5
 0.5 0.5 0.0
Si
 2
Direct
 0.00 0.00 0.00
 0.25 0.25 0.25
```

| Line | Content | Meaning |
|---|---|---|
| 1 | comment | ignored by VASP |
| 2 | `5.43` | universal scale factor in Å; here the lattice constant $a$ |
| 3–5 | lattice vectors | fcc primitive vectors, in units of the scale factor |
| 6–7 | `Si`, `2` | species and count: the two-atom diamond basis |
| 8 | `Direct` | positions are fractional coordinates of the lattice vectors |
| 9–10 | $(0,0,0)$, $(\tfrac14,\tfrac14,\tfrac14)$ | the diamond basis; atom 2 sits at $a/4\,(1,1,1) = (1.3575, 1.3575, 1.3575)$ Å |

Strain enters only through the lattice vectors. For the hydrostatic sweep we scale the whole lattice matrix, $\mathbf A(\varepsilon) = \mathbf A_0\,(1+\varepsilon)$, with

$$\varepsilon \in \{-0.010,\ -0.005,\ -0.002,\ 0,\ +0.002,\ +0.005,\ +0.010\}.$$

Here $\varepsilon$ is the strain *per axis*, so $\operatorname{tr}\varepsilon = 3\varepsilon$ and $\Delta V/V \approx 3\varepsilon$. Deformation potentials defined per unit $\operatorname{tr}\varepsilon$ are therefore one third of the slopes against this $\varepsilon$ (§7).

The positions are fractional, so the atoms follow the cell automatically. When we build strained cells in ASE, `set_cell(..., scale_atoms=True)` moves the atoms with the cell. With `scale_atoms=False` the Cartesian positions stay fixed and the fractional coordinates drift. ASE and pymatgen both write the scale factor as 1.0 and fold $a$ into the vectors, which is harmless. We write the positions with `direct=True`.

### 3.2 INCAR

| Tag | `INCAR.scf` | `INCAR.band` | Meaning |
|---|---|---|---|
| `ISTART` | 0 | 0 | no `WAVECAR` read; wavefunctions start from random numbers |
| `ICHARG` | 2 | 11 | initial density from atomic superposition / read `CHGCAR` and keep it fixed |
| `ENCUT` | 320 | 320 | plane-wave cutoff (eV); $1.3\times$ `ENMAX`, the usual choice when stresses are read; identical in every run |
| `ISMEAR` | 0 | 0 | Gaussian smearing, suited to a gapped system |
| `SIGMA` | 0.05 | 0.05 | smearing width (eV); a numerical width, not an electron temperature |
| `EDIFF` | 1E-6 | *not set: 1E-4 default* | stop criterion (eV) on the energy change between electronic steps; must be set explicitly in both (the default is too loose for masses) |
| `ISYM` | 0 | 0 | symmetry off; the mesh is reduced by time reversal only, so every strained run uses the same k-set |
| `NBANDS` | 16 | 16 | bands computed: 4 occupied + 12 empty, a convergence buffer for bands 5–6 |
| `NCORE` | 4 | 4 | ranks per band; $64/4 = 16$ band groups, which divides `NBANDS` |
| `LCHARG` | .TRUE. | — | writes `CHGCAR` for Stage B |
| `LORBIT` | — | 11 | orbital projections, for fat bands and band character |
| `GGA` | PE | PE | PBE; the same as the POTCAR default (`LEXCH = PE`) |
| `NSW` | 0 | *0 default* | no ionic steps |
| `IBRION` | *−1 default* | *−1 default* | ions never move (default when `NSW = 0`) |
| `ISIF` | *2 default* | *2 default* | stress is computed; the cell never changes |
| `PREC` | *Normal default* | *Normal default* | FFT grids and internal precision |
| `LREAL` | *.FALSE. default* | *.FALSE. default* | projectors in reciprocal space; exact for small cells |
| `NELM` | *60 default* | *60 default* | maximum number of electronic steps |
| `LWAVE` | *.TRUE. default* | *.TRUE. default* | writes `WAVECAR` |
| `LVHAR` | *.FALSE. default* | — | `.TRUE.` writes the Hartree + ionic potential to `LOCPOT`, for planar-average alignment |

Three of these rows are easy to misread.

**The applied strain lives in the lattice vectors.** No setting can undo it, since `ISIF = 2` never changes the cell. `NSW = 0` freezes something else: the *internal* coordinates. That is exact for strains with only diagonal components (hydrostatic, or uniaxial along a cube axis), because there symmetry forces zero force on every atom. It is not exact for shear. There the two fcc sublattices shift against each other (the Kleinman internal displacement), so sheared cells need an ionic relaxation before the SCF.

**`NBANDS` depends on the rank count unless we pin it.** VASP splits the ranks into band groups of `NCORE` ranks each and rounds `NBANDS` up to a multiple of the number of groups, $N_{\text{ranks}}/(\texttt{KPAR}\cdot\texttt{NCORE})$. With the default `NCORE = 1` on 64 ranks, `NBANDS` becomes 64. So whenever `-N` or `--tasks-per-node` changes, we redo that division, and we check `NBANDS=` in the `OUTCAR`.

**PBE is the physical approximation in the Kohn–Sham Hamiltonian;** the PAW frozen core is the other one. `ENCUT`, the mesh and `SIGMA` are numerical parameters and converge.

### 3.3 KPOINTS

The mesh, `KPOINTS.mesh`:

```
Regular 8 x 8 x 8 mesh centred at Gamma
0
Gamma
 8 8 8
 0 0 0
```

The third line decides the centring. `Gamma` gives a Γ-centred mesh; `Monkhorst-Pack` with an even subdivision shifts the mesh off Γ. The output shows which one ran. Γ is k-point 1, and with `ISYM = 0` the 512 mesh points reduce by time reversal alone ($\mathbf k \leftrightarrow -\mathbf k$) to $(8^3+8)/2 = 260$. The 8 time-reversal-invariant points count once, with weight $1/512$; the other 252 carry $2/512$. With full symmetry, the same mesh reduces to 29 irreducible points, as in the stud2 run.

We keep the same subdivisions for every strain, so every run samples the same fractional k-set. The absolute k-density changes by about $3\varepsilon$, and that is harmless.

The line path, `KPOINTS.line`:

```
band structure
40
Line-mode
Reciprocal
  0.500 0.500 0.500   ! L
  0.000 0.000 0.000   ! Gamma
  0.000 0.000 0.000   ! Gamma
  0.500 0.000 0.500   ! X
  0.500 0.000 0.500   ! X
  0.375 0.375 0.750   ! K
  0.375 0.375 0.750   ! K
  0.000 0.000 0.000   ! Gamma
```

The path has 4 segments of 40 points each, 160 in total. pymatgen takes the tick labels from the `!` comments, so every end point carries its own label.

| Label | Fractional (reciprocal basis) | Cartesian ($2\pi/a$) | Where in the zone |
|---|---|---|---|
| Γ | $(0, 0, 0)$ | $(0, 0, 0)$ | zone centre; VBM |
| X | $(\tfrac12, 0, \tfrac12)$ | $(0, 1, 0)$ | centre of a square face, $\langle100\rangle$ |
| L | $(\tfrac12, \tfrac12, \tfrac12)$ | $(\tfrac12, \tfrac12, \tfrac12)$ | centre of a hexagonal face, $\langle111\rangle$ |
| K | $(\tfrac38, \tfrac38, \tfrac34)$ | $(\tfrac34, \tfrac34, 0)$ | midpoint of an edge shared by two hexagonal faces, $\langle110\rangle$ |
| Δ minimum | $(0.425, 0, 0.425)$ | $(0, 0.85, 0)$ | CBM, $0.85\,\Gamma X$ |
| nearest mesh point | $(0.375, 0.375, 0)$ | $(0, 0, 0.75)$ | $0.75\,\Gamma X$; where the SCF mesh puts its CBM |

The fractional coordinates of reciprocal-lattice points do not change under any homogeneous strain, because the lattice and its reciprocal deform together. Γ, X and L are half reciprocal-lattice vectors, so they stay at their places in the strained zone. K is an edge point and keeps its fractional coordinates only under hydrostatic strain. For the hydrostatic sweep, then, one `KPOINTS.line` serves every run.

Under uniaxial or shear strain the six Δ valleys split and their minima move. The path has a single Γ–X segment and therefore sees one valley only. The splitting needs a Γ–X segment for each inequivalent direction, and $k_0$ has to be relocated at every strain.

## 4. Reading OUTCAR, top to bottom

### 4.1 Header, INCAR echo and parallel layout

The header records the VASP version, the date and the parallel layout, and then VASP echoes the `INCAR` back. We check the echo for anything that was silently overridden. `NBANDS` is the first candidate, because VASP raises it to fit the band groups (§3.2). `grep "NBANDS=" OUTCAR.scf` must print 16. At the very end, `Elapsed time (sec)` gives the wall time. For a 2-atom cell each stage takes seconds.

### 4.2 POTCAR

```
PAW_PBE Si 05Jan2001
ZVAL  =  4.000      4 valence electrons per Si
ENMAX = 245.345     recommended minimum ENCUT (eV)
LEXCH = PE          PBE exchange-correlation
```

`ENCUT = 320` eV is $1.3\times$ `ENMAX`. That margin keeps the Pulay stress small, which matters because we read stresses.

### 4.3 Structure

```
LATTYP: Found a face centered cubic cell.
ALAT   = 5.4300000000
volume of cell :  40.0258
NIONS  = 2
NELECT = 8.0000
```

VASP recognises the fcc lattice, the 2 atoms and the 8 electrons. In the stud2 run, with symmetry on, it also reported $T_d$ as the point symmetry of the static configuration and $O_h$ as the point group of the full space group, with 48 operations. The difference is the fractional translations: $O_h$ holds for the crystal ($Fd\bar3m$), while each atom's own site has only $T_d$.

### 4.4 k-points and plane waves

`NKPTS` is 260 in `OUTCAR.scf` and 160 in `OUTCAR.band`. Next, VASP lists the number of plane waves at each k-point, about 531 at Γ and at most 534. The count follows from `ENCUT` and the cell alone. The basis is every $\mathbf G$ inside a sphere of radius $G_{\max} = \sqrt{\texttt{ENCUT}/3.81\ \text{eV·Å}^2} = 9.17$ Å$^{-1}$, and each reciprocal-lattice point occupies $(2\pi)^3/V$, so

$$N_{\text{pw}} \approx \frac{\tfrac43\pi G_{\max}^3}{(2\pi)^3/V} = \frac{V\,G_{\max}^3}{6\pi^2} = 520.$$

A count near 6, as in the first crashed run, means the cell volume is wrong.

### 4.5 Electronic convergence

```
Iteration 1( 1): total energy-change: -0.284E+01
Iteration 1( 2): total energy-change: -0.128E+02
...
aborting loop because EDIFF is reached
```

The energy change between electronic steps shrinks until it drops below `EDIFF`. The `aborting loop because EDIFF is reached` line is the proof of convergence, and the jobscript requires it. If `NELM` (60) runs out first, VASP 6 prints `aborting loop EDIFF was not reached (unconverged)` instead. The message `reached required accuracy` belongs to ionic relaxations and never appears in a static run.

### 4.6 Energy decomposition

From the stud2 SCF, which has the same geometry, `ENCUT` and POTCAR; only `TOTEN` has been re-read for the ASC run:

| OUTCAR label | Value (eV) | Meaning |
|---|---|---|
| `alpha Z  PSCENC` | 3.364 | $G=0$ term of the local pseudopotential (its non-Coulomb average times the electron count) |
| `Ewald energy  TEWEN` | −228.564 | ion–ion electrostatics |
| `-Hartree energ  DENC` | −14.928 | double-counting correction of the classical electron–electron repulsion |
| `-V(xc)+E(xc)  XCENC` | −17.959 | exchange–correlation double-counting correction |
| `PAW double counting` | … | PAW one-centre corrections |
| `eigenvalues  EBANDS` | 6.158 | sum of occupied Kohn–Sham eigenvalues |
| `atomic energy  EATOM` | 206.131 | energy of the POTCAR reference atoms |
| `free energy  TOTEN` | −10.837 | the total |

`TOTEN` is measured from the POTCAR reference atoms, so it is not a cohesive energy; only differences between runs with the same POTCARs mean anything. Deformation potentials use eigenvalues, not `TOTEN`. `TOTEN`$(\varepsilon)$ enters only elastic checks.

### 4.7 Fermi level and eigenvalues

```
E-fermi :   6.0333     XC(G=0):  ...     alpha+bet :  ...
```

In a system with a gap, the printed $E_F$ has no physical meaning. VASP finds it by bisection until the occupations add up to $N_{el}$, and every energy in the gap satisfies that equally well. It lands at an arbitrary point, here $0.20$ eV above the VBM. It says nothing about n- or p-type, it is never an alignment reference, and the chemical potential of the transport layer is set from the doping. `XC(G=0)` and `alpha+bet` are internal $G=0$ terms of the potential; we do not use them.

The eigenvalues come in one block per k-point. The k-vector is given in fractional coordinates:

```
k-point     1 :       0.0000    0.0000    0.0000      <- Γ
band No.  band energies     occupation
    1      -6.1291      2.00000     <- Γ1, bottom of the valence band
    2       5.8325      2.00000     <- Γ25', VBM, threefold
    3       5.8325      2.00000
    4       5.8325      2.00000
    5       8.3996      0.00000     <- Γ15, threefold; not the global CBM
    6       8.3996      0.00000
    7       8.3996      0.00000
    8       9.2095      0.00000     <- Γ2'
```

The occupations are 2 (full) and 0 (empty), since there is no spin. We split the bands by counting rather than by occupation: $N_{el}/2 = 4$ bands are occupied, so $\text{VBM} = \max_{\mathbf k}\varepsilon_{4\mathbf k}$ and $\text{CBM} = \min_{\mathbf k}\varepsilon_{5\mathbf k}$. The occupations serve only as a check.

On the SCF mesh this gives VBM $= 5.8325$ eV at Γ and CBM $= 6.4493$ eV at the $0.75\,\Gamma X$ mesh point, so a gap of $0.617$ eV. The true minimum lies at $0.85\,\Gamma X$, which only the line path reaches: gap $\approx 0.57$ eV. The band index is ordered by energy at each k-point, so a band changes identity wherever two bands cross.

### 4.8 Average electrostatic potential at the cores

```
average (electrostatic) potential at core
     1 -83.2423       2 -83.2423
```

This is the electrostatic potential averaged over a small test-charge sphere around each nucleus. VASP prints the test-charge radius between the two lines. Both atoms carry the same value, because inversion maps one onto the other. This value is the alignment reference, $E^{\text{al}} = E - \bar V$. The reason is that eigenvalues have no absolute zero: in a periodic cell the $\mathbf G = 0$ part of the electrostatic potential diverges and is set to zero, so every $\varepsilon_{n\mathbf k}$ is measured from the cell-average potential, a zero that moves when the cell is strained.

Alignment is needed only for absolute single-band shifts across runs: the hydrostatic $a$ and, through it, $\Xi_d = a - \Xi_u/3$. Differences inside one run need no reference. That covers the gap and the valley splitting $E_x - E_y = \Xi_u(\varepsilon_{xx}-\varepsilon_{yy})$. Aligning to $E_F$ would feed its arbitrary in-gap position straight into $a$.

### 4.9 Stress

```
FORCE on cell =-STRESS in cart. coord.  units (eV):
Direction    XX          YY          ZZ          XY          YZ          ZX
...
Total       0.47557     0.47557     0.47557    -0.00000    -0.00000     0.00000
in kB      19.03639    19.03639    19.03640    -0.00010    -0.00004     0.00000
external pressure =       19.04 kB
```

The components above `Total` are the individual contributions (Ewald, Hartree, kinetic, …) in eV. Units, sign convention and the symmetry test are in §6. Elastic constants do not come from `LEPSILON`, which is the dielectric response. They come from finite strains with `IBRION = 6` and `ISIF` $\geq 3$, printed as `TOTAL ELASTIC MODULI (kBar)`.

### 4.10 Forces

```
POSITION                          TOTAL-FORCE (eV/Angst)
  0.00000  0.00000  0.00000      -0.000000  -0.000000   0.000000
  1.35750  1.35750  1.35750       0.000000   0.000000  -0.000000
total drift:                     -0.000000  -0.000000  -0.000000
```

The forces vanish by symmetry, not because the atoms were relaxed: at the $T_d$ sites no direction is singled out. Under shear this symmetry is gone. Nonzero forces then appear here, and that is the internal relaxation the sheared cells need (§3.2).

### 4.11 Final energy

```
free  energy   TOTEN  =       -10.83681822 eV
energy  without entropy=  ...    energy(sigma->0) =  ...
```

`TOTEN` includes the smearing entropy; `energy(sigma->0)` extrapolates to zero smearing and is the one to use for total energies. For gapped Si the three agree to below $0.01$ meV. That was already true at `SIGMA = 0.1` in the stud2 run, and it holds even better at 0.05.

## 5. Band-structure plots

pymatgen is our working tool, because the later steps (locating the CBM with `get_cbm()`, building the k-patches) already use its objects.

```python
from pymatgen.io.vasp import BSVasprun
from pymatgen.electronic_structure.plotter import BSPlotter

vrun = BSVasprun("outputs/vasprun.band.xml")
bs = vrun.get_band_structure(kpoints_filename="outputs/KPOINTS.line", line_mode=True)
BSPlotter(bs).show()

gap, cbm = bs.get_band_gap(), bs.get_cbm()   # gap["energy"], gap["transition"], cbm["kpoint"]
```

Two things must match for this to work. The `vasprun.xml` must come from the line run (160 k-points, not the 260 of the mesh), and `kpoints_filename` must be the line `KPOINTS` that run used, since that file carries the labels. `line_mode=True` returns a `BandStructureSymmLine`, the object `BSPlotter` draws. For a system with a gap, `BSPlotter` puts the zero at the VBM, even though the axis is labelled $E - E_f$.

On a mesh run, `get_cbm()` returns an arbitrary member of the six-fold Δ star. So valley directions are always derived from the computed $\mathbf k$ in Cartesian coordinates, never hardcoded. On the line path there is a single Γ–X segment, and the answer is unique.

The plot reproduces PBE silicon. The VBM is at Γ, where heavy and light holes meet in the threefold $\Gamma_{25'}$. The CBM lies on Δ at $0.85\,\Gamma X$, $0.58$ eV above it, and $X_1$ sits at $0.72$ eV. Further levels: $L_{3'}$ at $-1.2$ eV, $X_4$ at $-2.85$ eV, $\Gamma_{15}$ at $2.57$ eV and $\Gamma_{2'}$ at $3.38$ eV. The sharp touchings higher up are band crossings drawn as touchings, because the bands are sorted by energy at each k-point.

**py4vasp** reads `vaspout.h5`, which only an HDF5 build writes. The 6.6.0 build on VSC-5 is one; the stud2 build was not, which is why the pipeline is built on pymatgen and `vasprun.xml`. `py4vasp.Calculation.from_path("outputs/").band.plot()` shifts the energies by VASP's $E_F$, so the VBM lands slightly below zero.

For the hydrostatic sweep, three strains show the physics: $\varepsilon = -0.01, 0, +0.01$. Cubic symmetry is kept, so no degeneracy splits and no valley separates from the others; each band only shifts by its own deformation potential, and the gap opens under tension. We overlay the runs with `BSPlotter(bs0).add_bs([bs_minus, bs_plus])`. Aligning each run at its VBM compares band shapes. Aligning to $\bar V$ shows the absolute shifts, which are what the deformation potentials measure.

## 6. Units and conventions

VASP works in two base units: the **electronvolt** for energy and the **ångström** for length ($1$ Å $= 10^{-10}$ m). Every number in `OUTCAR` is built from these two, and only the stress is converted to another unit before printing. Once we know how a quantity is built, its unit follows. A wrong unit then shows up as a wrong derivation rather than as a surprise.

| Quantity | VASP unit | Built as | This run |
|---|---|---|---|
| `ENCUT` | eV | kinetic energy of the shortest plane wave in the basis | $320$ |
| `SIGMA` | eV | smearing width of the occupations | $0.05$ |
| `EDIFF` | eV | stop criterion on the energy change between electronic steps | $10^{-6}$ (SCF) |
| $\varepsilon_{n\mathbf k}$, $E_F$, $\bar V$ | eV, all on one arbitrary common zero | eigenvalues, Fermi level, core potential | VBM $= 5.8325$, $\bar V = -83.24$ |
| `TOTEN` | eV per cell | free energy relative to the POTCAR reference atoms | $-10.837$ (2 atoms) |
| lattice vectors, positions | Å; positions Cartesian or fractional | POSCAR scale × vectors | $a = 5.43$ |
| volume | Å$^3$ | $\mathbf a_1\cdot(\mathbf a_2\times\mathbf a_3)$ | $40.026$ |
| force | eV/Å | $-\partial E/\partial x$ | $0$ by symmetry |
| stress, pressure | eV/Å$^3$ internally; printed in eV ($\sigma V$) and kB | $\frac{1}{V}\,\partial E/\partial\varepsilon$ | $0.47557$ eV $= 19.04$ kB |
| elastic moduli (`IBRION = 6`, `ISIF` $\geq 3$) | kBar | $\partial\sigma/\partial\varepsilon$ | divide by 10 for GPa |

`ENCUT` is a resolution, not a property of the cell. The basis keeps the plane waves with $\hbar^2|\mathbf k+\mathbf G|^2/2m_e <$ `ENCUT`. With $\hbar^2/2m_e = 3.81$ eV·Å$^2$, our $320$ eV keeps $|\mathbf k+\mathbf G| \le 9.17$ Å$^{-1}$, a shortest wavelength of $0.69$ Å.

Energies convert to temperatures through $k_B = 8.617\times10^{-5}$ eV/K. At $300$ K, $k_BT = 25.9$ meV, and $1$ eV is the thermal energy at $11\,600$ K. `SIGMA` is only a numerical width for the occupations, not an electron temperature; the transport layer sets its own $T$.

The **stress** is an energy density, $\sigma = \frac{1}{V}\,\partial E/\partial\varepsilon$ with $\varepsilon$ dimensionless, so VASP computes it in eV/Å$^3$. The stress block prints it twice: the `Total` line in eV, which is $\sigma V$, and the `in kB` line in kilobar. Since $1$ bar $= 10^5$ Pa, $1$ kB $= 0.1$ GPa. The bridge between the two lines is

$$1\ \frac{\text{eV}}{\text{Å}^3} = \frac{1.602\times10^{-19}\ \text{J}}{10^{-30}\ \text{m}^3} = 160.2\ \text{GPa} = 1602\ \text{kB},$$

and on this run $0.47557\ \text{eV}\times 1602.18/40.026\ \text{Å}^3 = 19.036$ kB, exactly the `in kB` line. py4vasp uses the same factor, $1602.18/V$, to rebuild the `Total` line from the kB values it stores.

Two conventions come with that line. The block header, `FORCE on cell =-STRESS`, says VASP prints the **pressure sign**: positive means the cell is compressed and pushes outward, so the physical stress is the negative of the printed value. The six components come in the order XX YY ZZ XY YZ ZX, which is not the Voigt order xx yy zz yz xz xy. The codes around VASP handle both conventions differently, and this is where most unit bugs enter:

| Convention | VASP (`OUTCAR`) | pymatgen | ASE | py4vasp |
|---|---|---|---|---|
| stress unit | kB, plus $\sigma V$ in eV | kB (`vasprun.xml` passed through unconverted) | eV/Å$^3$ | kB |
| stress sign | pressure sign, compression $> 0$ | as VASP | physical, tension $> 0$ (negates) | as VASP |
| component order | XX YY ZZ XY YZ ZX | full $3\times3$ | Voigt; reorders `[0, 1, 2, 4, 5, 3]` | full $3\times3$ |
| k-point coordinates | fractional in the eigenvalue blocks; $2\pi/$SCALE in the k-point list; reciprocal vectors printed without $2\pi$ | `cart_coords` in Å$^{-1}$, $2\pi$ included | — | — |

ASE's reader (`ase/calculators/vasp/vasp.py`) does the whole conversion in one line: it negates, reorders, and multiplies by `1e-1 * units.GPa`. Whenever we take a stress from any of these tools, we first check which column we are in, and only then use the sign.

At $\varepsilon = 0$, cubic symmetry forces an isotropic stress, $\sigma_{ij} = -p\,\delta_{ij}$. `OUTCAR.scf` passes this test: the diagonal agrees to $10^{-5}$ kB and the off-diagonals stay at or below $10^{-4}$ kB. The value $p = 19$ kB comes from our choice of lattice constant, not from an error. We run at the experimental $a = 5.43$ Å while the PBE minimum sits near $5.47$ Å, and $p \approx 3B\ln(a_0/a)$ with $B \approx 89$ GPa gives $18$–$20$ kB. The reference is therefore not stress-free, and any stress taken from a strained run means $\sigma(\varepsilon) - \sigma(0)$.

The offset does not leak into $\pi$. The conversion uses $S_{11} - S_{12} = 1/(C_{11} - C_{12})$, and the pressure derivatives of $C_{11}$ and $C_{12}$ are both about 4 and nearly cancel. A $1.9$ GPa offset therefore moves $C_{11} - C_{12}$ by well under $1\,\%$.

`OUTCAR.band` fails the same test. It shows $146$, $135$ and $197$ kB on the diagonal, up to $-18$ kB off it, and an external pressure of $159.5$ kB, which is the mean of that diagonal. The kinetic and non-local stress terms are integrals over the Brillouin zone, and the line path replaces the zone by lines. The band-run stress therefore means nothing and is not even cubic. We read stress, pressure and `TOTEN` from `OUTCAR.scf` only.

On the strain side, $\varepsilon$ is a ratio of lengths and carries no unit. Every response therefore inherits the unit of the quantity that responds:

| Quantity | Definition | Unit | Literature convention |
|---|---|---|---|
| deformation potential $\Xi$ | $\partial E/\partial\varepsilon$ | eV | eV |
| effective mass $m^*$ | $\hbar^2/(\partial^2 E/\partial k^2)$, i.e. $m^*/m_e = 7.62\ \text{eV·Å}^2/E''$ | $m_e$ | $m_e$ |
| elastic constant $C$ | $\partial\sigma/\partial\varepsilon$ | GPa | GPa; VASP prints kBar |
| compliance $S$ | $C^{-1}$ | GPa$^{-1}$ | TPa$^{-1}$ $= 10^{-12}$ Pa$^{-1}$ |
| elastoresistance $m$ | $(\Delta\rho/\rho)/\varepsilon$ | dimensionless | — |
| piezoresistance $\pi$ | $(\Delta\rho/\rho)/\sigma$ | Pa$^{-1}$ | $10^{-11}$ Pa$^{-1}$ $\equiv$ Smith's $10^{-12}$ cm$^2$/dyn |

DFT gives us the response to strain, the dimensionless **elastoresistance** $m$. The measured **piezoresistance** is the response to stress, so it carries Pa$^{-1}$. The compliance converts one into the other, $\pi = m\,S$; for the cubic difference channel this reads $\pi_{11} - \pi_{12} = (m_{11} - m_{12})(S_{11} - S_{12})$.

Smith (1954) quoted $\pi$ in $10^{-12}$ cm$^2$/dyn. Since $1$ dyn/cm$^2 = 0.1$ Pa, that is numerically the same as $10^{-11}$ Pa$^{-1}$, which is why his numbers carry over unchanged. In practice, $\pi_{11} = -85\times10^{-11}$ Pa$^{-1}$ means a tensile $100$ MPa along [100] lowers $\rho$ by about $8.5\,\%$.

The physics lives in eV, Å and dimensionless strain. kB, GPa and Pa$^{-1}$ appear only where we hand results to mechanics.

## 7. Hydrostatic deformation potentials — the stud2 sweep

The stud2 sweep fitted the aligned band edges linearly against the per-axis $\varepsilon$ of §3.1. Per unit $\operatorname{tr}\varepsilon = 3\varepsilon$, which is the convention of the definitions below, each slope is divided by 3:

| Quantity | Slope vs per-axis $\varepsilon$ | Per unit $\operatorname{tr}\varepsilon$ | Meaning |
|---|---|---|---|
| $a_c$ | 8.30 eV | 2.77 eV | shift of the aligned conduction edge |
| $a_v$ | 3.39 eV | 1.13 eV | shift of the aligned valence edge |
| $a_{\text{gap}} = a_c - a_v$ | 4.92 eV | 1.64 eV | shift of the gap; reference-free |

These numbers are superseded. The edges came from the SCF mesh, so the "CBM" was the $0.75\,\Gamma X$ mesh point rather than the Δ minimum, and the run used `EDIFF = 1E-4`. The validated value, $a = +1.83$ eV per unit $\operatorname{tr}\varepsilon$ and referenced to $\bar V$, lives in `Hydrostatic_exploration.ipynb` and PROJECT_STATE.

For the conduction valleys, the hydrostatic constant is $a = \Xi_d + \tfrac13\Xi_u$. Herring–Vogt $\Xi_d$ is the shift for strain perpendicular to the valley axis, so the two differ in magnitude and in sign for Si. Whichever symbol appears in a table must match this definition.

The stud2 note "$\Delta E_g \to \Delta n \to \Delta\sigma$" holds only for intrinsic carriers. In doped n-Si, as in Smith's samples, the electron density is fixed by the donors, so a change of the gap does not change $n$. Hydrostatic strain shifts all six Δ valleys by the same $a\,\operatorname{tr}\varepsilon$, so it cannot repopulate them. Under Herring–Vogt, constant-τ RTA it therefore produces no resistance change at all: $\pi_{11} + 2\pi_{12} = 0$, the trace theorem.

The piezoresistive signal is carried by $\Xi_u$, through the valley splitting under uniaxial strain. The hydrostatic channel contributes the $\bar V$-referenced $a$, which together with $\Xi_u$ fixes $\Xi_d$.

## 8. Grep cheat sheet

Run on the cluster in `Strain_Sweeps/Equilibrium`, or locally in `outputs/`:

```bash
grep "NBANDS=" OUTCAR.scf                        # must print 16
grep "aborting loop" OUTCAR.scf OUTCAR.band      # convergence of each stage
grep EDIFF OUTCAR.band                           # must not be 0.1E-03
grep "NKPTS" OUTCAR.scf OUTCAR.band              # 260 and 160
grep "plane waves" OUTCAR.scf | head             # basis size per k-point, ~530
grep "E-fermi" OUTCAR.scf                        # arbitrary inside the gap
grep "free  energy   TOTEN" OUTCAR.scf | tail -1 # total energy (eV)
grep -B1 "in kB" OUTCAR.scf                      # stress: Total (eV) and in kB
grep "external pressure" OUTCAR.scf | tail -1    # 19.04 kB
grep "volume of cell" OUTCAR.scf | tail -1       # 40.03 Å^3
grep -A4 "average (electrostatic)" OUTCAR.scf    # V_avg for alignment
grep -A10 "k-point     1 :" OUTCAR.scf           # eigenvalues at the first k-point (Γ)
```
