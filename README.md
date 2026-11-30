# Multiscale Piezoresistivity Simulation Framework for Semiconductors

Piezoresistivity is the change in electrical conductivity of a material under mechanical deformation. This repository computes it for n-type silicon, starting from DFT band structures and ending with the response of a device in a finite-element model. No parameter is fitted to a measured resistivity: the transport inputs are DFT ground-state quantities, and the structure of the result follows from the cubic symmetry of the crystal. The results are compared with the measurements of Smith (1954).

This is MSc thesis work in Computational Materials Physics at the University of Vienna.


## The chain

```
DFT (VASP, PAW-PBE), strained cells
  -> band edges and curvatures at each strain
  -> deformation potentials a, Xi_u, Xi_d, d and effective masses m_l, m_t
  -> conductivity tensor sigma(eps): Herring-Vogt multivalley model, constant-tau RTA
  -> piezoresistive coefficients pi_11, pi_12, pi_44
  -> FEM device response

  in parallel, for the shear channel:
  -> electron-phonon scattering (VASP e-ph, SERTA) -> strain-dependent mobility tensor
```

Each stage is checked on its own (against an analytic limit, a symmetry requirement or a literature value) before its output is passed to the next stage, so that an error is found where it is made and not three stages later.


## Symmetry channels

A strain tensor in a cubic crystal splits into three irreducible parts, and each part is computed as its own strain series:

| Channel | Cell deformation | What it does to the bands | Gives |
|---|---|---|---|
| $\Gamma_1$, hydrostatic | `diag(1+ε, 1+ε, 1+ε)` | shifts the gap, no degeneracy is lifted | $a$, $dE_g/dP$, bulk modulus |
| $\Gamma_{12}$, uniaxial [100] | `diag(1+ε, 1, 1)` (clamped cell) | splits the six $\Delta$ valleys 2 + 4, carriers repopulate | $\Xi_u$, $\Xi_d$, $\pi_{11}$, $\pi_{12}$, $C_{11}$, $C_{12}$ |
| $\Gamma_{25'}$, [111] shear | off-diagonal ε, internal (Kleinman) relaxation | splits the valence top at $\Gamma$, leaves the $\Delta$ valleys degenerate at first order | $d$, $\pi_{44}$ |

The split is also how the code is organised: each channel has its own folder in `VASP/`, its own input generator and its own analysis notebook. Labels follow the BSW notation used in Yu and Cardona.


## Current results

Values are read from the results CSVs listed in the last column; the notebooks that write them are in the same folders.

| Quantity | This work | Reference | Source |
|---|---|---|---|
| hydrostatic gap deformation potential $a$ | 1.83 eV | about 1.5 eV | `VASP/DPT_results.csv` |
| $dE_g/dP$ | −18.9 meV/GPa | about −15 meV/GPa | `Hydrostatic_scalars_linear.csv` |
| bulk modulus from the equation of state | 97.3 GPa | 97.9 GPa (exp.) | `Hydrostatic_scalars_linear.csv` |
| $\Xi_u$ | 8.89 eV | 8.77 eV (Yu & Cardona); 9.0 ± 2 eV (Hamaguchi) | `uniaxial_scalars.csv` |
| valence shear deformation potential $\lvert b\rvert$ (from the $\Gamma_{25'}$ split, no spin–orbit) | 2.36 eV | 2.2 eV (Yu & Cardona) | `uniaxial_scalars.csv` (`b_star`) |
| $\Xi_d$ (core-level reference) | ≈ 0 eV | reference-dependent | `Uniaxial.ipynb` |
| $m_l$, $m_t$ | 0.956, 0.193 $m_e$ | 0.916–0.98, 0.19 | `uniaxial_scalars.csv` |
| $C_{11}$, $C_{12}$ | 161.9, 65.2 GPa | 165.7, 63.9 GPa | `uniaxial_scalars.csv` |
| $\pi_{11}$, $\pi_{12}$ | −85.9, +43.0 ×10⁻¹¹ Pa⁻¹ | −102.2, +53.4 (Smith) | `uniaxial_scalars.csv` |
| $\lvert d\rvert$ | 5.46 eV | about 5.3 eV | `VASP/DPT_results.csv` |
| $\pi_{44}$, mass channel (constant τ) | −9.7 ×10⁻¹¹ Pa⁻¹ | −13.6 (Smith) | `shearAnlysis.ipynb` |

Notes on these numbers:

- $\lvert b\rvert$ is the splitting of the valence triplet at $\Gamma$ divided by 3. Without spin–orbit coupling the triplet splits under [100] strain by $3b\,\varepsilon$, with $b = (l-m)/3$ in the constants of Bir & Pikus (§30), and this $b$ equals the one quoted for the spin–orbit-split $J = 3/2$ states when the spin–orbit splitting does not depend on strain (Yu & Cardona, Problem 3.8). Details in `VASP/Uniaxial_strain/uniaxial_theory.md`, §3.5.
- $\pi_{11}/\pi_{12} = -2$ holds exactly in the rigid-valley model and does not depend on τ. It follows from the conserved trace of the valley shifts (a uniaxial strain moves carriers between valleys but does not change their total), so it checks the repopulation part of the model, not the magnitude. Smith's ratio is −1.91.
- The magnitudes of $\pi_{11}$ and $\pi_{12}$ are about 84 % and 80 % of Smith's. The remaining difference is attributed to the constant-τ approximation, which ignores that the scattering rate depends on the valley and on strain.
- The masses are fitted to eigenvalues read from `vaspout.h5`, which stores them in double precision. The OUTCAR prints them to 0.1 meV, and this rounding made the earlier fits unstable (the curvature signal over the fitting window is about 0.7 meV).
- $\Xi_d$ depends on the energy reference. Relative to the core potential it is close to zero; relative to VASP's own zero of energy it is about −11 eV. The gap and the valley splitting do not depend on the reference, which is why $a$ (from the gap) and $\Xi_u$ (from the splitting) are the more reliable results.
- The bulk modulus and $dE_g/dP$ above are from the linear series (strains up to ±0.1 %). The older nonlinear series (up to ±1 %) took the pressures from the band run instead of the SCF run, which gave B ≈ 143 GPa; this is corrected in the notebook (see `VASP/code_guide.md`, Sect. 3.3).


## Shear and $\pi_{44}$

In the rigid-valley model with a constant τ, $\pi_{44} = 0$ exactly. The $\Delta$ valley axes lie at the magic angle (54.74°) to [111], where the first-order energy shift of a valley under [111] shear vanishes, $P_2(\cos\theta) = 0$, so a shear moves no carriers between valleys. The two assumptions remove two different contributions, and each has to be relaxed separately to get a non-zero $\pi_{44}$:

- **Mass channel.** Shear couples the $\Delta_1$ and $\Delta_{2'}$ bands near the X point and gives the inverse-mass tensor an off-diagonal component. This works within constant-τ RTA. The DFT result, from a k-point patch around the valley minimum $k_0$, is $\pi_{44} = -9.7 \times 10^{-11}$ Pa⁻¹, 71 % of Smith's value. Kanda and Suzuki (1991) identify this as the main mechanism in n-Si.
- **Scattering channel.** A strain-dependent τ needs the electron-phonon coupling. It is computed with VASP's e-ph module in SERTA (`VASP/Shear/elph_shear.ipynb`), with k-meshes up to 128³; the off-diagonal mobility of holes still changes by a few percent between 96³ and 128³.

The e-ph shear runs use strains of 0.2–1 %, which is about 30 times above the largest stress in Smith's measurement, and the resulting $\pi_{44}$ is clearly nonlinear in |ε| in that range. A linear series (|ε| down to 2 × 10⁻⁴) is planned; until it is run, the e-ph $\pi_{44}$ values are not compared with experiment.


## Repository layout

```
VASP/                          DFT part; details in VASP/code_guide.md
├── params.py                  shared inputs: strain lists, INCAR settings, meshes, constants
├── io_handler.py              readers: OUTCAR (extract_run), vaspout.h5 (read_bands_h5), band path (load_bs, kidx)
├── results_io.py              write and read the results CSVs
├── uniaxial_model.py          Herring-Vogt conductivity model used by the FEM handoff
├── readme.md                  physics of the DFT runs (KS equations, staged runs, k-paths)
├── code_guide.md              data flow, modules, cluster scripts, conventions
├── DPT.ipynb                  deformation potentials from all channels
├── Equilibirium_run/          unstrained reference cell
├── Hydrostatic_strain/        Γ1 series: linear/ and nonlinear/
├── Uniaxial_strain/           Γ12 series, effective-mass legs (mass_eps0/), uniaxial_theory.md
└── Shear/                     Γ25' series, phonons under shear, e-ph runs (elph/)
FEM/
├── FEM_Engine/src/fem.py      P1 FEM solver for div(σ grad V) = 0, isotropic or anisotropic σ
└── results.ipynb              validation, then the DFT conductivity on 1D and 2D devices
ParametricSolution/            early FEM studies with an assumed σ(ε)
ErrorAnalysis/                 why a surrogate model that fits band energies can still get their strain derivatives wrong
AEStructure/                   GPAW ground state and band structure of Si
AppendicesSimulations/         lattice dynamics of a 1D chain, for the thesis appendix
```

Each strain folder (`eps_+0.0010/` etc.) contains the inputs (`POSCAR`, `INCAR.*`, `KPOINTS.*`) and the outputs that the notebooks read (`OUTCAR.scf`, `OUTCAR.band`, `vasprun.*.xml`).


## Reproducing the results

The Python environment is listed in `reqs.txt` (ASE, pymatgen, h5py, NumPy/SciPy, GPAW); phonopy is only needed on the cluster for the phonon runs. The notebooks run from the saved outputs, so they do not need VASP.

To rerun a DFT series you need a VASP licence. The `POTCAR` files and the `vaspout*.h5` files are not in the repository, because both contain the licensed PAW datasets (`vaspout.h5` includes the full POTCAR). `config_generate.py` in each channel folder writes the input folders, and the `run_ASC_*.sh` scripts submit them to a Slurm cluster; the cluster settings are read from an `ASC.env` file that is not included.


## Conventions and known problems

Each of these caused a wrong result at least once:

- Band edges from different strains are compared after subtracting the averaged core potential, $E - \langle V_\text{core}\rangle$, because the zero of energy in a periodic DFT run moves with the cell volume. $E_\text{Fermi}$ cannot be used for this.
- Pressure and total energy are read from `OUTCAR.scf`. The non-self-consistent band run (`ICHARG = 11`) keeps the density fixed, so its stress is meaningless (271 kB instead of 19 kB at ε = 0).
- Band edges are read from the band run, because the k-path passes through the conduction minimum at 0.85 of Γ–X, and the 8×8×8 SCF mesh does not contain it.
- `ISYM = 0` in every strained run. With symmetry on, VASP can symmetrise a slightly strained cell back to cubic and remove the splitting being measured.
- VASP prints stress in kB with the pressure sign; it is negated for the engineering convention.
- π is taken as the derivative at ε = 0. A fit over a wide strain range is biased once $\Xi_u\varepsilon/k_BT$ is not small, which is why the linear series (|ε| ≤ 0.1 %) exists next to the original one (|ε| ≤ 1 %).
- Phonon frequencies are even in strain and the shear-induced off-diagonal masses are odd. Checking the parity of a new derivative over ±ε catches sign and indexing errors.


## Planned

- Linear strain series for the e-ph shear runs, and a carrier-density sweep (all runs so far use 10¹⁷ cm⁻³).
- Beyond constant τ for the uniaxial channel, to close the remaining 20 % in $\pi_{11}$ and $\pi_{12}$.
- Germanium: its L valleys lie along ⟨111⟩, so a [111] shear does split them, and Ge should give a non-zero $\pi_{44}$ already at constant τ. Ge and Si together would show the symmetry argument from both sides.
- 3D FEM and realistic device geometries.


## References

- C. S. Smith, Phys. Rev. 94, 42 (1954)
- C. Herring and E. Vogt, Phys. Rev. 101, 944 (1956)
- Y. Kanda and K. Suzuki, Phys. Rev. B 43, 6754 (1991)
- Roisin et al., npj Comput. Mater. (2024)
- G. L. Bir and G. E. Pikus, *Symmetry and Strain-Induced Effects in Semiconductors* (Wiley/Halsted, New York, 1974; translated from the Russian edition, Nauka, Moscow, 1972)
- P. Y. Yu and M. Cardona, *Fundamentals of Semiconductors*
- C. Hamaguchi, *Basic Semiconductor Physics*


## Use of AI tools

Parts of the code and documentation were written with the help of Claude (Anthropic). Those commits list it as a co-author.
