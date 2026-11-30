# Code guide for the VASP part of the project

This file describes the shared code files, the steps from generating inputs for a strain sweep to a number in the thesis, and the conventions and problems found while building them. The physics is described in `readme.md`.


## 1. Data flow

```
params.py ──► <channel>/config_generate.py ──► <channel>/<SERIES>/eps_*/  (POSCAR, INCAR.*, KPOINTS.*)
                                                      │
                                      run_ASC_*.sh  (scp up, sbatch, wait, scp back)
                                                      │
                                                      ▼
                         eps_*/OUTCAR.scf, OUTCAR.band, vasprun.*.xml, (e-ph: OUTCAR, vaspout.h5)
                                                      │
                                  analysis notebook ──┤ io_handler.extract_run(), pymatgen, h5py
                                                      │
                                    results_io.save_results() ──► *_scalars.csv / DPT_results.csv
                                                      │                    │
                                   other notebooks ◄──┘ load_result()      │
                                                                           ▼
                                             scripts/export_numbers.py ──► Thesis/numbers.tex ──► \XiuDFT
```

Each number has a single source, which avoids inconsistent or stale values. Inputs are defined in `params.py`, and computed results are written to a results CSV with `results_io.py`. The numbers quoted in the thesis are exported from these CSVs to `Thesis/numbers.tex` by `export_numbers.py`, so numbers auto.


## 2. Folder layout

```
VASP/
├── params.py            shared inputs (strains, INCAR settings, meshes, constants)
├── results_io.py        write and read computed results (long-format CSV)
├── io_handler.py        readers: extract_run, read_bands_h5, load_bs, kidx, core_alignment
├── DPT.ipynb            deformation potentials from all channels -> DPT_results.csv
├── DPT_results.csv
├── Equilibirium_run/    reference cell: outputs/{OUTCAR.scf, OUTCAR.band, POSCAR, POTCAR}
├── Hydrostatic_strain/  config_generate.py, run_ASC_hydro.sh, Hydrostatic_exploration.ipynb,
│                        Hydrostatic_scalars.csv, Hydrostatic_sweep.csv, eps_*/ (old series),
│                        nonlinear/eps_*/, linear/eps_*/
├── Uniaxial_strain/     config_generate.py, Uniaxial.ipynb, uniaxial_scalars.csv, uniaxial_sweep.csv
└── Shear/               config_generate.py, shearAnlysis.ipynb, elph_shear.ipynb,
                         Scripts/ (job_ASC.sh, ...), elph/ (e-ph runs and jobs.txt)
ASC.env                  (project root) cluster login, paths, check_agent()
scripts/export_numbers.py  results CSVs -> Thesis/numbers.tex
uvenv/                   (project root) Python environment
```


## 3. Shared Python modules

The three modules are in `VASP/`. A notebook or script one folder below `VASP/` imports them with:

```python
import sys; sys.path.insert(0, "..")
import params as P
from results_io import save_results, load_result
from io_handler import extract_run
```

After a module is edited, the kernel has to be restarted (or the module reloaded with `importlib.reload(P)`), because a running kernel keeps the version it imported first.

### 3.1 `params.py`

`params.py` contains only inputs, i.e. values that are chosen and not computed: strain lists, INCAR settings, meshes, wall times, temperatures, constants and literature values. Computed values such as the DFT c44 or the deformation potentials are written to a results CSV instead, so that a computed number is not stored in two places.

| name | meaning |
|---|---|
| `STRAINS_NONLINEAR` | 0, ±0.002, ±0.005, ±0.01, the original sweep (0.3–1.6 GPa shear stress) |
| `STRAINS_LINEAR` | 0, ±0.0002, ±0.0005, ±0.001, used for the π coefficients (see §5) |
| `EPS_REF` | 0.0, the reference run, repeated inside each series |
| `eps_tag(e)` | folder name, e.g. `0.0005 -> "eps_+0.0005"`; with 4 decimals, steps below 1e-4 would give the same name |
| `A0`, `SUPERCELL` | 5.43 Å; (2,2,2) for e-ph step 1 |
| `ENCUT`, `PREC`, `GGA`, `ISMEAR`, `SIGMA`, `NBANDS`, `EDIFF` | shared INCAR values (320 eV, Accurate, PE, 0, 0.05, 16, 1e-7) |
| `EDIFF_TRANSPORT` | 1e-8, for e-ph transport runs |
| `EDIFFG_NONLINEAR`, `EDIFFG_LINEAR` | −1e-3 and −1e-4 eV/Å, the relaxation force limit for each series |
| `POTIM` | 0.015 Å, the finite-displacement step |
| `MESHES`, `TIME_MESH` | e-ph k-meshes and their wall times |
| `TEMPS`, `CARRIER_DEN`, `CARRIER` | 100/300/500 K; −1e17/+1e17 cm⁻³; `{1: "p-type", 2: "n-type"}` |
| `SCATTERING`, `TRANSPORT_NEDOS` | SERTA; 401 |
| `HBAR`, `KB`, `C44_EXP`, `B_SI_LIT` | constants and experimental reference values |
| `PI_SMITH` | Smith (1954) π coefficients, in 1e-11 Pa⁻¹ |

`EDIFFG_LINEAR` is tighter because the internal displacement is small at small strain. Under shear it is about 2.4 Å per unit strain, i.e. about 5e-4 Å at ε = 2e-4. With an optical force constant of about 14 eV/Å², a remaining force of 1e-3 eV/Å moves the atom by about 7e-5 Å, which is roughly 15 % of the displacement; with 1e-4 eV/Å the error is about 1 %.

### 3.2 `results_io.py`

Results are stored in a long-format CSV with one row per quantity: `quantity | value | unit | source`. Saving a quantity replaces only its own row, so several notebooks can write to the same file without overwriting each other's results.

| function | use |
|---|---|
| `save_results(values, unit, source, path)` | write several quantities at once |
| `load_result(quantity, path)` | read one quantity back, as a float or a list |
| `_to_storable`, `_from_storable` | convert a scalar to a float and an array to a JSON list in one cell, and back |
| `save_table`, `load_table` | save and load sweep tables (one row per strain point); thin wrappers around pandas |

The file is planned to be shortened (not done yet). `save_result`, `load_array` and `load_results` are not called anywhere and can be deleted. No notebook passes strings to `save_results`, so `_to_storable` can be reduced to:

```python
def _to_storable(v):
    """One value -> one CSV cell: a float for a scalar, a JSON list for an array (e.g. the strain grid)."""
    arr = np.asarray(v, dtype=float)          # scalar, list, numpy array or pandas Series
    if arr.size == 1:
        return float(arr.reshape(-1)[0])
    return json.dumps(arr.tolist())           # nested lists keep their shape
```

after which `import ast` is no longer needed.

### 3.3 `io_handler.py`

`extract_run(path)` parses one OUTCAR and returns a dict with `E_fermi`, `volume`, `TOTEN`, `pressure` (in kB, 1 kB = 0.1 GPa), `V_avg` (the mean electrostatic potential at the ion cores), `VBM`, `CBM`, `gap`, and the aligned edges `VBM_aligned = VBM - V_avg` and `CBM_aligned = CBM - V_avg`. It uses only the last `NKPTS` eigenvalue tables, which belong to the converged electronic step, and it counts a state as filled when its occupation is above 0.5. This works for a semiconductor with `SIGMA = 0.05`, but not for a metal, where occupations close to 0.5 are common. The function replaces three copies (Hydrostatic, Equilibrium, `outcar_explore`) that had diverged, so a fix now reaches every notebook.

The other readers take a run folder (e.g. `nonlinear/eps_+0.0010`) or a file in it:

| function | reads | returns |
|---|---|---|
| `read_bands_h5(h5_path)` | `vaspout.band.h5` or `vaspout.scf.h5` | eigenvalues at full precision, occupations, k-points (fractional and Cartesian), distance along the path, VBM, CBM, gap |
| `load_bs(run_dir, kpoints_file="KPOINTS.line")` | `vasprun.band.xml` | a pymatgen band structure |
| `kidx(bs, frac)` | a pymatgen band structure | index of the k-point at fractional coordinates `frac` |
| `core_alignment(run_dir)` | `OUTCAR.band` | the averaged core potential, the same value as `V_avg` in `extract_run` |

`read_bands_h5` is used for band edges and curvatures, because `OUTCAR` and `vasprun.xml` round eigenvalues to 0.1 meV. The core potential is only in `OUTCAR`, so `core_alignment` still reads it from there (4 decimals).

Each strain folder has an SCF run and a band run, and they are valid for different numbers:

| number | read from | reason |
|---|---|---|
| `pressure`, `TOTEN` | `OUTCAR.scf` | the band run (`ICHARG = 11`) keeps the charge density fixed, so its stress and total energy are not meaningful |
| `VBM`, `CBM`, `gap` | `OUTCAR.band` | the k-path passes through the conduction minimum (about 0.85 of the way from Γ to X), and the 8×8×8 mesh does not contain it |
| `V_avg`, `volume` | either | both runs give the same value, because the band run uses the SCF charge density |

In the hydrostatic runs at ε = 0, the band run reports 271 kB and the SCF run 19 kB. The SCF pressures give B ≈ 97.6 GPa (experiment: 97.9 GPa), and the band pressures would give about 143 GPa. The SCF gap is about 0.04 eV too large because its mesh has no k-point at the conduction minimum. In a notebook both files are therefore read and combined:

```python
r   = extract_run(run / "OUTCAR.band")     # band edges
scf = extract_run(run / "OUTCAR.scf")      # stress and energy
r["pressure"], r["TOTEN"] = scf["pressure"], scf["TOTEN"]
```

Band edges from different strains need a common energy reference. Periodic DFT sets the average electrostatic potential of the cell to zero by convention, and this zero moves when the volume changes, so raw eigenvalues from different cells cannot be compared directly. Subtracting the core potential, $E^\text{aligned} = E^\text{raw} - \langle V_\text{core}\rangle$, puts them on the same scale. The gap does not need this alignment, because the offset cancels in $E_c - E_v$, so the gap is the more reliable result. The separate $a_c$ and $a_v$ assume that the core levels do not shift with strain, and they are marked "alignment-dependent" in the hydrostatic notebook for that reason.

### 3.4 `scripts/export_numbers.py`

`export_numbers.py` reads the results CSVs and writes `Thesis/numbers.tex`, with one `\newcommand` for each number quoted in the thesis. Each line is followed by a comment with the full-precision value and its source file, so any number in the PDF can be traced back. The script never writes to a result file. A new number is added with one line in `NUMBERS`:

```python
"XiuDFT": (DPT, "Xi_u", ".2f", r"\electronvolt", None),
#  macro   source key    format  siunitx unit   power of ten (or None)
```

The script is run with `python3 scripts/export_numbers.py` from any folder, and it has to be re-run after any notebook it reads from is re-run. It stops if a quantity is missing or appears twice.

`export_numbers.py` and `results_io.py` are two steps of the same pipeline: notebooks write the CSVs with `results_io.py`, and `export_numbers.py` reads them. For the shear and FEM notebooks, which do not write a CSV yet, the script reads the number from the saved cell output with a regex. These values only have the printed precision and can be out of date if cells were run out of order. The plan is to make `shearAnlysis.ipynb` and `FEM/results.ipynb` call `save_results` and then delete `read_notebook()`.


## 4. Generating inputs with `config_generate.py`

Each channel has its own `config_generate.py`. It builds the strained cell from the equilibrium POSCAR and writes `POSCAR`, `INCAR.scf`, `INCAR.band` (and `INCAR.relax` for shear and uniaxial), `KPOINTS.mesh`, `KPOINTS.line` and `POTCAR`.

- The INCARs are f-strings filled from `params` (`ENCUT={params.ENCUT}`, ...), so a setting is changed in one place for all channels.
- `SERIES = "linear"` or `"nonlinear"` at the top selects the strain list and the folder, `d = f"{SERIES}/{params.eps_tag(eps)}"`. Both series contain `eps_+0.0000`, so they need separate folders, otherwise one would overwrite the other.
- `reset_dirs = True` deletes the contents of existing folders, so it should stay `False` when finished runs are in the same place.
- The script has to be run from its own folder, because `EQ = '../Equilibirium_run/outputs'` and `sys.path.insert(0, "..")` are relative paths.
- The hydrostatic script writes no `INCAR.relax`, because under hydrostatic strain every atom stays on a symmetry site and there is nothing to relax.


## 5. The two strain series

Smith (1954) measured at room temperature with loads of 0.1–1 kg on rods of about 1 mm². He gives the stress as 10⁷–10⁸ dyn/cm², which is 1–10 MPa (1 dyn = 1e-5 N, 1 cm² = 1e-4 m²; note that 1 mm² = 1e-6 m², not 1e-3 m²). This corresponds to a tensor shear strain of about 6.5e-6 to 6.5e-5. The original sweep (2e-3 to 1e-2) was about 100 times larger, because of a mix-up between percent and fraction and a missing factor 2 (shear stress = 2·c44·ε_xy).

Smith's strains are below the numerical noise of the DFT calculations, so the linear series goes down to a few 1e-4, and the check is that π stays constant as |ε| → 0. The hydrostatic channel does not need new runs, because it keeps the cubic symmetry, no degeneracy splits, and the response stays linear at the larger strains. Shear and uniaxial need new runs with `EDIFFG_LINEAR`.


## 6. Running on the cluster

### 6.1 `ASC.env`

`ASC.env` (project root) is a shell-style `KEY=VALUE` file. The `.sh` scripts load it with `source`, and the notebooks parse it with `read_env()`. It defines `USER`, `HOST`, `PORT`, `REMOTE`, `VASP` (the binary), `MODULES`, `VENV`, `LOCAL`, and the function `check_agent()`, which stops the script if no SSH key is loaded (`eval "$(ssh-agent)" && ssh-add ~/.ssh/id_ed25519`). `LOCAL` still points to the old path `~/Piezoresistivity-simulations/VASP/`.

Bash cannot import `params.py`, but the shell scripts do not need it. The physics values are written into the INCARs by `config_generate.py`, and the jobscript runs on the cluster, where `params.py` is not available. Physics and numerical settings are therefore kept in `params.py`, cluster and account settings in `ASC.env`, and the jobscript contains no numbers of its own. If a bash script needs a value from `params` later, it can get it through Python:

```bash
eval "$(../../uvenv/bin/python -c '
import sys; sys.path.insert(0, "..")
import params as P
print(f"TEMPS=\"{\" \".join(map(str, P.TEMPS))}\"")
')"
```

### 6.2 Band-structure sweeps with `run_ASC_*.sh`

`Hydrostatic_strain/run_ASC_hydro.sh` (and the shear version `Shear/Scripts/job_ASC.sh`) works in these steps:

1. It sets `set -euo pipefail`, loads `ASC.env` and calls `check_agent`.
2. It checks that the `SERIES` flag at the top is `linear` or `nonlinear` and that the folder exists.
3. It writes a `jobscript` with three stages, each of which checks convergence with `grep` and exits on failure:
   - **A**: relaxation, only if `INCAR.relax` exists, then `CONTCAR` is copied to `POSCAR`;
   - **B**: SCF on `KPOINTS.mesh`, which writes the CHGCAR; outputs are kept as `OUTCAR.scf`, `vasprun.scf.xml`, `OSZICAR.scf`;
   - **C**: non-SCF bands on `KPOINTS.line` (`ICHARG = 11`); outputs are kept as `OUTCAR.band`, `vasprun.band.xml`.
4. For each `${SERIES}/eps_*/` folder it deletes and recreates the remote folder, copies the inputs with `scp`, submits with `sbatch --export=ALL,VASP=…,MODULES=… -J hydro-${SERIES}`, and collects the job IDs.
5. A barrier job (`--dependency=afterany:…`, `--wait`) blocks until all jobs have ended.
6. It copies the outputs back with `scp`.

The remote path is `${RUN}/${SERIES}/eps_*`, so the `rm -rf` in step 4 cannot delete the old results in `${RUN}/eps_*`. The script has to be run from its own folder, because `source "../../ASC.env"` is a relative path.

Known weak points:
- The remote `rm -rf` has no check for finished results; using a separate path for each series is the only protection.
- With `--wait`, an SSH session stays open for the whole run. If the laptop sleeps, the outputs are not retrieved, and the Phase 2 loop has to be run again by hand. Retrieving in a separate step, as the e-ph `fetch` cell does, would avoid this.
- The hydrostatic and shear scripts are almost the same but have diverged: the shear script finds `ASC.env` through `SCRIPT_DIR` and checks that the relaxation converged, and the hydrostatic script does neither. One shared `VASP/submit_ASC.sh <series_dir> <remote_subdir>` would keep them the same.
- The wall time and qos are fixed in the heredoc (`00:10:00`, `zen3_0512_devel`). The linear-series relaxations with `EDIFFG = -1e-4` need more ionic steps, so it should be checked that they still fit.

### 6.3 Electron–phonon runs in `Shear/elph_shear.ipynb`

Here the jobscript is generated in Python, so it can use values from the notebook or from `params` directly.

| helper | what it does |
|---|---|
| `read_env(path)` | parses `ASC.env` into a dict |
| `run(cmd, timeout)` | runs a shell command, prints stdout, and prints stderr on failure |
| `check_connection(timeout)` | runs `ssh echo`; the next cell asserts that it worked |
| `jobscript(name, time, prep, check, QOS, nodes=1, tpn=128)` | returns the SLURM script text; `prep` and `check` are shell commands run before and after VASP |
| `mesh(n)` | returns a Γ-centred n×n×n `KPOINTS` text |
| `submit(sub, script, dep)` | copies `./elph/<sub>` to the cluster with `scp -r`, submits it with `sbatch` (optionally after `afterok:dep`), and returns the job ID |
| `fetch(sub, *names)` | copies the named files back to `./elph/<sub>/` |

Every submission appends a line `eps step jid` to `elph/jobs.txt`, so the job IDs are kept after a kernel restart. A resubmission adds a new line, and the status cell keeps the latest job ID for each `(eps, step)`:

```python
jobs   = [tuple(l.split()) for l in open("./elph/jobs.txt")]
latest = {(eps, step): jid for eps, step, jid in jobs}       # later lines overwrite earlier ones
jobs   = [(eps, step, jid) for (eps, step), jid in latest.items()]
```

It then calls `sacct -j <ids> --format=JobID,State,Elapsed,End -X -n -P` once and runs `fetch` for every `COMPLETED` job.

The k128 runs ran out of memory on 1 node with 128 ranks. Running on 2 nodes with 64 ranks each keeps the number of ranks but doubles the memory per rank:

```python
**({"nodes": 2, "tpn": 64} if n == 128 else {})
```

At k128 there are 46 849 irreducible k-points at ε = 0 and 178 945 under shear, because the shear reduces the 48 symmetry operations to 12. This is why the sheared runs need more time and memory.


## 7. Reading e-ph results

### 7.1 Self-energy table in the transport OUTCAR

```
ispin ikpt iband KS re(Fan) im(Fan) DW Fan+DW
```

`KS` is the Kohn–Sham eigenvalue. In transport mode `re(Fan)` and `DW` are 0, and only `im(Fan)` is used. Each block starts with `Electron self-energy accumulator N= …` and `T= … K`. N = 1 is p-type and N = 2 is n-type, following the order of `ELPH_SELFEN_CARRIER_DEN`.

`read_selfen(path)` returns a structured array with the fields `N, T, ikpt, band, E, imS`. Rows are selected with boolean masks, e.g. `d[(d['N'] == 2) & (d['T'] == 300.0)]`, because indexing a structured array with `[2][300]` selects rows by position. The zero rows are removed with `d[d['imS'] != 0]`; the notebook's load cell still has the typo `d[['imS'] != 0]`. The lifetime is τ = ħ / (2 |Im Σ|).

### 7.2 `vaspout.h5`

```
results/electron_phonon/electrons/transport_N/   mobility (T,3,3), e_conductivity, tau_average, temps
results/electron_phonon/electrons/eigenvalues/   eigenvalues (1, Nk, nbands), kpoint_coords,
                                                 kpoints_symmetry_weight, fermiweights
```

`kpoints_symmetry_weight` is the multiplicity divided by N_k, and it sums to 1. The OUTCAR `ikpt` is a 1-based index into the k-point list of the same run's h5 file (`wk[s['ikpt'] - 1]`), so the weights of one mesh (e.g. k128) must not be used with the OUTCAR of another mesh (e.g. k96).

### 7.3 Analysis helpers

| helper | what it does |
|---|---|
| `read_mob_tensor(e, n, N, T)` | reads the 3×3 mobility tensor from `vaspout.h5` |
| `ab(m)` | returns `(trace/3, mean off-diagonal)`. Under [111] shear the tensor has two independent values, `a` on the diagonal (equal to the OUTCAR scalar `mob`) and `b` off the diagonal. The eigen-mobilities are a+2b along [111] and a−b perpendicular to it |
| `tau_mean(e)` | Boltzmann-weighted ⟨τ⟩ over the conduction states, with weights `wk · exp(−(E − E_CBM)/kT)` |
| `pi44(N, T, x)` | π44 = −(db/dε)/(2·c44) from a central difference between ±x, with `b` divided by `a(0)`, in 1e-11 Pa⁻¹ |

For n-type at 300 and 500 K the results change by less than 1 % from k96 to k128. For p-type at −ε and 300 K they change by 3.5 %, and at 100 K they are not converged.


## 8. Notebook conventions

- Notebook code and markdown are given as text and pasted by hand, because VS Code's open buffer overwrites changes made to the `.ipynb` file on disk.
- Before a results CSV is saved, the notebook is run with Restart & Run All, so that the CSV comes from the current code run from top to bottom. For the notebooks it reads with a regex, `export_numbers.py` warns when the execution counts are out of order.
- Each channel has one notebook. `Hydrostatic_exploration1.ipynb` is an older copy that still has the old path and reads `OUTCAR`, which no longer exists locally, so it is to be removed with `git rm`.


## 9. Environment

- The Python environment is `uvenv/bin/python` in the project root. It was created under the old path `~/Piezoresistivity-simulations` and stopped working when the project was moved to `~/Projects/`, because a virtual environment stores its own location in `bin/activate` and in the script shebangs. If the project is moved again, recreating the environment (`python -m venv uvenv && uvenv/bin/pip install -r reqs.txt`) is safer than editing the paths.
- Calling it through a relative path (`../../uvenv/bin/python`) prints `RuntimeWarning: Unexpected value in sys.prefix`; the warning does not affect the results.


## 10. Open items

- Hydrostatic notebook: read `pressure` and `TOTEN` from `OUTCAR.scf` (in the strain loop and for `r_eq`), then run Restart & Run All. The saved `dEg_dP`, `B_eos`, `P_resid` and `TOTEN_eq` were computed from the band run and are wrong. With the SCF pressures dEg/dP is about −18.7 meV/GPa, which agrees with the −18.66 meV/GPa from DPT.
- Replace the `extract_run` copies in Hydrostatic, Equilibrium and `outcar_explore` with `from io_handler import extract_run`.
- `DPT_results.csv`: `eu` is a duplicate of `strains`, and `dEg/dP` is labelled eV/GPa but contains meV/GPa.
- `\StrainRange` in `numbers.tex` still gives the nonlinear range.
- Shorten `results_io.py`; make the shear and FEM notebooks write CSVs and remove the regex path from `export_numbers.py`.
- `elph_shear.ipynb`: take `STRAINS`, `MESHES`, `TIME_MESH` and the constants from `params`, and fix the `d[['imS'] != 0]` typo.
- `params.py`: `TIME_MESH[64]` (40 min) is shorter than `TIME_MESH[32]` (1 h), which is probably a mistake; check `PI_SMITH` and `C44_EXP` against Table II of Smith's paper.
- `ASC.env`: change `LOCAL` to the new path.
- Run the linear-strain series for shear and uniaxial with `EDIFFG_LINEAR`.
