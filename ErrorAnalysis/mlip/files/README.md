# First A100 run on VSC-5 — strained-Si force-matched MLIP

**Goal.** Fine-tune MACE-MP-0 on existing Si strain/displacement data, then predict the phonon
dispersion ω(q,ε) at a *held-out* strain point and compare against the DFT dispersion already computed.

**What this does and does not claim.**
- It does **not** predict band energies. dE_total/dR ≠ dE_band/dε. See notebook Part 3.
- It **does** attack two real bottlenecks: internal (Kleinman) relaxation under shear, and
  densification of the ω(q,ε) sweep that feeds EPW.
- The leave-one-strain-out phonon test is the notebook's Part 1 amplification argument measured on
  real Si: forces are first derivatives, force constants are second, so the derivative error should
  grow. Quantifying that gap is the scientific output, not the potential itself.

**Domain limitation to state explicitly in the thesis.** Training data is near-equilibrium strained
diamond-cubic Si only. This is a narrow-domain model. It is not a general-purpose Si potential and
must not be used outside the strain window it was trained on.

---

## Run order

| Step | Script | Where | Cost |
|---|---|---|---|
| 0 | `env_setup.sh` | login node | ~20 min, once |
| 1 | `prep_data.py` | login node | minutes |
| 2 | `train.slrm` | A100 queue | ~1–3 h per fold |
| 3 | `validate_phonons.py` | login node or 1 GPU | minutes |

Run step 3 on fold 0 before launching the remaining folds. If the held-out phonon dispersion is
qualitatively wrong, more folds will not tell you anything new.

---

## Step 0 — environment

Two VSC-5-specific things to get right:

**Put the conda env on `$DATA`, not `$HOME`.** A torch+MACE env is several GB and tens of thousands
of small files. `$HOME` is 100 GB but inode pressure from conda is the usual way people wedge a home
directory on a shared cluster. `$DATA` is 9.8 TB.

**`cuda/11.8.0` fixes the torch build.** Install the `cu118` wheels explicitly; the default PyPI
wheel will pull a newer CUDA runtime that may not match the driver on the compute nodes.

```bash
bash scripts/env_setup.sh
```

---

## Step 1 — data

`prep_data.py` walks your VASP outputs, keeps only converged static/displacement calculations, tags
each with its strain label, and writes one `.xyz` per leave-one-out fold.

Point it at the directories you rsync from stud2:

```bash
python scripts/prep_data.py \
    --roots /gpfs/data/fs72870/shah_soap/si_dft/phonon_strain \
            /gpfs/data/fs72870/shah_soap/si_dft/uniaxial \
            /gpfs/data/fs72870/shah_soap/si_dft/hydrostatic \
    --out data/
```

It prints a config-count table before writing. **Check that table.** If the displacement runs
contribute fewer than ~40 configurations, stop — there is not enough force information to fine-tune,
and the fix is more displacements, not more epochs.

### The E0 trap

MACE fine-tuning needs isolated-atom reference energies (`E0s`) consistent with *your* DFT settings,
not the foundation model's. If the initial error on your data is above ~0.4 eV/atom, the E0s are
wrong. Compute the Si isolated-atom energy with your own INCAR (same ENCUT, same PREC, spin
polarised, large cell) and pass it via `--E0s`. Do not use `average`.

This is one VASP calculation — worth requesting time for on stud2 before the license issue on VSC-5
is resolved.

---

## Step 2 — training

```bash
sbatch scripts/train.slrm 0     # fold 0 = hold out strain point 0
```

Fill in the partition and QoS first — see the header of `train.slrm`. Find them with:

```bash
sinfo -s
sacctmgr show qos format=Name,MaxWall,MaxTRES -p | grep -i a100
```

Notes on the choices in the script:

- `--foundation_model=small` with **multihead replay** (`--multiheads_finetuning=True`). Replay
  prevents catastrophic forgetting on a small dataset. LoRA is the alternative if you overfit.
- `--default_dtype=float64`. Non-negotiable here. You are going to take a *second* derivative of this
  model to get force constants; float32 noise in the forces becomes visible noise in the phonons.
  This is the same conditioning argument as the m_l window problem.
- Force weight ≫ energy weight (`--forces_weight=100 --energy_weight=1`). The target quantity is a
  derivative; weight the derivative.
- Stress included (`--compute_stress=True`) because strain is the independent variable and stress is
  its conjugate — free supervision on exactly the axis you care about.
- Small batch (4) because the dataset is small.

---

## Step 3 — the decisive test

```bash
python scripts/validate_phonons.py --fold 0 --model checkpoints/fold0/*.model
```

Reports, for the held-out strain point:

1. force MAE on the held-out displacement configs (first derivative)
2. force-constant matrix MAE against the DFT FORCE_CONSTANTS (second derivative)
3. phonon frequency MAE along Γ–X–Γ–L, and max frequency error
4. **the ratio (2)/(1) in normalised units** — this is the amplification number

Expect (2) and (3) to be meaningfully worse than (1). That is the result. If they are *not* worse,
check that you are not accidentally validating on a configuration that leaked into training.

---

## What to do with the outcome

**If phonon MAE ≲ 5 cm⁻¹ across folds:** the surrogate can densify ω(q,ε) between your seven DFT
points. Generate the dense grid, feed EPW, and state the validated error bar.

**If phonon MAE is large but force MAE is small:** that is the Part 1 amplification result on real
Si, and it is a publishable observation in its own right — it says the ε-grid cannot be densified
through an energy/force surrogate without second-derivative supervision. The follow-up is training on
force constants directly (Hessian-augmented loss), which is a known and citable direction.

Either outcome advances the thesis. There is no null result here.

---

## Stage 2 (blocked) — the Hamiltonian surrogate

This is where the thesis novelty actually sits, and it needs VASP on VSC-5.

Route: VASP (+`LWANNIER90`) → wannier90 → H(R) in a 4-sp³ Wannier basis at each ε → regress ε ↦ H(R)
→ diagonalise → bands, masses, Ξ. The VASP2WANNIER90 interface paper is Franchini *et al.*,
arXiv:1111.1528 — your own group.

Two things to prepare now so the ticket unblocks immediately:

**Gauge consistency is the real technical risk.** Independent maximal-localisation runs at different
ε can converge to different gauges, so H(R;ε) will not be smooth in ε even though the physics is.
This is the "cross-run alignment" problem already flagged in PROJECT_STATE. Mitigation: use fixed
sp³ projections with `num_iter = 0` (projection-only, no MLWF minimisation) so the gauge is
determined by the projections rather than by an optimiser, and keep the disentanglement window fixed
across the whole sweep. Set `ISYM = 0` in VASP for the Wannier runs.

**The immediate payoff is not ML.** Even with zero machine learning, Wannier interpolation gives
analytic ∂²E/∂k², which replaces the noisy parabola fit that is currently causing the 5.7 % m_l swing.
That alone justifies the license request — put it in the ticket.
