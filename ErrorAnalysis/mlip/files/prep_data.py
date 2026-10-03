#!/usr/bin/env python3
"""
VASP -> extxyz for MACE fine-tuning, with leave-one-strain-out folds.

Reads converged VASP calculations, tags each configuration with the strain point
it came from, and writes one train/test pair per fold.

The important thing this script enforces: DISPLACEMENT configurations (finite-
displacement phonon supercells) are what carry force information. At the ideal
strained positions the forces are near zero by symmetry, so a training set made
only of statics teaches the model a flat landscape. The summary table separates
the two so you can check the balance before training.

Usage:
    python prep_data.py --roots DIR [DIR ...] --out data/
"""
import argparse
import pathlib
import sys
from collections import defaultdict

import numpy as np
from ase.io import read, write

# Force threshold (eV/A) above which a config is treated as "displaced" rather
# than a near-equilibrium static. Purely diagnostic.
DISPLACED_FMAX = 1e-3


def strain_label(path: pathlib.Path) -> str:
    """
    Derive a strain-point label from the directory tree.

    Adjust to match your layout. The default takes the first ancestor directory
    whose name looks like a strain tag (eps..., strain..., e-0.005, shear_xy...).
    Falls back to the parent directory name.
    """
    for part in path.parts[::-1]:
        p = part.lower()
        if p.startswith(("eps", "strain", "shear", "uniax", "hydro", "e-", "e+")):
            return part
    return path.parent.name


def load_vasp(root: pathlib.Path):
    """Yield (atoms, source_path) for every converged calculation under root."""
    for vr in sorted(root.rglob("vasprun.xml")):
        try:
            # index=":" picks up every ionic step; for NSW=0 statics that is one.
            frames = read(vr, index=":")
        except Exception as exc:  # noqa: BLE001 - want the path in the message
            print(f"  skip (unreadable): {vr}  [{exc}]", file=sys.stderr)
            continue
        for at in frames:
            try:
                at.get_potential_energy()
                at.get_forces()
            except Exception:  # noqa: BLE001
                print(f"  skip (no energy/forces): {vr}", file=sys.stderr)
                continue
            yield at, vr


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--roots", nargs="+", required=True,
                    help="directories to walk for vasprun.xml")
    ap.add_argument("--out", default="data", help="output directory")
    ap.add_argument("--energy-key", default="REF_energy")
    ap.add_argument("--forces-key", default="REF_forces")
    ap.add_argument("--stress-key", default="REF_stress")
    args = ap.parse_args()

    outdir = pathlib.Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    by_strain = defaultdict(list)
    n_total = 0

    for root in args.roots:
        root = pathlib.Path(root)
        if not root.exists():
            print(f"WARNING: {root} does not exist, skipping", file=sys.stderr)
            continue
        print(f"scanning {root} ...")
        for at, src in load_vasp(root):
            label = strain_label(src)

            e = at.get_potential_energy()
            f = at.get_forces()
            at.info[args.energy_key] = e
            at.arrays[args.forces_key] = f
            try:
                at.info[args.stress_key] = at.get_stress(voigt=False)
            except Exception:  # noqa: BLE001 - stress absent in some runs
                pass

            at.info["strain_point"] = label
            at.info["fmax"] = float(np.abs(f).max())
            at.info["kind"] = ("displaced" if at.info["fmax"] > DISPLACED_FMAX
                               else "static")
            at.info["source"] = str(src)

            by_strain[label].append(at)
            n_total += 1

    if not by_strain:
        sys.exit("No usable configurations found. Check --roots.")

    # ---- summary table: check this before training
    print("\n" + "=" * 66)
    print(f"{'strain point':<24}{'total':>8}{'displaced':>12}{'static':>10}")
    print("-" * 66)
    n_disp_all = 0
    for label in sorted(by_strain):
        cfgs = by_strain[label]
        nd = sum(c.info["kind"] == "displaced" for c in cfgs)
        n_disp_all += nd
        print(f"{label:<24}{len(cfgs):>8}{nd:>12}{len(cfgs) - nd:>10}")
    print("-" * 66)
    print(f"{'TOTAL':<24}{n_total:>8}{n_disp_all:>12}{n_total - n_disp_all:>10}")
    print("=" * 66)

    if n_disp_all < 40:
        print(
            f"\nWARNING: only {n_disp_all} displaced configurations.\n"
            "Force information is thin. More epochs will NOT fix this -- the fix\n"
            "is more finite-displacement calculations. Proceed only as a dry run.",
            file=sys.stderr,
        )

    # ---- leave-one-strain-out folds
    labels = sorted(by_strain)
    print(f"\nwriting {len(labels)} leave-one-out folds to {outdir}/")
    for i, held in enumerate(labels):
        train = [a for lab in labels if lab != held for a in by_strain[lab]]
        test = by_strain[held]
        write(outdir / f"train_fold{i}.xyz", train, format="extxyz")
        write(outdir / f"test_fold{i}.xyz", test, format="extxyz")
        print(f"  fold {i}: hold out {held:<20} "
              f"train={len(train):>4}  test={len(test):>4}")

    (outdir / "folds.txt").write_text(
        "\n".join(f"{i}\t{lab}" for i, lab in enumerate(labels)) + "\n"
    )
    print(f"\nfold -> strain-point map written to {outdir}/folds.txt")


if __name__ == "__main__":
    main()
