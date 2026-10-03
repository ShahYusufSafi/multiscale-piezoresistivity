#!/usr/bin/env python3
"""
Leave-one-strain-out validation of the fine-tuned MLIP.

Measures the error at three derivative orders on the HELD-OUT strain point:

    order 0   energy        (value)
    order 1   forces        (first derivative)
    order 2   force constants / phonons  (second derivative)

The number that matters is the growth from order 1 to order 2. Part 1 of the
notebook predicts the error should grow with each differentiation; this script
measures that on real Si instead of on a toy function.

Usage:
    python validate_phonons.py --fold 0 \
        --model $DATA/mace_si/checkpoints/fold0/si_strain_fold0.model \
        --dft-fc /path/to/heldout/FORCE_CONSTANTS \
        --dft-poscar /path/to/heldout/POSCAR-unitcell
"""
import argparse
import pathlib

import numpy as np
from ase.io import read

THZ_TO_CM = 33.35641


def rel(a: float, b: float) -> str:
    return "n/a" if b == 0 else f"{a / b:.1f}x"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fold", type=int, required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--data", default="data")
    ap.add_argument("--dft-fc", default=None,
                    help="phonopy FORCE_CONSTANTS for the held-out strain point")
    ap.add_argument("--dft-poscar", default=None,
                    help="unit cell POSCAR matching --dft-fc")
    ap.add_argument("--supercell", type=int, nargs=3, default=[2, 2, 2])
    ap.add_argument("--device", default="cpu",
                    help="cpu is fine for O(100) configs; use cuda if impatient")
    args = ap.parse_args()

    from mace.calculators import MACECalculator

    calc = MACECalculator(model_paths=args.model, device=args.device,
                          default_dtype="float64")

    # ---------------- orders 0 and 1: energy and forces ---------------------
    test_path = pathlib.Path(args.data) / f"test_fold{args.fold}.xyz"
    frames = read(test_path, index=":")
    print(f"held-out configurations: {len(frames)}  ({test_path})")

    dE, dF, f_ref_all = [], [], []
    for at in frames:
        e_ref = at.info["REF_energy"]
        f_ref = at.arrays["REF_forces"]
        at.calc = calc
        dE.append((at.get_potential_energy() - e_ref) / len(at))
        dF.append(at.get_forces() - f_ref)
        f_ref_all.append(f_ref)

    dE = np.array(dE)
    dF = np.concatenate(dF)
    f_ref_all = np.concatenate(f_ref_all)

    e_mae = np.abs(dE).mean() * 1000                       # meV/atom
    f_mae = np.abs(dF).mean() * 1000                       # meV/A
    f_rms_ref = np.sqrt((f_ref_all ** 2).mean()) * 1000    # meV/A
    f_rel = f_mae / f_rms_ref if f_rms_ref else float("nan")

    print("\n" + "=" * 60)
    print("ORDER 0 -- energy")
    print(f"  MAE                 {e_mae:10.4f} meV/atom")
    print("ORDER 1 -- forces")
    print(f"  MAE                 {f_mae:10.4f} meV/A")
    print(f"  reference force rms {f_rms_ref:10.4f} meV/A")
    print(f"  relative            {100 * f_rel:10.2f} %")

    if args.dft_fc is None or args.dft_poscar is None:
        print("=" * 60)
        print("\nNo --dft-fc/--dft-poscar given: stopping after order 1.")
        print("Order 2 is the point of this script -- supply them to get it.")
        return

    # ---------------- order 2: force constants and phonons ------------------
    from phonopy import Phonopy
    from phonopy.file_IO import parse_FORCE_CONSTANTS
    from phonopy.structure.atoms import PhonopyAtoms

    uc = read(args.dft_poscar)
    ph = Phonopy(
        PhonopyAtoms(symbols=uc.get_chemical_symbols(),
                     cell=uc.get_cell(),
                     scaled_positions=uc.get_scaled_positions()),
        supercell_matrix=np.diag(args.supercell),
    )
    ph.generate_displacements(distance=0.01)

    # forces on every phonopy displacement, from the surrogate
    forces = []
    for sc in ph.supercells_with_displacements:
        a = read(args.dft_poscar)  # template; replaced below
        from ase import Atoms
        a = Atoms(symbols=sc.symbols, cell=sc.cell,
                  scaled_positions=sc.scaled_positions, pbc=True)
        a.calc = calc
        forces.append(a.get_forces())
    ph.forces = np.array(forces)
    ph.produce_force_constants()
    fc_ml = ph.force_constants

    fc_dft = parse_FORCE_CONSTANTS(args.dft_fc)
    if fc_ml.shape != fc_dft.shape:
        print(f"\nshape mismatch: ML {fc_ml.shape} vs DFT {fc_dft.shape}")
        print("Check that --supercell matches the DFT phonon calculation.")
        return

    fc_mae = np.abs(fc_ml - fc_dft).mean()
    fc_rms_ref = np.sqrt((fc_dft ** 2).mean())
    fc_rel = fc_mae / fc_rms_ref if fc_rms_ref else float("nan")

    print("ORDER 2 -- force constants")
    print(f"  MAE                 {fc_mae:10.6f} eV/A^2")
    print(f"  reference rms       {fc_rms_ref:10.6f} eV/A^2")
    print(f"  relative            {100 * fc_rel:10.2f} %")

    # phonon frequencies along Gamma-X-Gamma-L
    band = [[[0, 0, 0], [0.5, 0, 0.5]], [[0, 0, 0], [0.5, 0.5, 0.5]]]
    ph.run_band_structure(band, with_eigenvectors=False)
    w_ml = np.concatenate([np.array(f) for f in
                           ph.get_band_structure_dict()["frequencies"]])

    ph.force_constants = fc_dft
    ph.run_band_structure(band, with_eigenvectors=False)
    w_dft = np.concatenate([np.array(f) for f in
                            ph.get_band_structure_dict()["frequencies"]])

    dw = (w_ml - w_dft) * THZ_TO_CM
    print("PHONONS -- Gamma-X-Gamma-L")
    print(f"  MAE                 {np.abs(dw).mean():10.3f} cm^-1")
    print(f"  max |error|         {np.abs(dw).max():10.3f} cm^-1")
    print(f"  max frequency       {w_dft.max() * THZ_TO_CM:10.1f} cm^-1 (DFT)")

    print("-" * 60)
    print("AMPLIFICATION  (relative error, order 2 / order 1)")
    print(f"  {rel(fc_rel, f_rel)}")
    print("=" * 60)
    print(
        "\nInterpretation:\n"
        "  ratio ~ 1     surrogate differentiates cleanly; densify the eps grid.\n"
        "  ratio >> 1    Part 1 amplification, on real Si. The eps grid cannot be\n"
        "                densified through a force-trained surrogate without\n"
        "                second-derivative supervision (Hessian-augmented loss).\n"
        "Both outcomes are results. Record the number either way."
    )


if __name__ == "__main__":
    main()
