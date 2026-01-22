#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import h5py
import numpy as np


ENERGIES_KEY = "ProjectedDensityOfStates_0/energies/array/data"
FERMI_KEY = "ProjectedDensityOfStates_0/fermi_level/array/data"
ENERGY_ZERO_KEY = "ProjectedDensityOfStates_0/energy_zero/array/data"
LDOS_KEY = "ProjectedDensityOfStates_0/projected_density_of_states/array/data"

# Optional metadata keys (vary across QuantumATK outputs)
COORDS_KEY_CANDIDATES = [
    "atomic_cartesian_coordinates/array/data",
    "AtomicCartesianCoordinates/array/data",
]
ATOMIC_NUMBERS_KEY_CANDIDATES = [
    "atomic_numbers/array/data",
    "AtomicNumbers/array/data",
]


def _try_read_first(h5: h5py.File, keys: list[str]) -> np.ndarray | None:
    for k in keys:
        if k in h5:
            return np.asarray(h5[k])
    return None


def convert_file(hdf5_path: Path, *, overwrite: bool) -> Path:
    if hdf5_path.suffix.lower() not in {".hdf5", ".h5"}:
        raise ValueError(f"Not an HDF5 file: {hdf5_path}")

    # NOTE: Voltage-sweep files are often named like '*_0.0V.hdf5'.
    # That means the path has two suffixes: ['.0V', '.hdf5'].
    # We must replace ONLY the final HDF5 suffix to preserve the '.0V' token
    # that the notebook regex relies on.
    out_path = hdf5_path.with_suffix(".ldos.npz")
    if out_path.exists() and not overwrite:
        return out_path

    with h5py.File(hdf5_path, "r") as h5:
        energies_eV = np.asarray(h5[ENERGIES_KEY])
        fermi_level_eV = float(np.asarray(h5[FERMI_KEY]))
        energy_zero_eV = float(np.asarray(h5[ENERGY_ZERO_KEY]))
        ldos = np.asarray(h5[LDOS_KEY])

        cartesian_coordinates_ang = _try_read_first(h5, COORDS_KEY_CANDIDATES)
        atomic_numbers = _try_read_first(h5, ATOMIC_NUMBERS_KEY_CANDIDATES)

    np.savez_compressed(
        out_path,
        energies_eV=energies_eV,
        fermi_level_eV=fermi_level_eV,
        energy_zero_eV=energy_zero_eV,
        ldos=ldos,
        cartesian_coordinates_ang=cartesian_coordinates_ang,
        atomic_numbers=atomic_numbers,
        source_hdf5=str(hdf5_path),
    )

    return out_path


def iter_hdf5_files(folder: Path, *, recursive: bool) -> list[Path]:
    patterns = ["*.hdf5", "*.h5"]
    files: list[Path] = []
    for pat in patterns:
        files.extend(folder.rglob(pat) if recursive else folder.glob(pat))
    return sorted({p.resolve() for p in files})


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Export QuantumATK LDOS from *.hdf5 into lightweight *.ldos.npz files",
    )
    ap.add_argument(
        "--folder",
        type=Path,
        default=Path("."),
        help="Folder containing voltage-sweep .hdf5 files",
    )
    ap.add_argument(
        "--recursive",
        action="store_true",
        help="Recurse into subfolders",
    )
    ap.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing .ldos.npz",
    )

    args = ap.parse_args()

    folder = args.folder.expanduser().resolve()
    if not folder.exists():
        raise FileNotFoundError(folder)

    hdf5_files = iter_hdf5_files(folder, recursive=args.recursive)
    if not hdf5_files:
        print(f"No *.hdf5/*.h5 files found under {folder}")
        return 0

    converted = 0
    skipped = 0
    for p in hdf5_files:
        out = p.with_suffix(".ldos.npz")
        if out.exists() and not args.overwrite:
            skipped += 1
            continue

        try:
            convert_file(p, overwrite=args.overwrite)
            converted += 1
        except Exception as e:
            print(f"FAILED: {p}: {e}")

    print(f"Converted: {converted}  Skipped(existing): {skipped}  Total: {len(hdf5_files)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
