"""
results_io.py

Shared helper for reading/writing the pipeline's intermediate results file
(DPT_results.csv, and can be reused for other channels' result files too).

Data model: long format, one row per quantity:
    quantity | value | unit | source

Usage
-----
from results_io import save_result, save_results, load_result, load_results

# writing (e.g. in DFT.ipynb, after computing a, Xiu, d, dEg_dP)
save_results(
    {"a": a, "Xi_u": Xiu, "|d|": abs(d), "dEg/dP": dEg_dP},
    unit={"a": "eV", "Xi_u": "eV", "|d|": "eV", "dEg/dP": "eV/GPa"},
    source="DFT.ipynb",
)

# reading (e.g. in hydro.ipynb)
a = load_result("a")

# reading everything as a dataframe, to eyeball the full table
df = load_results()
"""

import os
import ast
import json
import numpy as np
import pandas as pd

# Anchor to the folder this file lives in (e.g. VASP/), NOT the caller's cwd.
# This makes the default path work the same regardless of which notebook,
# or which subfolder depth, imports this module.
_MODULE_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_PATH = os.path.join(_MODULE_DIR, "DPT_results.csv")

def _to_storable(v):
    """One value -> one CSV cell: a float for a scalar, a JSON list for an array (e.g. the strain grid)."""
    arr = np.asarray(v, dtype=float)          # scalar, list, numpy array or pandas Series
    if arr.size == 1:
        return float(arr.reshape(-1)[0])
    return json.dumps(arr.tolist())           # nested lists keep their shape


def _from_storable(raw):
    """Inverse of _to_storable: turn a stored cell back into a float or list of floats."""
    if isinstance(raw, (int, float, np.floating, np.integer)) and not isinstance(raw, bool):
        return float(raw)
    if isinstance(raw, str):
        s = raw.strip()
        if s.startswith("["):
            return json.loads(s)
        return float(s)
    raise ValueError(f"Could not interpret stored value {raw!r}.")


def _load_table(path=DEFAULT_PATH):
    """Load the results CSV, or an empty properly-shaped table if it doesn't exist yet."""
    if os.path.exists(path):
        return pd.read_csv(path)
    return pd.DataFrame(columns=["quantity", "value", "unit", "source"])


def save_result(quantity, value, unit=None, source=None, path=DEFAULT_PATH):
    """Upsert a single quantity into the results file."""
    save_results({quantity: value}, unit={quantity: unit}, source=source, path=path)


def save_results(values: dict, unit: dict = None, source: str = None, path=DEFAULT_PATH):
    """
    Upsert multiple quantities at once.

    values : dict of {quantity_name: value}
    unit   : optional dict of {quantity_name: unit_string}
    source : optional string (e.g. "DFT.ipynb") applied to all rows in this call
    """
    unit = unit or {}
    df = _load_table(path)

    new_rows = pd.DataFrame([
        {
            "quantity": q,
            "value": _to_storable(v),
            "unit": unit.get(q),
            "source": source,
        }
        for q, v in values.items()
    ])

    # drop any existing rows for these quantities, then append the fresh ones
    df = df[~df["quantity"].isin(new_rows["quantity"])]
    df = pd.concat([df, new_rows], ignore_index=True)

    df.to_csv(path, index=False)
    return df


def load_result(quantity, path=DEFAULT_PATH):
    """Return the value for a single quantity (raises KeyError if not found)."""
    df = _load_table(path)
    match = df.loc[df["quantity"] == quantity, "value"]
    if match.empty:
        available = list(df["quantity"])
        raise KeyError(
            f"'{quantity}' not found in {path}. Available quantities: {available}"
        )
    return _from_storable(match.iloc[0])


def load_array(quantity, path=DEFAULT_PATH):
    """Like load_result, but always returns a numpy array (shape preserved)."""
    return np.asarray(load_result(quantity, path=path), dtype=float)


def save_table(df, path):
    """
    Save a tidy table (one row per sample point, e.g. per strain step).

    Use this for SWEEP data -- arrays that share a common index -- rather than
    stuffing each array into a single cell of the long-format results file.
    """
    df = pd.DataFrame(df)
    df.to_csv(path, index=False)
    return df


def load_table(path):
    """Load a tidy table written by save_table."""
    if not os.path.exists(path):
        raise FileNotFoundError(f"No table at {path}")
    return pd.read_csv(path)


def load_results(quantities=None, path=DEFAULT_PATH, parse=True):
    """
    Return results as a dataframe.
    If `quantities` is given (a list), returns just those rows.
    If `parse` is True (default), the 'value' column is parsed per-cell into
    python floats/lists, so a single list-valued row can't make previously
    clean float rows look like strings. Set parse=False to see the raw
    on-disk cell contents (useful when debugging a corrupted file).
    """
    df = _load_table(path)
    if quantities is not None:
        df = df[df["quantity"].isin(quantities)].reset_index(drop=True)

    if parse and not df.empty:
        df = df.copy()
        df["value"] = df["value"].map(_from_storable)

    return df