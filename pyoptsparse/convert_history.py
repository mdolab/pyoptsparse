"""
Convert a history file written by an older pyOptSparse to the current, pickle-free format.

Older versions stored history files with ``sqlitedict``, which pickles every value, as
did the OpenMDAO 1.x recorder files OptView can read. Loading a pickle can run arbitrary
code, so only convert files you trust. Values are still loaded through a restricted unpickler that
refuses any class outside the small set pyOptSparse has stored in history files, and
sparse matrices are checked before they are written.

Usage::

    python -m pyoptsparse.convert_history OLD_FILE NEW_FILE

This is the only module in pyOptSparse that loads pickles.
"""

# Standard Python modules
import argparse
import io
import os
import pathlib
import pickle
import sqlite3
import sys
from typing import Any

# External modules
import numpy as np
from scipy import sparse

# Local modules
from .pyOpt_sqlite import _TABLENAME_RE, HistoryStore, decode, isCurrentFormat

__all__ = ["convertHistory"]


class _NdarrayToken:
    """
    Stands in for ``numpy.ndarray`` in a legacy pickle. numpy pickles arrays as
    ``_reconstruct(ndarray, (0,), b"b")`` followed by ``__setstate__``, which checks the
    data length, so the class is only ever needed as that argument. Calling the class
    directly would let a crafted file allocate an arbitrarily large array.
    """

    def __new__(cls, *args, **kwargs):
        raise pickle.UnpicklingError("Refusing to construct a numpy array directly from legacy history file")


def _reconstruct(subtype: Any, shape: Any, dtype: Any) -> np.ndarray:
    if subtype is not _NdarrayToken or shape != (0,):
        raise pickle.UnpicklingError("Refusing unexpected numpy array reconstruction in legacy history file")
    return np.ndarray.__new__(np.ndarray, (0,), dtype)


class _RestrictedUnpickler(pickle.Unpickler):
    """
    Unpickler limited to the classes pyOptSparse has stored in history files.
    """

    _ALLOWED = {
        "builtins": {"complex"},
        "collections": {"OrderedDict"},
        "numpy": {"dtype"},
        "numpy.core.multiarray": {"scalar"},
        "numpy._core.multiarray": {"scalar"},
        "numpy.core.numeric": {"_frombuffer"},
        "numpy._core.numeric": {"_frombuffer"},
        "scipy.sparse._csr": {"csr_matrix", "csr_array"},
        "scipy.sparse.csr": {"csr_matrix"},
        "scipy.sparse._csc": {"csc_matrix", "csc_array"},
        "scipy.sparse.csc": {"csc_matrix"},
        "scipy.sparse._coo": {"coo_matrix", "coo_array"},
        "scipy.sparse.coo": {"coo_matrix"},
        "pyoptsparse.pyOpt_optimization": {"Optimization"},
        "pyoptsparse.pyOpt_variable": {"Variable"},
        "pyoptsparse.pyOpt_constraint": {"Constraint"},
        "pyoptsparse.pyOpt_objective": {"Objective"},
    }

    def find_class(self, module: str, name: str) -> Any:
        if module in ("numpy", "numpy.core.multiarray", "numpy._core.multiarray"):
            if name == "ndarray" and module == "numpy":
                return _NdarrayToken
            if name == "_reconstruct" and module != "numpy":
                return _reconstruct
        if name in self._ALLOWED.get(module, ()):
            return super().find_class(module, name)
        raise pickle.UnpicklingError(f"Refusing to load {module}.{name} from legacy history file")


def _loads(blob: bytes) -> Any:
    obj = _RestrictedUnpickler(io.BytesIO(blob)).load()
    _checkSparse(obj, set())
    return obj


def _checkSparse(obj: Any, seen: set[int]) -> None:
    """
    Check every sparse matrix in ``obj``. Unpickling restores a matrix's arrays without
    validating them, and scipy's compiled routines do not check indices.
    """
    if id(obj) in seen:
        return
    seen.add(id(obj))
    if sparse.issparse(obj):
        if obj.format in ("csr", "csc"):
            obj.check_format(full_check=True)
        elif obj.format == "coo":
            coords = obj.coords if hasattr(obj, "coords") else (obj.row, obj.col)
            if len(coords) != len(obj.shape):
                raise ValueError("Invalid sparse matrix in legacy history file")
            for idx, n in zip(coords, obj.shape, strict=True):
                if np.asarray(idx).ndim != 1 or len(idx) != len(obj.data):
                    raise ValueError("Invalid sparse matrix in legacy history file")
                if len(idx) and (np.min(idx) < 0 or np.max(idx) >= n):
                    raise ValueError("Sparse matrix index out of range in legacy history file")
        else:
            raise ValueError(f"Unexpected sparse format {obj.format!r} in legacy history file")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _checkSparse(k, seen)
            _checkSparse(v, seen)
    elif isinstance(obj, list | tuple):
        for item in obj:
            _checkSparse(item, seen)
    elif isinstance(obj, np.ndarray) and obj.dtype == object:
        for item in obj.ravel():
            _checkSparse(item, seen)
    elif hasattr(obj, "__dict__") and type(obj).__module__.startswith("pyoptsparse."):
        _checkSparse(obj.__dict__, seen)


def _keyValueTables(conn: sqlite3.Connection) -> list[str]:
    tables = []
    for (name,) in conn.execute("SELECT name FROM sqlite_master WHERE type = 'table' ORDER BY rowid"):
        # the names come from the file, so only simple ones are put into SQL
        if not _TABLENAME_RE.fullmatch(name):
            continue
        columns = [row[1] for row in conn.execute(f'PRAGMA table_info("{name}")')]
        if columns == ["key", "value"]:
            tables.append(name)
    return tables


def _convertRows(rows, out: HistoryStore, source: str, skipErrors: bool) -> int:
    skipped = 0
    for key, value in rows:
        try:
            if isCurrentFormat(value):
                # already in the current format; decoding checks that it is valid
                out[key] = decode(value, key)
            else:
                out[key] = _loads(bytes(value))
        except (pickle.UnpicklingError, ValueError, TypeError, EOFError, AttributeError, ImportError) as e:
            if not skipErrors:
                raise ValueError(
                    f"Could not convert key '{key}' in {source}: {e}\n"
                    + "Pass skipErrors=True (--skip-errors) to leave out values that cannot be converted."
                ) from e
            print(f"Skipping key '{key}' in {source}: {e}", file=sys.stderr)
            skipped += 1
    return skipped


def convertHistory(oldFile: str, newFile: str, skipErrors: bool = False) -> int:
    """
    Convert a history file written by an older pyOptSparse to the current format.

    Only convert files you trust: the old format stores pickles. They are loaded with a
    restricted unpickler that refuses classes pyOptSparse never stored.

    Parameters
    ----------
    oldFile : str
        The file to convert: an SQLite file written with ``sqlitedict`` (pyOptSparse
        history files, or OpenMDAO 1.x recorder files).
    newFile : str
        The file to write, which must not exist. Every key/value table of the old file
        is converted.
    skipErrors : bool
        Leave out values that cannot be converted, with a message, instead of stopping.

    Returns
    -------
    int
        The number of values left out.
    """
    if not os.path.isfile(oldFile):
        raise FileNotFoundError(f"'{oldFile}' does not exist")
    if os.path.exists(newFile):
        raise FileExistsError(f"'{newFile}' already exists")

    skipped = 0
    try:
        conn = sqlite3.connect(f"{pathlib.Path(oldFile).resolve().as_uri()}?mode=ro", uri=True)
        try:
            tables = _keyValueTables(conn)
            if not tables:
                raise ValueError(f"'{oldFile}' does not contain any history tables")
            for table in tables:
                rows = conn.execute(f'SELECT key, value FROM "{table}" ORDER BY rowid').fetchall()
                with HistoryStore(newFile, table) as out:
                    skipped += _convertRows(rows, out, f"table '{table}'", skipErrors)
        finally:
            conn.close()
    except sqlite3.DatabaseError as e:
        if os.path.exists(newFile):
            os.remove(newFile)
        raise ValueError(f"'{oldFile}' is not a history file that can be converted: {e}") from e
    except BaseException:
        if os.path.exists(newFile):
            os.remove(newFile)
        raise
    return skipped


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python -m pyoptsparse.convert_history",
        description="Convert a history file written by an older pyOptSparse to the current, pickle-free format. "
        + "The old format stores pickles, so only convert files you trust.",
    )
    parser.add_argument("oldFile", help="history file to convert")
    parser.add_argument("newFile", help="converted file to write")
    parser.add_argument("--skip-errors", action="store_true", help="leave out values that cannot be converted")
    args = parser.parse_args(argv)
    try:
        skipped = convertHistory(args.oldFile, args.newFile, skipErrors=args.skip_errors)
    except (ValueError, OSError) as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1
    print(f"Wrote {args.newFile}" + (f" ({skipped} values left out)" if skipped else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
