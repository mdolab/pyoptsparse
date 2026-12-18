"""
Pickle-free storage for pyOptSparse history files.

A history file is an SQLite database with the same layout the ``sqlitedict`` package
used: each table holds ``key TEXT PRIMARY KEY, value BLOB`` rows, and pyOptSparse uses
the table named ``unnamed``.

Each value is stored as one BLOB:

* the 4-byte marker ``PYOS``,
* the length of the header, as a 4-byte little-endian unsigned integer,
* the header: a UTF-8 JSON document holding the value's structure,
* the payload: the raw ``arr.tobytes()`` of every numpy array in the value, back to back.

JSON covers ``None``, ``bool``, ``int``, ``float``, ``str``, ``list`` and ``dict``
directly; other types are written as a JSON object with a single reserved key:

=================================  =====================================================
Python value                       JSON form
=================================  =====================================================
NaN, inf, -inf                     ``{"__float__": "nan" | "inf" | "-inf"}``
``complex``                        ``{"__complex__": [real, imag]}``
``tuple``                          ``{"__tuple__": [...]}``
``dict`` with non-``str`` keys,    ``{"__dict__": [[key, value], ...]}``
or one that could be mistaken
for a tagged value
numeric or bool                    ``{"__ndarray__": {"dtype": "<f8", "shape": [...],
``numpy.ndarray``                  "offset": ..., "nbytes": ...}}``, where ``offset`` and
                                   ``nbytes`` locate the C-order bytes in the payload
``numpy.ndarray`` of objects       ``{"__objarray__": {"shape": [...], "items": [...]}}``
any ``scipy.sparse`` matrix        ``{"__sparse__": {"format": "csr", "array": false,
or array                           "shape": [m, n], "row": ..., "col": ..., "data": ...}}``
                                   with ``row``, ``col`` and ``data`` stored as arrays
pyOptSparse ``Optimization``,      ``{"__object__": {"class": "Variable", "state": {...}}}``
``Variable``, ``Constraint``,
``Objective``
=================================  =====================================================

numpy scalars are stored as the equivalent Python value. Arrays are stored with
``dtype.str``, which includes the byte order, so files are portable between machines.

The format version is stored in the SQLite header as ``PRAGMA user_version``. Files in
this format have version :data:`FORMAT_VERSION`; files from before versioning have 0.
A file with a newer version than this code supports raises :class:`HistoryVersionError`.

History files written by pyOptSparse before this format (with ``sqlitedict``) hold a
pickle in each row. Loading a pickle can run arbitrary code (CVE-2024-35515), so this
module never does: it raises :class:`LegacyHistoryError`, and such files have to be
converted once with ``python -m pyoptsparse.convert_history``.
"""

# Standard Python modules
from collections.abc import Iterator, MutableMapping
import json
import math
import os
import re
import sqlite3
import struct
from typing import Any

# External modules
import numpy as np
from scipy import sparse

# Local modules
from .pyOpt_error import pyOptSparseWarning

__all__ = [
    "HistoryStore",
    "readTable",
    "encode",
    "decode",
    "LegacyHistoryError",
    "HistoryVersionError",
    "FORMAT_VERSION",
    "MAGIC",
    "isCurrentFormat",
]

# Increase this when the stored format changes in a way older code cannot read.
FORMAT_VERSION = 1

# Marks a value written in this format. Pickles start with other bytes (b"\x80" for protocol 2 and up).
MAGIC = b"PYOS"
_U32 = struct.Struct("<I")

_TABLENAME_RE = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
# byte order (optional), kind, item size; e.g. "<f8", "|b1"
_DTYPE_RE = re.compile(r"[<>|=]?[biufc][0-9]{1,2}")
_TAGS = frozenset(
    {"__float__", "__complex__", "__tuple__", "__dict__", "__ndarray__", "__objarray__", "__sparse__", "__object__"}
)
_SPARSE_FORMATS = frozenset({"csr", "csc", "coo", "bsr", "dia", "lil", "dok"})
# scipy's index arrays are int32 up to this size; it also bounds what a crafted file can make the reader allocate
_MAX_SPARSE_DIM = 2**31 - 1

# Classes that may be stored with the __object__ tag. Populated lazily, since these
# modules import this one.
_OBJECT_CLASSES: dict[str, type] = {}


def _objectClasses() -> dict[str, type]:
    if not _OBJECT_CLASSES:
        # Local modules
        from .pyOpt_constraint import Constraint
        from .pyOpt_objective import Objective
        from .pyOpt_optimization import Optimization
        from .pyOpt_variable import Variable

        _OBJECT_CLASSES.update(
            {"Optimization": Optimization, "Variable": Variable, "Constraint": Constraint, "Objective": Objective}
        )
    return _OBJECT_CLASSES


class LegacyHistoryError(ValueError):
    """Raised when a history file was written in the old pickle-based format."""

    def __init__(self, fileName: str | None = None):
        name = f"'{fileName}'" if fileName else "This history file"
        super().__init__(
            f"{name} was written by an older version of pyOptSparse, which stored values as pickles. "
            + "Loading a pickle can run arbitrary code, so pyOptSparse no longer reads them directly. "
            + "If you trust the file, convert it once with\n"
            + "    python -m pyoptsparse.convert_history OLD_FILE NEW_FILE\n"
            + "and use the new file instead."
        )


class HistoryVersionError(ValueError):
    """Raised when a history file was written in a newer format than this pyOptSparse supports."""

    def __init__(self, fileName: str, version: int):
        super().__init__(
            f"'{fileName}' uses history format version {version}, but this version of pyOptSparse "
            + f"only supports up to version {FORMAT_VERSION}. Upgrade pyOptSparse to read it."
        )


def _checkVersion(conn: sqlite3.Connection, fileName: str) -> int:
    version = conn.execute("PRAGMA user_version").fetchone()[0]
    if version > FORMAT_VERSION:
        raise HistoryVersionError(fileName, version)
    return version


def isCurrentFormat(value: Any) -> bool:
    """Return True if a stored value was written in this format, rather than as a pickle."""
    return isinstance(value, bytes | bytearray | memoryview) and bytes(value[: len(MAGIC)]) == MAGIC


# ----------------------------------------------------------------------------
# Encoding
# ----------------------------------------------------------------------------


class _Payload:
    """Collects the bytes of the arrays in a value while its header is built."""

    def __init__(self, lenient: bool):
        self.chunks: list[bytes] = []
        self.size = 0
        # store unsupported values as their str() instead of raising, and record their types
        self.lenient = lenient
        self.replaced: set[str] = set()

    def add(self, data: bytes) -> int:
        offset = self.size
        self.chunks.append(data)
        self.size += len(data)
        return offset


def encode(obj: Any) -> bytes:
    """
    Serialize ``obj`` to the format described in this module's docstring.
    Unsupported types raise ``TypeError``.
    """
    return _encode(obj, _Payload(lenient=False))


def _encode(obj: Any, payload: _Payload) -> bytes:
    header = json.dumps(_toJSON(obj, payload), allow_nan=False, separators=(",", ":")).encode("utf-8")
    return b"".join([MAGIC, _U32.pack(len(header)), header, *payload.chunks])


def _unsupported(obj: Any, p: _Payload, message: str) -> str:
    if not p.lenient:
        raise TypeError(message)
    p.replaced.add(f"{type(obj).__module__}.{type(obj).__qualname__}")
    return str(obj)


def _toJSON(obj: Any, p: _Payload) -> Any:
    # bool is a subclass of int, so it is handled along with int
    if obj is None or isinstance(obj, bool | int | str):
        return obj
    if isinstance(obj, float):
        if math.isfinite(obj):
            return obj
        return {"__float__": "nan" if math.isnan(obj) else ("inf" if obj > 0 else "-inf")}
    if isinstance(obj, complex):
        return {"__complex__": [_toJSON(obj.real, p), _toJSON(obj.imag, p)]}
    if isinstance(obj, np.generic):
        item = obj.item()
        # extended-precision types (longdouble on most platforms) have no Python equivalent
        if isinstance(item, np.generic):
            return _unsupported(obj, p, f"Cannot store numpy scalar of type {type(obj).__name__}")
        return _toJSON(item, p)
    if isinstance(obj, list):
        return [_toJSON(item, p) for item in obj]
    if isinstance(obj, tuple):
        return {"__tuple__": [_toJSON(item, p) for item in obj]}
    if isinstance(obj, dict):
        if all(isinstance(k, str) for k in obj) and not (len(obj) == 1 and next(iter(obj)) in _TAGS):
            return {k: _toJSON(v, p) for k, v in obj.items()}
        return {"__dict__": [[_toJSON(k, p), _toJSON(v, p)] for k, v in obj.items()]}
    if isinstance(obj, np.ndarray):
        if obj.dtype == object:
            # e.g. constraint bounds such as array([None, 1.0], dtype=object)
            return {
                "__objarray__": {"shape": list(obj.shape), "items": [_toJSON(item, p) for item in obj.ravel(order="C")]}
            }
        try:
            return {"__ndarray__": _arrayToJSON(obj, p)}
        except TypeError as e:
            return _unsupported(obj, p, str(e))
    if sparse.issparse(obj):
        coo = obj.tocoo()
        return {
            "__sparse__": {
                "format": obj.format,
                "array": isinstance(obj, sparse.sparray),
                "shape": list(coo.shape),
                "row": _arrayToJSON(np.asarray(coo.row, dtype=np.int64), p),
                "col": _arrayToJSON(np.asarray(coo.col, dtype=np.int64), p),
                "data": _arrayToJSON(coo.data, p),
            }
        }
    for name, cls in _objectClasses().items():
        # subclasses are stored as the pyOptSparse class they derive from
        if isinstance(obj, cls):
            state = obj.__getstate__()
            if not isinstance(state, dict):
                return _unsupported(obj, p, f"Cannot store {name}: __getstate__ did not return a dict")
            return {"__object__": {"class": name, "state": _toJSON(state, p)}}
    if hasattr(obj, "__array__"):
        # array-likes such as JAX arrays are stored as numpy arrays
        return _toJSON(np.asarray(obj), p)
    return _unsupported(obj, p, f"Cannot store object of type {type(obj).__module__}.{type(obj).__qualname__}")


def _checkDtype(dtype: np.dtype) -> None:
    if dtype.kind not in "biufc":
        raise TypeError(f"Cannot store numpy array with dtype {dtype}")
    if (dtype.kind == "f" and dtype.itemsize > 8) or (dtype.kind == "c" and dtype.itemsize > 16):
        raise TypeError(f"Cannot store extended-precision numpy array with dtype {dtype}")


def _arrayToJSON(arr: np.ndarray, p: _Payload) -> dict:
    _checkDtype(arr.dtype)
    data = arr.tobytes(order="C")
    return {"dtype": arr.dtype.str, "shape": list(arr.shape), "offset": p.add(data), "nbytes": len(data)}


# ----------------------------------------------------------------------------
# Decoding
# ----------------------------------------------------------------------------


def decode(blob: bytes, key: str | None = None, fileName: str | None = None) -> Any:
    """
    Deserialize a value written by :func:`encode`. Corrupt data raises ``ValueError``,
    naming ``key`` if given. A value written by an older pyOptSparse (a pickle) raises
    :class:`LegacyHistoryError` without being loaded.
    """
    if not isCurrentFormat(blob):
        # sqlitedict stored every value as a pickle
        raise LegacyHistoryError(fileName)
    try:
        view = memoryview(blob)
        start = len(MAGIC) + _U32.size
        if len(view) < start:
            raise ValueError("truncated value")
        end = start + _U32.unpack(view[len(MAGIC) : start])[0]
        if end > len(view):
            raise ValueError("truncated header")
        header = json.loads(bytes(view[start:end]).decode("utf-8"))
        return _fromJSON(header, view[end:])
    except (ValueError, TypeError, KeyError, IndexError, RecursionError, MemoryError, struct.error) as e:
        where = f" for key '{key}'" if key is not None else ""
        raise ValueError(f"Corrupt history data{where}: {e}") from e


def _fromJSON(obj: Any, payload: memoryview) -> Any:
    if isinstance(obj, list):
        return [_fromJSON(item, payload) for item in obj]
    if not isinstance(obj, dict):
        return obj
    if len(obj) != 1 or next(iter(obj)) not in _TAGS:
        return {k: _fromJSON(v, payload) for k, v in obj.items()}

    tag, val = next(iter(obj.items()))
    if tag == "__float__":
        if val not in ("nan", "inf", "-inf"):
            raise ValueError(f"invalid float {val!r}")
        return float(val)
    if tag == "__complex__":
        real, imag = (_fromJSON(v, payload) for v in _list(val, 2))
        if not all(isinstance(v, int | float) for v in (real, imag)):
            raise ValueError("invalid complex value")
        return complex(real, imag)
    if tag == "__tuple__":
        return tuple(_fromJSON(item, payload) for item in _list(val))
    if tag == "__dict__":
        out = {}
        for pair in _list(val):
            k, v = _list(pair, 2)
            out[_hashable(_fromJSON(k, payload))] = _fromJSON(v, payload)
        return out
    if tag == "__ndarray__":
        return _arrayFromJSON(val, payload)
    if tag == "__objarray__":
        shape = _shape(val["shape"])
        items = _list(val["items"])
        if len(items) != math.prod(shape):
            raise ValueError("object array items do not match its shape")
        arr = np.empty(len(items), dtype=object)
        for i, item in enumerate(items):
            arr[i] = _fromJSON(item, payload)
        return arr.reshape(shape)
    if tag == "__sparse__":
        return _sparseFromJSON(val, payload)
    if tag == "__object__":
        name = val["class"]
        classes = _objectClasses()
        if name not in classes:
            raise ValueError(f"unknown object type {name!r}")
        state = _fromJSON(val["state"], payload)
        if not isinstance(state, dict) or not all(isinstance(k, str) for k in state):
            raise ValueError(f"invalid state for {name!r}")
        cls = classes[name]
        out = cls.__new__(cls)
        if hasattr(cls, "__setstate__"):
            out.__setstate__(state)
        else:
            out.__dict__.update(state)
        return out
    raise AssertionError(tag)  # unreachable, all tags are handled above


def _list(val: Any, length: int | None = None) -> list:
    if not isinstance(val, list) or (length is not None and len(val) != length):
        raise ValueError("invalid list")
    return val


def _hashable(key: Any) -> Any:
    hash(key)  # raises TypeError for e.g. a list key
    return key


def _shape(val: Any) -> tuple[int, ...]:
    shape = tuple(_list(val))
    if len(shape) > 64 or not all(isinstance(n, int) and not isinstance(n, bool) and n >= 0 for n in shape):
        raise ValueError(f"invalid array shape {val!r}")
    return shape


def _arrayFromJSON(val: Any, payload: memoryview) -> np.ndarray:
    dtypeStr = val["dtype"]
    if not isinstance(dtypeStr, str) or not _DTYPE_RE.fullmatch(dtypeStr):
        raise ValueError(f"invalid dtype {dtypeStr!r}")
    dtype = np.dtype(dtypeStr)
    _checkDtype(dtype)
    shape = _shape(val["shape"])
    offset, nbytes = val["offset"], val["nbytes"]
    if not all(isinstance(n, int) and not isinstance(n, bool) and n >= 0 for n in (offset, nbytes)):
        raise ValueError("invalid array location")
    if offset + nbytes > len(payload):
        raise ValueError("array data extends past the end of the value")
    if nbytes != math.prod(shape) * dtype.itemsize:
        raise ValueError("array data does not match its shape")
    count = nbytes // dtype.itemsize if dtype.itemsize else 0
    return np.frombuffer(payload, dtype=dtype, count=count, offset=offset).reshape(shape).copy()


def _sparseFromJSON(val: Any, payload: memoryview) -> sparse.sparray | sparse.spmatrix:
    fmt = val["format"]
    if fmt not in _SPARSE_FORMATS:
        raise ValueError(f"unknown sparse format {fmt!r}")
    shape = _shape(val["shape"])
    if len(shape) != 2 or max(shape) > _MAX_SPARSE_DIM:
        raise ValueError(f"invalid sparse matrix shape {shape}")
    row, col, data = (_arrayFromJSON(val[k], payload) for k in ("row", "col", "data"))
    if row.ndim != 1 or row.shape != col.shape or row.shape != data.shape:
        raise ValueError("sparse matrix arrays do not match")
    if row.dtype.kind not in "iu" or col.dtype.kind not in "iu":
        raise ValueError("sparse matrix indices must be integers")
    # scipy's compiled routines do not check indices, so out-of-range values must not get through
    if row.size and (row.min() < 0 or row.max() >= shape[0] or col.min() < 0 or col.max() >= shape[1]):
        raise ValueError("sparse matrix index out of range")
    cls = sparse.coo_array if val["array"] else sparse.coo_matrix
    return cls((data, (row, col)), shape=shape).asformat(fmt)


# ----------------------------------------------------------------------------
# Mapping
# ----------------------------------------------------------------------------


def readTable(filename: str, tablename: str = "unnamed") -> dict[str, Any]:
    """
    Read a whole table into a dict, in insertion order. A table that does not exist reads
    as an empty dict.
    """
    if not isinstance(tablename, str) or not _TABLENAME_RE.fullmatch(tablename):
        raise ValueError(f"Invalid table name '{tablename}'")
    if not os.path.exists(filename):
        raise FileNotFoundError(filename)
    # Opened read-write like sqlitedict did, so SQLite can roll back a write left unfinished
    # when a run was killed (a read-only connection cannot). Nothing else is written.
    conn = sqlite3.connect(filename)
    try:
        _checkVersion(conn, filename)
        query = "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = ?"
        if conn.execute(query, (tablename,)).fetchone() is None:
            return {}
        rows = conn.execute(f'SELECT key, value FROM "{tablename}" ORDER BY rowid').fetchall()
    finally:
        conn.close()
    return {key: decode(value, key, filename) for key, value in rows}


class HistoryStore(MutableMapping):
    def __init__(self, filename: str, tablename: str = "unnamed"):
        """
        A dictionary stored in one table of an SQLite database, in the format described in this
        module's docstring. It replaces ``sqlitedict.SqliteDict``, which pyOptSparse used before,
        and never loads pickles.

        Changes are not written to disk until :meth:`commit` (or :meth:`close`) is called.

        Parameters
        ----------
        filename : str
            Path to the database file. It is created if it does not exist.
        tablename : str
            Name of the table holding the dictionary. Files written by pyOptSparse use
            the default, ``"unnamed"``.
        """
        if not isinstance(tablename, str) or not _TABLENAME_RE.fullmatch(tablename):
            raise ValueError(f"Invalid table name '{tablename}'")
        self.filename = filename
        self.tablename = tablename
        self._replaced: set[str] = set()
        self._db = sqlite3.connect(filename)
        try:
            # Same durability as sqlitedict, which pyOptSparse used before: commits are handed to
            # the OS without waiting for them to reach the disk, so a crash of the Python process
            # loses nothing, but an OS crash or power loss can lose or damage recent writes.
            # Waiting for the disk on every commit makes small history writes several times slower.
            self._db.execute("PRAGMA synchronous = OFF")
            version = _checkVersion(self._db, filename)
            self._db.execute(f'CREATE TABLE IF NOT EXISTS "{tablename}" (key TEXT PRIMARY KEY, value BLOB)')
            # mark the file with the format version, unless it holds values in the old format
            legacy = f'SELECT 1 FROM "{tablename}" WHERE substr(value, 1, {len(MAGIC)}) IS NOT ? LIMIT 1'
            if version < FORMAT_VERSION and self._db.execute(legacy, (MAGIC,)).fetchone() is None:
                self._db.execute(f"PRAGMA user_version = {FORMAT_VERSION}")
            self._db.commit()
        except BaseException:
            self._db.close()
            raise

    def __getitem__(self, key: str) -> Any:
        row = self._db.execute(f'SELECT value FROM "{self.tablename}" WHERE key = ?', (key,)).fetchone()
        if row is None:
            raise KeyError(key)
        return decode(row[0], key, self.filename)

    def __setitem__(self, key: str, value: Any) -> None:
        # values the format cannot store, such as a callable among optimizer options or an object
        # a snSTOP function added, are stored as their str() rather than stopping the optimization
        payload = _Payload(lenient=True)
        blob = _encode(value, payload)
        newTypes = payload.replaced - self._replaced
        if newTypes:
            self._replaced |= newTypes
            pyOptSparseWarning(
                f"History key '{key}' holds values of type {', '.join(sorted(newTypes))}, "
                + "which the history file cannot store. They are stored as strings."
            )
        # upsert keeps the original rowid, so iteration order is insertion order
        self._db.execute(
            f'INSERT INTO "{self.tablename}" (key, value) VALUES (?, ?) '
            + "ON CONFLICT(key) DO UPDATE SET value = excluded.value",
            (key, blob),
        )

    def __delitem__(self, key: str) -> None:
        if self._db.execute(f'DELETE FROM "{self.tablename}" WHERE key = ?', (key,)).rowcount == 0:
            raise KeyError(key)

    def __iter__(self) -> Iterator[str]:
        for (key,) in self._db.execute(f'SELECT key FROM "{self.tablename}" ORDER BY rowid').fetchall():
            yield key

    def __len__(self) -> int:
        return self._db.execute(f'SELECT COUNT(*) FROM "{self.tablename}"').fetchone()[0]

    def commit(self) -> None:
        """Write pending changes to disk."""
        self._db.commit()

    sync = commit

    def close(self) -> None:
        """Commit pending changes and close the database."""
        self._db.commit()
        self._db.close()

    def __enter__(self) -> "HistoryStore":
        return self

    def __exit__(self, *exc) -> None:
        self.close()
