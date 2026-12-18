"""Test the pickle-free history file format and the converter for older files"""

# Standard Python modules
import ast
from collections import OrderedDict
import io
import json
import math
import os
import pathlib
import pickle
import shutil
import sqlite3
import struct
import tempfile
import unittest
import unittest.mock

# External modules
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy import sparse

# First party modules
import pyoptsparse
from pyoptsparse import OPT, History, Optimization
from pyoptsparse.convert_history import _loads, convertHistory, main
from pyoptsparse.postprocessing.OptView_baseclass import OVBaseClass
from pyoptsparse.pyOpt_sqlite import (
    FORMAT_VERSION,
    MAGIC,
    HistoryVersionError,
    LegacyHistoryError,
    HistoryStore,
    _encode,
    _Payload,
    decode,
    encode,
    readTable,
)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
# written by pyOptSparse 2.17 with sqlitedict 2.1.0, before sqlitedict was removed
LEGACY_HIST = os.path.join(DATA_DIR, "legacy_sqlitedict.hst")
# the old OpenMDAO recorder layout ("iterations", "derivs" and "metadata" tables) read by OptView
LEGACY_OPENMDAO = os.path.join(DATA_DIR, "legacy_openmdao_recorder.db")

# the problem used to generate LEGACY_HIST
N = 4


def objfunc(xdict):
    x = xdict["xvars"]
    funcs = {"obj": sum(100 * (x[i + 1] - x[i] ** 2) ** 2 + (1 - x[i]) ** 2 for i in range(N - 1))}
    funcs["con"] = np.array([x[0] ** 2 + x[1] ** 2])
    return funcs, False


def sens(xdict, funcs):
    x = xdict["xvars"]
    g = np.zeros(N)
    for i in range(N - 1):
        g[i] += 2 * (200 * x[i] ** 3 - 200 * x[i] * x[i + 1] + x[i] - 1)
        g[i + 1] += 200 * (x[i + 1] - x[i] ** 2)
    dcon = np.zeros((1, N))
    dcon[0, 0] = 2 * x[0]
    dcon[0, 1] = 2 * x[1]
    return {"obj": {"xvars": g}, "con": {"xvars": dcon}}, False


def make_optProb():
    optProb = Optimization("Rosenbrock legacy fixture", objfunc)
    optProb.addVarGroup("xvars", N, lower=-5.0, upper=5.0, value=np.array([-1.2, 1.0, -0.5, 0.8]))
    optProb.addObj("obj")
    optProb.addConGroup("con", 1, upper=4.0)
    optProb.addConGroup("lin", 1, lower=None, upper=10.0, linear=True, jac={"xvars": np.ones((1, N))}, wrt=["xvars"])
    return optProb


def make_stored_optProb():
    """An optProb as the optimizer stores it, with the user callables removed."""
    optProb = make_optProb()
    optProb.finalize()
    optProb.objFun = None
    optProb.sens = None
    return optProb


def roundtrip(obj):
    return decode(encode(obj))


def encode_lenient(obj):
    """What HistoryStore writes: unsupported values become strings. Returns the JSON header."""
    return json.dumps(split(_encode(obj, _Payload(lenient=True)))[0])


def split(blob):
    """Split a stored value into its JSON header and the raw array payload."""
    assert blob.startswith(MAGIC)
    n = struct.unpack("<I", blob[4:8])[0]
    return json.loads(blob[8 : 8 + n]), blob[8 + n :]


def join(header, payload=b""):
    """Build a stored value from a JSON header and a payload."""
    text = json.dumps(header).encode()
    return MAGIC + struct.pack("<I", len(text)) + text + payload


def write_legacy(fileName, items, table="unnamed"):
    """Write values the way sqlitedict did: a pickle in a BLOB column."""
    conn = sqlite3.connect(fileName)
    try:
        conn.execute(f'CREATE TABLE IF NOT EXISTS "{table}" (key TEXT PRIMARY KEY, value BLOB)')
        for key, value in items.items():
            blob = value if isinstance(value, bytes) else pickle.dumps(value, protocol=pickle.HIGHEST_PROTOCOL)
            conn.execute(f'INSERT INTO "{table}" (key, value) VALUES (?, ?)', (key, sqlite3.Binary(blob)))
        conn.commit()
    finally:
        conn.close()


class TempDirTestCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)

    def tearDown(self):
        self.tmp.cleanup()

    def path(self, name):
        return os.path.join(self.tmp.name, name)


class TestCodec(unittest.TestCase):
    def assertRoundTrip(self, obj):
        out = roundtrip(obj)
        self.assertIs(type(out), type(obj))
        self.assertEqual(out, obj)

    def test_scalars(self):
        for obj in [None, True, False, 0, -1, 2**70, 1.5, 0.1, -0.0, 1e-310, math.inf, -math.inf, 1 + 2j, "", "héllo"]:
            with self.subTest(obj=obj):
                self.assertRoundTrip(obj)
        self.assertTrue(math.isnan(roundtrip(math.nan)))
        self.assertEqual(math.copysign(1.0, roundtrip(-0.0)), -1.0)
        self.assertTrue(math.isnan(roundtrip(complex(math.nan, 1)).real))

    def test_containers(self):
        for obj in [[], (), {}, [1, (2, 3.0), {"a": [None, "b"]}], {"k": {"nested": (1,)}, 3: "int key", (1, 2): 0}]:
            with self.subTest(obj=obj):
                self.assertRoundTrip(obj)

    def test_dicts_that_look_like_tags(self):
        for obj in [{"__tuple__": [1, 2]}, {"__ndarray__": "user data"}, {"__float__": "nan"}]:
            with self.subTest(obj=obj):
                self.assertRoundTrip(obj)

    def test_arrays(self):
        arrays = [
            np.arange(12, dtype=float).reshape(3, 4),
            np.array([1 + 2j, 3 - 4j]),
            np.array(3.5),
            np.zeros((0, 3)),
            np.arange(10, dtype=np.int32),
            np.arange(5, dtype=np.uint8),
            np.array([True, False]),
            np.arange(20.0).reshape(4, 5)[:, ::2],  # non-contiguous
            np.asfortranarray(np.arange(6.0).reshape(2, 3)),
            np.arange(4, dtype=">f8"),  # non-native byte order
            np.array([np.nan, np.inf, -0.0]),
        ]
        for arr in arrays:
            with self.subTest(arr=arr):
                out = roundtrip(arr)
                self.assertIsInstance(out, np.ndarray)
                self.assertEqual(out.dtype, arr.dtype)
                self.assertEqual(out.shape, arr.shape)
                assert_array_equal(out, arr)
                self.assertTrue(out.flags.writeable)

    def test_object_arrays(self):
        # constraint bounds are stored like this, e.g. array([None], dtype=object)
        for arr in [np.array([None, 1.0, -2], dtype=object), np.array([[None, "a"], [3, None]], dtype=object)]:
            with self.subTest(arr=arr):
                out = roundtrip(arr)
                self.assertEqual(out.dtype, object)
                self.assertEqual(out.shape, arr.shape)
                self.assertEqual(out.tolist(), arr.tolist())

    def test_numpy_scalars(self):
        for obj, expected in [
            (np.float64(1.5), 1.5),
            (np.int32(-3), -3),
            (np.bool_(True), True),
            (np.complex128(1j), 1j),
        ]:
            with self.subTest(obj=obj):
                out = roundtrip(obj)
                self.assertIs(type(out), type(expected))
                self.assertEqual(out, expected)

    def test_sparse(self):
        dense = np.array([[1.0, 0.0, 2.0], [0.0, 0.0, 3.0]])
        for cls in [
            sparse.csr_matrix,
            sparse.csc_matrix,
            sparse.coo_matrix,
            sparse.lil_matrix,
            sparse.csr_array,
            sparse.coo_array,
        ]:
            with self.subTest(cls=cls):
                out = roundtrip(cls(dense))
                self.assertIs(type(out), cls)
                assert_array_equal(out.toarray(), dense)
        empty = roundtrip(sparse.csr_matrix((3, 4)))
        self.assertEqual(empty.shape, (3, 4))
        self.assertEqual(empty.nnz, 0)

    def test_array_likes(self):
        class ArrayLike:
            def __array__(self, dtype=None, copy=None):
                return np.arange(3.0)

        assert_array_equal(roundtrip(ArrayLike()), np.arange(3.0))

    def test_unsupported_types(self):
        unsupported = [
            lambda x: x,
            {1, 2},
            object(),
            b"bytes",
            pathlib.Path("x"),
            np.array([len], dtype=object),
            np.zeros(2, dtype="f8,i4"),
            np.zeros(2, dtype="datetime64[s]"),
        ]
        for obj in unsupported:
            with self.subTest(obj=obj), self.assertRaises(TypeError):
                encode(obj)

    def test_layout(self):
        x = np.arange(3.0)
        con = np.arange(6, dtype=np.int32).reshape(2, 3)
        header, payload = split(encode({"x": x, "nan": math.nan, "con": con}))
        self.assertEqual(header["nan"], {"__float__": "nan"})
        # the arrays' raw bytes follow the header, in order
        self.assertEqual(header["x"], {"__ndarray__": {"dtype": "<f8", "shape": [3], "offset": 0, "nbytes": 24}})
        self.assertEqual(header["con"]["__ndarray__"]["offset"], 24)
        self.assertEqual(payload, x.tobytes() + con.tobytes())

    def test_corrupt_data(self):
        good = encode({"x": np.arange(5.0)})
        header, payload = split(good)
        emptyHeader, emptyPayload = split(encode(sparse.csr_matrix((2, 2))))
        empty = emptyHeader["__sparse__"]
        arr = header["x"]["__ndarray__"]
        bad = [
            MAGIC,
            MAGIC + struct.pack("<I", 1000) + b"{}",  # header longer than the value
            MAGIC + struct.pack("<I", 9) + b"{not json",
            good[:-1],  # payload cut short
            join({"x": {"__ndarray__": dict(arr, shape=[6])}}, payload),  # shape does not match nbytes
            join({"x": {"__ndarray__": dict(arr, shape=[-5])}}, payload),
            join({"x": {"__ndarray__": dict(arr, offset=8)}}, payload),  # runs past the end of the payload
            join({"x": {"__ndarray__": dict(arr, offset=-8)}}, payload),
            join({"x": {"__ndarray__": dict(arr, nbytes="40")}}, payload),
            join({"x": {"__ndarray__": dict(arr, dtype="|O8")}}, payload),  # object arrays never come from raw bytes
            join({"x": {"__ndarray__": dict(arr, dtype="<f16")}}, payload),
            join({"x": {"__float__": "1e400"}}),
            join({"x": {"__object__": {"class": "Popen", "state": {}}}}),
            join({"x": {"__dict__": [[[1], 2]]}}),  # unhashable key
            join({"x": {"__objarray__": {"shape": [10**12], "items": []}}}),
            join({"x": {"__sparse__": dict(empty, shape=[2**40, 1])}}, emptyPayload),  # would allocate 8 TiB
        ]
        for blob in bad:
            with self.subTest(blob=blob), self.assertRaises(ValueError):
                decode(blob, "key")

    def test_sparse_index_out_of_range(self):
        header, payload = split(encode(sparse.csr_matrix(np.eye(2))))
        for field, values in [("col", [0, 1000000]), ("row", [-1, 1]), ("col", [0])]:
            sp = dict(header["__sparse__"])
            bad = np.array(values, dtype=np.int64).tobytes()
            sp[field] = {"dtype": "<i8", "shape": [len(values)], "offset": len(payload), "nbytes": len(bad)}
            with self.subTest(field=field, values=values), self.assertRaises(ValueError):
                decode(join({"__sparse__": sp}, payload + bad))

    def test_legacy_blob_is_not_loaded(self):
        executed = []

        class Exploit:
            def __reduce__(self):
                return (executed.append, ("pwned",))

        with self.assertRaises(LegacyHistoryError):
            decode(pickle.dumps(Exploit()))
        self.assertEqual(executed, [])


class TestObjects(unittest.TestCase):
    def setUp(self):
        self.optProb = make_stored_optProb()

    def test_subclass(self):
        # stored as the pyOptSparse class it derives from
        class MyOptimization(Optimization):
            pass

        optProb = make_stored_optProb()
        optProb.__class__ = MyOptimization
        self.assertIs(type(roundtrip(optProb)), Optimization)

    def test_optimization(self):
        out = roundtrip(self.optProb)
        self.assertIsInstance(out, Optimization)
        self.assertNotIn("comm", out.__dict__)
        self.assertEqual(list(out.variables), list(self.optProb.variables))
        self.assertEqual(list(out.constraints), ["con", "lin"])
        assert_allclose(out.getDVs()["xvars"], self.optProb.getDVs()["xvars"])
        assert_allclose(out.invXScale, self.optProb.invXScale)


class TestHistoryStore(TempDirTestCase):
    def test_mapping(self):
        fileName = self.path("test.db")
        with HistoryStore(fileName) as db:
            db["b"] = 1
            db["a"] = np.arange(3.0)
            db["c"] = {"x": 2}
            db["b"] = "updated"  # updating keeps the original position
            self.assertEqual(list(db), ["b", "a", "c"])
            self.assertEqual(len(db), 3)
            self.assertIn("a", db)
            self.assertNotIn("missing", db)
            self.assertEqual(db["b"], "updated")
            with self.assertRaises(KeyError):
                db["missing"]
            del db["c"]
            with self.assertRaises(KeyError):
                del db["c"]
            self.assertEqual([k for k, _ in db.items()], ["b", "a"])

        with HistoryStore(fileName) as db:
            self.assertEqual(list(db), ["b", "a"])
            assert_array_equal(db["a"], np.arange(3.0))

    def test_unsupported_values_stored_as_strings(self):
        # e.g. an object a snSTOP function added to the iteration data; pickle used to store anything
        class Note:
            def __str__(self):
                return "note"

        fileName = self.path("test.db")
        with unittest.mock.patch("sys.stdout", new_callable=io.StringIO) as stdout:
            with HistoryStore(fileName) as db:
                for i in range(3):
                    db[str(i)] = {"note": Note(), "names": np.array(["a", "b"]), "x": 1.0}
        # warned once, naming the types
        self.assertEqual(stdout.getvalue().count("cannot store"), 1)
        self.assertIn("Note", stdout.getvalue())
        self.assertEqual(readTable(fileName)["2"], {"note": "note", "names": "['a' 'b']", "x": 1.0})

    def test_tables(self):
        fileName = self.path("test.db")
        with HistoryStore(fileName) as db:
            db["key"] = "default table"
        with HistoryStore(fileName, "other") as db:
            self.assertEqual(len(db), 0)
            db["key"] = "other table"
        with HistoryStore(fileName) as db:
            self.assertEqual(db["key"], "default table")
        for bad in ['x"; DROP TABLE unnamed; --', "", "1abc"]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                HistoryStore(fileName, bad)

    def test_format_version(self):
        fileName = self.path("test.db")
        with HistoryStore(fileName) as db:
            db["k"] = 1
        conn = sqlite3.connect(fileName)
        try:
            self.assertEqual(conn.execute("PRAGMA user_version").fetchone()[0], FORMAT_VERSION)
            conn.execute(f"PRAGMA user_version = {FORMAT_VERSION + 1}")
            conn.commit()
        finally:
            conn.close()
        with self.assertRaisesRegex(HistoryVersionError, "Upgrade pyOptSparse"):
            readTable(fileName)
        with self.assertRaises(HistoryVersionError):
            HistoryStore(fileName)
        with self.assertRaises(HistoryVersionError):
            History(fileName)

    def test_legacy_file_not_marked(self):
        # opening an old file must not label it with the new format version
        fileName = self.path("old.hst")
        shutil.copy(LEGACY_HIST, fileName)
        HistoryStore(fileName).close()
        conn = sqlite3.connect(fileName)
        try:
            self.assertEqual(conn.execute("PRAGMA user_version").fetchone()[0], 0)
        finally:
            conn.close()

    def test_sqlitedict_layout(self):
        # same table as sqlitedict used, with one BLOB per value
        fileName = self.path("test.db")
        with HistoryStore(fileName) as db:
            db["0"] = {"funcs": {"obj": 1.5}, "isMajor": True}
        conn = sqlite3.connect(fileName)
        try:
            columns = [row[1:3] for row in conn.execute("PRAGMA table_info(unnamed)")]
            key, value = conn.execute("SELECT key, value FROM unnamed").fetchone()
        finally:
            conn.close()
        self.assertEqual(columns, [("key", "TEXT"), ("value", "BLOB")])
        self.assertEqual(key, "0")
        self.assertEqual(split(value)[0], {"funcs": {"obj": 1.5}, "isMajor": True})


class TestLegacyFilesRefused(TempDirTestCase):
    def test_history(self):
        with self.assertRaisesRegex(LegacyHistoryError, "convert_history"):
            History(LEGACY_HIST)

    def test_setDVsFromHistory(self):
        with self.assertRaises(LegacyHistoryError):
            make_optProb().setDVsFromHistory(LEGACY_HIST)

    def test_hotstart(self):
        opt = OPT("SLSQP", options={"IPRINT": -1})
        with self.assertRaises(LegacyHistoryError):
            opt(make_optProb(), sens=sens, storeHistory=self.path("new.hst"), hotStart=LEGACY_HIST)

    def test_optview(self):
        for fileName in [LEGACY_HIST, LEGACY_OPENMDAO]:
            with self.subTest(fileName=fileName), self.assertRaises(LegacyHistoryError):
                _OptViewLoader([fileName])

    def test_no_pickle_outside_converter(self):
        pkgDir = os.path.dirname(pyoptsparse.__file__)
        for root, _, files in os.walk(pkgDir):
            for name in files:
                fileName = os.path.join(root, name)
                # view_saved_figure.py and OptView.py use dill only for saved matplotlib figures
                if not name.endswith(".py") or name in ("convert_history.py", "view_saved_figure.py"):
                    continue
                with open(fileName, encoding="utf-8") as f:
                    tree = ast.parse(f.read())
                for node in ast.walk(tree):
                    if isinstance(node, ast.Import):
                        modules = [alias.name for alias in node.names]
                    elif isinstance(node, ast.ImportFrom):
                        modules = [node.module or ""]
                    else:
                        continue
                    for module in modules:
                        with self.subTest(file=fileName):
                            self.assertNotIn(module.split(".")[0], ("pickle", "shelve", "sqlitedict"))


class TestRestrictedUnpickler(unittest.TestCase):
    def test_allowed(self):
        obj = {
            "x": np.arange(3.0),
            "info": OrderedDict(a=1),
            "c": 1j,
            "s": np.float64(2.0),
            "bounds": np.array([None, 1.0], dtype=object),
            "coo": sparse.coo_matrix(np.eye(2)),
            "csc": sparse.csc_matrix(np.eye(2)),
            "csr": sparse.csr_matrix(np.eye(2)),
        }
        # sqlitedict pickled with the highest protocol
        out, replaced = _loads(pickle.dumps(obj, protocol=pickle.HIGHEST_PROTOCOL))
        self.assertEqual(replaced, set())
        assert_array_equal(out["x"], obj["x"])
        self.assertEqual(out["info"], obj["info"])
        self.assertEqual(out["c"], 1j)
        self.assertEqual(out["s"], 2.0)
        self.assertEqual(out["bounds"].tolist(), [None, 1.0])
        for key in ["coo", "csc", "csr"]:
            assert_array_equal(out[key].toarray(), np.eye(2))

    def test_placeholders(self):
        executed = []

        class Exploit:
            def __reduce__(self):
                return (executed.append, ("pwned",))

        class EvalExploit:
            def __reduce__(self):
                return (eval, ("executed.append('pwned')",))

        # nothing outside the allowlist is called; each stands in as a placeholder named after it
        for payload, name in [
            (Exploit(), "builtins.getattr"),
            (EvalExploit(), "builtins.eval"),
            ({"nested": [EvalExploit()]}, "builtins.eval"),
            (pathlib.Path("uno.log"), "pathlib."),
            (print, "builtins.print"),
        ]:
            with self.subTest(payload=payload):
                out, replaced = _loads(pickle.dumps(payload))
                self.assertTrue(any(r.startswith(name) for r in replaced), replaced)
                self.assertIn(name, encode_lenient(out))
        self.assertEqual(executed, [])

    def test_huge_array(self):
        class HugeArray:
            def __reduce__(self):
                return (np.ndarray, ((2**40,), "f8"))

        with self.assertRaises(pickle.UnpicklingError):
            _loads(pickle.dumps(HugeArray()))

    def test_crafted_sparse(self):
        csr = sparse.csr_matrix(np.eye(2))
        csr.indices = np.array([0, 1000000], dtype=csr.indices.dtype)
        coo = sparse.coo_matrix(np.eye(2))
        coo.col = np.array([0, 1000000], dtype=coo.col.dtype)
        for payload in [csr, {"jac": coo}]:
            with self.subTest(payload=payload), self.assertRaises(ValueError):
                _loads(pickle.dumps(payload))


class TestConverter(TempDirTestCase):
    def test_history(self):
        newFile = self.path("new.hst")
        self.assertEqual(convertHistory(LEGACY_HIST, newFile), 0)
        hist = History(newFile)
        self.assertEqual(hist.getDVNames(), ["xvars"])
        self.assertEqual(sorted(hist.getConNames()), ["con"])
        self.assertIsInstance(hist.getOptProb(), Optimization)
        self.assertTrue(sparse.issparse(hist.getOptProb().constraints["lin"].linearJacobian))
        vals = hist.getValues(names=["xvars", "obj"], major=False)
        assert_allclose(vals["xvars"][-1], np.ones(N), atol=1e-4)
        self.assertLess(vals["obj"][-1, 0], 1e-8)

        # every value is now in the new format, and the keys keep their order
        conn = sqlite3.connect(newFile)
        oldConn = sqlite3.connect(LEGACY_HIST)
        try:
            self.assertTrue(all(v.startswith(MAGIC) for (v,) in conn.execute("SELECT value FROM unnamed")))
            self.assertEqual(conn.execute("PRAGMA user_version").fetchone()[0], FORMAT_VERSION)
            keys = conn.execute("SELECT key FROM unnamed ORDER BY rowid").fetchall()
            self.assertEqual(keys, oldConn.execute("SELECT key FROM unnamed ORDER BY rowid").fetchall())
        finally:
            conn.close()
            oldConn.close()

    def test_hotstart_from_converted(self):
        hotStart = self.path("converted.hst")
        convertHistory(LEGACY_HIST, hotStart)
        opt = OPT("SLSQP", options={"IPRINT": -1, "ACC": 1e-8})
        sol = opt(make_optProb(), sens=sens, storeHistory=self.path("new.hst"), hotStart=hotStart)
        assert_allclose(sol.xStar["xvars"], np.ones(N), atol=1e-4)
        # every evaluation was replayed from the converted file
        self.assertEqual(sol.userObjCalls, 0)

    def test_openmdao(self):
        newFile = self.path("openmdao.db")
        convertHistory(LEGACY_OPENMDAO, newFile)
        ov = _OptViewLoader([newFile])
        # only iteration 2 has derivative info, so it is the only major iteration
        self.assertEqual(sorted(ov.func_data_all), ["con (c)", "obj (o)"])
        self.assertEqual(sorted(ov.var_data_all), ["p", "x (dv)"])
        assert_array_equal(ov.func_data_all["obj (o)"][0], [5.0])
        assert_array_equal(ov.func_data_all["con (c)"][0], [2.0, 4.0])
        assert_array_equal(ov.var_data_all["x (dv)"][0], [2.0])

    def test_optview_pyoptsparse(self):
        newFile = self.path("new.hst")
        convertHistory(LEGACY_HIST, newFile)
        ov = _OptViewLoader([newFile])
        self.assertIn("obj", ov.func_data_all)
        self.assertIn("xvars", ov.var_data_all)
        self.assertIn("xvars", ov.bounds)

    def test_unknown_classes(self):
        # e.g. a pathlib.Path given as Uno's logger_stream: stored as a string, so History still opens the file
        oldFile = self.path("old.hst")
        shutil.copy(LEGACY_HIST, oldFile)
        conn = sqlite3.connect(oldFile)
        try:
            # the fixture is trusted test data
            metadata = pickle.loads(conn.execute("SELECT value FROM unnamed WHERE key = 'metadata'").fetchone()[0])
            metadata["optOptions"]["logger_stream"] = pathlib.Path("uno.log")
            conn.execute("UPDATE unnamed SET value = ? WHERE key = 'metadata'", (pickle.dumps(metadata),))
            conn.commit()
        finally:
            conn.close()
        newFile = self.path("new.hst")
        with unittest.mock.patch("sys.stderr", new_callable=io.StringIO) as stderr:
            self.assertEqual(convertHistory(oldFile, newFile), 0)
        self.assertIn("Key 'metadata'", stderr.getvalue())
        stored = History(newFile).getMetadata()["optOptions"]["logger_stream"]
        self.assertTrue(stored.startswith("<pathlib.") and stored.endswith("Path>"), stored)

    def test_corrupt_values(self):
        oldFile = self.path("old.hst")
        write_legacy(oldFile, {"0": {"x": 1}, "bad": b"\x80\x05not a pickle", "last": "0"})
        newFile = self.path("new.hst")
        with self.assertRaisesRegex(ValueError, "'bad'"):
            convertHistory(oldFile, newFile)
        self.assertFalse(os.path.exists(newFile))

        with unittest.mock.patch("sys.stderr", new_callable=io.StringIO) as stderr:
            self.assertEqual(convertHistory(oldFile, newFile, skipErrors=True), 1)
        self.assertIn("Skipping key 'bad'", stderr.getvalue())
        with HistoryStore(newFile) as db:
            self.assertEqual(list(db), ["0", "last"])

    def test_unfinished_write(self):
        # a run killed during a write leaves a journal file; the file must still be readable
        fileName = self.path("opt.hst")
        with HistoryStore(fileName) as db:
            db["0"] = {"x": np.arange(3.0)}
        killed = self.path("killed.hst")
        db = HistoryStore(fileName)
        db["1"] = {"x": np.zeros(100000)}  # uncommitted, so the journal is still there
        shutil.copy(fileName, killed)
        shutil.copy(fileName + "-journal", killed + "-journal")
        db.close()
        self.assertEqual(list(readTable(killed)), ["0"])
        convertHistory(killed, self.path("converted.hst"))

    def test_existing_output(self):
        newFile = self.path("new.hst")
        convertHistory(LEGACY_HIST, newFile)
        with self.assertRaises(FileExistsError):
            convertHistory(LEGACY_HIST, newFile)

    def test_cli(self):
        newFile = self.path("new.hst")
        with unittest.mock.patch("sys.stdout", new_callable=io.StringIO):
            self.assertEqual(main([LEGACY_HIST, newFile]), 0)
        History(newFile)
        with unittest.mock.patch("sys.stderr", new_callable=io.StringIO) as stderr:
            self.assertEqual(main([self.path("missing.hst"), self.path("out.hst")]), 1)
        self.assertIn("Error", stderr.getvalue())


class TestStoreHistory(TempDirTestCase):
    def test_sparse_sens(self):
        # scipy sparse Jacobians returned by the user are stored in the history file
        def sparseSens(xdict, funcs):
            funcsSens, fail = sens(xdict, funcs)
            # keep the zero entries, so the sparsity pattern matches the dense Jacobian
            dcon = funcsSens["con"]["xvars"]
            funcsSens["con"]["xvars"] = sparse.coo_matrix((dcon[0], ([0] * N, list(range(N)))), shape=(1, N))
            return funcsSens, fail

        histFile = self.path("opt.hst")
        opt = OPT("SLSQP", options={"IPRINT": -1})
        opt(make_optProb(), sens=sparseSens, storeHistory=histFile)
        hist = History(histFile)
        stored = [
            hist.read(i)["funcsSens"]["con"]["xvars"] for i in hist.getCallCounters() if "funcsSens" in hist.read(i)
        ]
        self.assertGreater(len(stored), 0)
        self.assertIsInstance(stored[0], sparse.coo_matrix)

    def test_unencodable_option(self):
        histFile = self.path("opt.hst")
        opt = OPT("SLSQP", options={"IPRINT": -1})
        opt.options["callback"] = print  # e.g. a callable or a path, which the format cannot store
        opt(make_optProb(), sens=sens, storeHistory=histFile)
        options = History(histFile).getMetadata()["optOptions"]
        self.assertEqual(options["callback"], str(print))
        self.assertEqual(options["IPRINT"], -1)


class _OptViewLoader(OVBaseClass):
    """The parts of OptView needed to call OptimizationHistory() without a GUI."""

    def __init__(self, histList):
        self.histList = histList
        self.bounds = {}
        self.scaling = {}
        self.warnings = []
        self.OptimizationHistory()

    def warning_display(self, string=""):
        self.warnings.append(string)


if __name__ == "__main__":
    unittest.main()
