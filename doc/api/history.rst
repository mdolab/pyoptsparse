.. _history:

History
-------

Suppose we have an optimization problem with one DV group ``xvars``, one constraint ``con``, and the objective is called ``obj``.
In this case, the history file would have the following layout::

    ├── metadata
    │   ├── optName
    │   ├── optOptions
    │   ├── nprocs
    │   ├── startTime
    │   ├── endTime
    │   ├── optTime
    │   ├── optimizer
    │   ├── version
    │   └── optVersion
    ├── optProb
    ├── varInfo
    │   └── xvars
    │       ├── lower
    │       ├── upper
    │       └── scale
    ├── conInfo
    │   └── con
    │       ├── lower
    │       ├── upper
    │       └── scale
    ├── objInfo
    │   └── obj
    │       └── scale
    ├── 0
    │   ├── xuser
    │   │   └── xvars
    │   ├── funcs
    │   │   ├── obj
    │   │   └── con
    │   ├── iter
    │   ├── fail
    │   ├── isMajor
    |   └── time
    ├── 1
    │   ├── xuser
    │   │   └── xvars
    │   ├── funcsSens
    │   │   ├── obj
    │   │   │   └── xvars
    │   │   └── con
    │   │       └── xvars
    │   ├── iter
    │   ├── fail
    │   ├── isMajor
    |   └── time
    └── last


The main optimization history is indexed via call counters, in this example ``0`` and ``1``.
Note that they do not match the major/minor iterations of a given optimizer, since gradient evaluations are stored separate from the function evaluation.

For SNOPT and IPOPT, a number of other values can be requested and stored in each major iteration, such as the feasibility and optimality.
See SNOPT and IPOPT documentation pages for more details.

.. _history-format:

File format
===========
A history file is an SQLite database with a single table, ``unnamed``, holding ``(key, value)`` rows, the same layout as before.
Each value is a BLOB made of the marker ``PYOS``, the length of a JSON header as a 4-byte little-endian integer, the header, and then the raw ``arr.tobytes()`` of every numpy array in the value.
The header holds the structure of the value; an array appears in it as ``{"__ndarray__": {"dtype": "<f8", "shape": [...], "offset": ..., "nbytes": ...}}``, locating its bytes after the header.
This makes the file readable without pyOptSparse, for example in Python:

.. code-block:: python

    import json, sqlite3, struct
    import numpy as np

    value = sqlite3.connect("opt.hst").execute("SELECT value FROM unnamed WHERE key = '0'").fetchone()[0]
    n = struct.unpack("<I", value[4:8])[0]
    header, payload = json.loads(value[8 : 8 + n]), value[8 + n :]
    a = header["xuser"]["xvars"]["__ndarray__"]
    xvars = np.frombuffer(payload, a["dtype"], offset=a["offset"], count=a["nbytes"] // np.dtype(a["dtype"]).itemsize)

Other types that JSON cannot represent are stored as a JSON object with one reserved key, such as ``{"__tuple__": [...]}``.
The full list of tags is in :mod:`pyoptsparse.pyOpt_sqlite`.

The format version is stored in the SQLite header and can be read with ``PRAGMA user_version;``.
The current version is 1; files written before versioning (by older pyOptSparse) have version 0.
A version newer than the installed pyOptSparse supports raises an error asking you to upgrade.

Converting older history files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
History files written by older versions of pyOptSparse store each value as a Python pickle.
Loading a pickle can run arbitrary code, so pyOptSparse no longer reads these files directly: ``History``, hot starts, ``setDVsFromHistory`` and OptView all raise an error that points here.
If you trust the file, convert it once:

.. code-block:: bash

    python -m pyoptsparse.convert_history old.hst new.hst

The converter loads the pickles with a restricted unpickler that never imports or calls a class pyOptSparse did not store in history files, such as a ``pathlib.Path`` among the optimizer options; those values are written as strings with their name.
It also converts the OpenMDAO 1.x recorder files that OptView used to read.
Pass ``--skip-errors`` to leave out values it cannot convert instead of stopping.
The same conversion is available from Python as :func:`pyoptsparse.convert_history.convertHistory`.


API
===
.. currentmodule:: pyoptsparse.pyOpt_history

.. autoclass:: History
   :members:
