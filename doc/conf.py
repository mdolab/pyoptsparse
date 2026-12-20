# Standard Python modules
import os
import re
import sys

# External modules
from setuptools_scm import get_version
from sphinx_mdolab_theme.config import *

# -- Path setup --------------------------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.


sys.path.insert(0, os.path.abspath("../"))


# -- Project information -----------------------------------------------------

project = "pyOptSparse"
# version_file (resolved relative to this file's directory) is written into the checkout so
# that optionstable can import pyoptsparse from the source tree (RTD does not install the package)
version = get_version(root="..", relative_to=__file__, version_file="../pyoptsparse/_version.py")

# Minimum unopy version, read from the wrapper source without importing it so that the docs stay in sync.
# Available in the rst files as the |unopy_min_version| substitution.
_uno_source = open(os.path.join(os.path.dirname(__file__), "../pyoptsparse/pyUno/pyUno.py")).read()
unopy_min_version = re.search(r'^_UNOPY_MIN_VERSION = "(.+)"$', _uno_source, re.MULTILINE).group(1)
rst_epilog = f".. |unopy_min_version| replace:: {unopy_min_version}"

# -- General configuration ---------------------------------------------------

# mock import for autodoc
autodoc_mock_imports = ["baseclasses", "sqlitedict"]

# logo
html_logo = "_static/pyOptSparse_logo.svg"
html_theme_options["logo_only"] = True

# bibtex
bibtex_bibfiles = ["pyoptsparse.bib"]

# autolink
extensions.extend(["sphinx_codeautolink"])
codeautolink_concat_default = True
codeautolink_warn_on_missing_inventory = True
codeautolink_warn_on_failed_resolve = True
