"""
island: storm-environment ingredients from WRF output.

Modules
-------
constants    physical constants (one value each, used everywhere)
readers      turn each WRF output style into a standard ``WRFState``
ingredients  the physics, on plain NumPy arrays
pipeline     compute everything for one state and write a NetCDF file

See ../README.md for usage.
"""

from .pipeline import __version__, compute_ingredients, save
from .readers import (WRFState, compact_file_groups, read_compact,
                      read_wrfout)
