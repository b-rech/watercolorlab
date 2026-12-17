"""
Module: __init__.py
Purpose: Expose the public watercolorlab package API.
Author: Bruno Rech
Institution: INPE
Created: 2026-03-12
Python: 3.11+

Dependencies: watercolorlab.spectra, watercolorlab.io
Public API: Spectra, read_files, read_spc_files, read_asc_spectrum, read_asc_files
"""

from .spectra import Spectra
from .io import read_files, read_spc_files, read_asc_spectrum, read_asc_files

__all__ = [
    'Spectra',
    'read_files',
    'read_spc_files',
    'read_asc_spectrum',
    'read_asc_files',
]

# Keep this package-level version synchronized with pyproject.toml.
__version__ = '1.0.0'