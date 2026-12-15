"""Measure and inspect oscillations in imaging time series.

The numerical library never imports the optional desktop application, so
scripts and batch jobs run without Qt installed.
"""

from importlib.metadata import version

from oscarkit.compute import analyze
from oscarkit.io import read_csv, read_workbook
from oscarkit.model import build_observation, infer_cadence

__version__ = version("oscarkit")

__all__ = [
    "__version__",
    "analyze",
    "build_observation",
    "infer_cadence",
    "read_csv",
    "read_workbook",
]
