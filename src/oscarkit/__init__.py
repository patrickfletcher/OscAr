"""Measure and inspect oscillations in imaging time series.

The numerical library never imports the optional desktop application, so
scripts and batch jobs run without Qt installed.
"""

from importlib.metadata import version

from oscarkit._example import create_example
from oscarkit._exports import export_results
from oscarkit.compute import analyze, estimate_spectrum, fit_trend
from oscarkit.io import load_settings, read_csv, read_workbook
from oscarkit.model import build_observation, infer_cadence
from oscarkit.project import Project, ProjectConflictError
from oscarkit.results import Status
from oscarkit.session import Draft

__version__ = version("oscarkit")

__all__ = [
    "Draft",
    "Project",
    "ProjectConflictError",
    "Status",
    "__version__",
    "analyze",
    "build_observation",
    "create_example",
    "estimate_spectrum",
    "export_results",
    "fit_trend",
    "infer_cadence",
    "load_settings",
    "read_csv",
    "read_workbook",
]
