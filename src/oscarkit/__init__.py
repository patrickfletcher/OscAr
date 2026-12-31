"""Analyze oscillations and other activity in biological time series.

The numerical library never imports the optional desktop application, so
scripts and batch jobs run without Qt installed.
"""

from importlib.metadata import version

from oscarkit._changes import PendingChange
from oscarkit._curation import AfterGap, ExcludedTimeSpan, Roi, WindowRoi
from oscarkit._example import create_example
from oscarkit.compute import (
    analyze,
    detect_peaks,
    detect_plateaus,
    estimate_spectrum,
    find_support,
    fit_baseline,
    prepare_detector_input,
)
from oscarkit.errors import (
    DataError,
    OscarKitError,
    OscarKitWarning,
    ProjectError,
    SettingsError,
)
from oscarkit.export import column_catalog, export_project, export_results
from oscarkit.io import (
    ColumnMapping,
    LayoutOptions,
    ReaderError,
    read_csv,
    read_roi_outlines,
    read_workbook,
    resolve_roi_bounds,
)
from oscarkit.model import (
    Recording,
    RoiBounds,
    RoiOutline,
    RoiOutlines,
    SourceSelection,
    build_observation,
    infer_sampling_interval,
)
from oscarkit.project import Project, ProjectConflictError
from oscarkit.results import Status
from oscarkit.session import Draft, ProjectMeasurement, RequestKey
from oscarkit.settings import (
    SETTING_FIELDS,
    ProjectSettings,
    ReadoutSettings,
    check_settings,
    load_preset,
    load_settings,
    save_settings,
    settings_identity,
)

__version__ = version("oscarkit")

__all__ = [
    "SETTING_FIELDS",
    "AfterGap",
    "ColumnMapping",
    "DataError",
    "Draft",
    "ExcludedTimeSpan",
    "LayoutOptions",
    "OscarKitError",
    "OscarKitWarning",
    "PendingChange",
    "Project",
    "ProjectConflictError",
    "ProjectError",
    "ProjectMeasurement",
    "ProjectSettings",
    "ReaderError",
    "ReadoutSettings",
    "Recording",
    "RequestKey",
    "Roi",
    "RoiBounds",
    "RoiOutline",
    "RoiOutlines",
    "SettingsError",
    "SourceSelection",
    "Status",
    "WindowRoi",
    "__version__",
    "analyze",
    "build_observation",
    "check_settings",
    "column_catalog",
    "create_example",
    "detect_peaks",
    "detect_plateaus",
    "estimate_spectrum",
    "export_project",
    "export_results",
    "find_support",
    "fit_baseline",
    "infer_sampling_interval",
    "load_preset",
    "load_settings",
    "prepare_detector_input",
    "read_csv",
    "read_roi_outlines",
    "read_workbook",
    "resolve_roi_bounds",
    "save_settings",
    "settings_identity",
]
