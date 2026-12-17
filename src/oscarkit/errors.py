"""Errors that callers can handle at OscarKit's public boundaries."""


class OscarKitError(ValueError):
    """Base class for problems in user input or stored data."""


class SettingsError(OscarKitError):
    """A settings field or schema is invalid."""


class ProjectError(OscarKitError):
    """The project structure or an edit is invalid."""


class DataError(OscarKitError):
    """The supplied recording data are invalid."""


class OscarKitWarning(UserWarning):
    """A qualification about a requested calculation."""
