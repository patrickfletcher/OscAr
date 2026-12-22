"""Decide which inspector commands can act on the current selection or project."""

from dataclasses import dataclass

from .model import InspectorModel


@dataclass(frozen=True, slots=True, kw_only=True)
class Commands:
    """Share a decision across menu entries, shortcuts and toolbar buttons."""

    open_session: bool
    edit_project: bool = False
    edit_selection: bool = False
    edit_window: bool = False
    undo: bool = False
    redo: bool = False
    save: bool = False
    save_as: bool = False
    export: bool = False
    choose_workbook: bool = False


def available_commands(
    model: InspectorModel | None,
    *,
    settings_open: bool = False,
    exporting: bool = False,
    pending: bool = False,
    results_active: bool = False,
) -> Commands:
    """Combine session facts with temporary edits that only the view knows about."""
    if model is None:
        return Commands(open_session=not settings_open and not exporting)

    draft = model.draft
    moving = model.moving_bounds is not None
    # A drag has no history entry until release. Undo would target an older edit.
    edit = not settings_open and model.preview is None and not moving
    # An export owns its inputs. Editing can continue while writes to the
    # project and replacing the session must wait.
    can_replace = edit and not exporting
    # A saved result row can refer to a different ROI than the explorer.
    selection = edit and not results_active
    saved = model.project is not None
    export = False
    if not exporting and not pending and not moving:
        # A settings preview leaves the saved revision available for export.
        # A standalone result belongs to the currently displayed calculation.
        export = not draft.dirty if saved else edit and bool(model.available_readouts())
    return Commands(
        open_session=can_replace,
        edit_project=edit,
        edit_selection=selection,
        edit_window=selection and model.traces_visible,
        undo=edit and draft.can_undo,
        redo=edit and draft.can_redo,
        save=can_replace and (not saved or pending or draft.dirty),
        save_as=can_replace,
        export=export,
        choose_workbook=not exporting,
    )
