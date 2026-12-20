"""Save and reopen one recording with recoverable local file transactions."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

from oscarkit._files import rename_new
from oscarkit._project_files import RAW, decode, encode, valid_layout
from oscarkit.errors import ProjectError
from oscarkit.session import Draft

_CONTROL = ".oscarkit"
_REVISION = f"{_CONTROL}/revision.json"
_PENDING = f"{_CONTROL}/pending"


class ProjectConflictError(ProjectError):
    """The files changed since the saved revision or during recovery."""

    def __init__(self, files: tuple[str, ...]) -> None:
        """Identify the conflicting files or revision."""
        self.files = files
        super().__init__("Project files changed on disk: " + ", ".join(files))


def _digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _file_digest(path: Path) -> str | None:
    try:
        with path.open("rb") as stream:
            return hashlib.file_digest(stream, "sha256").hexdigest()
    except FileNotFoundError:
        return None


def _json(data: object) -> bytes:
    return (json.dumps(data, indent=2) + "\n").encode("utf-8")


def _write(path: Path, data: bytes) -> None:
    with path.open("wb") as stream:
        stream.write(data)
        stream.flush()
        os.fsync(stream.fileno())


def _sync_directory(path: Path) -> None:
    # Windows does not expose directory fsync through the standard library.
    if os.name != "nt":
        fd = os.open(path, os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)


@contextmanager
def _lock(root: Path) -> Iterator[None]:
    # Keep the lock file in place. Closing it releases the OS lock after a crash.
    with (root / _CONTROL / "lock").open("a+b") as stream:
        stream.seek(0)
        try:
            if sys.platform == "win32":
                import msvcrt

                msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl

                fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            raise OSError(
                "OscarKit is already reading or saving this project. Try again."
            ) from exc
        yield


@dataclass(frozen=True, slots=True)
class _Change:
    file: str
    before: str | None
    after: str | None


def _replace_file(root: Path, file: str, payload: bytes) -> None:
    # Keep the journal payload intact until every replacement has completed.
    stage = root / _PENDING / "replacement"
    _write(stage, payload)
    target = root / file
    if not target.parent.exists():
        target.parent.mkdir(parents=True, exist_ok=True)
        _sync_directory(target.parent.parent)
    if file.startswith(RAW):
        # Never overwrite a raw file, even if another writer just created it.
        # Use a unique staging name so a crash cannot leave the next
        # replacement pointing to a hard link to the protected copy.
        original = stage.with_name(uuid4().hex)
        stage.rename(original)
        original.chmod(0o444)
        if os.name == "nt":
            original.rename(target)  # Windows refuses an existing target.
        else:
            os.link(original, target)
            original.unlink()
    else:
        stage.replace(target)
    _sync_directory(target.parent)


def _recover(root: Path) -> None:
    pending = root / _PENDING
    if not pending.exists():
        return
    changes = [
        _Change(**entry)
        for entry in json.loads((pending / "changes.json").read_bytes())
    ]
    names = [c.file for c in changes]
    if (
        not names
        or names[-1] != _REVISION
        or len(names) != len(set(names))
        or not valid_layout({c.file for c in changes[:-1] if c.before is not None})
        or not valid_layout({c.file for c in changes[:-1] if c.after is not None})
        or any(
            c.file.startswith(RAW) and c.before is not None and c.before != c.after
            for c in changes
        )
        or any((root / f).resolve() != root / f for f in names)
    ):
        raise ProjectError("The pending save journal has an unexpected file list.")
    found = [_file_digest(root / c.file) for c in changes]
    conflicts = tuple(
        c.file
        for c, digest in zip(changes, found, strict=True)
        if digest not in (c.before, c.after)
    )
    if conflicts:
        raise ProjectConflictError(conflicts)
    replacements: list[tuple[_Change, bytes | None]] = []
    for i, (change, digest) in enumerate(zip(changes, found, strict=True)):
        if digest != change.after:
            if change.after is None:
                replacements.append((change, None))
                continue
            payload = (pending / f"{i}.after").read_bytes()
            if _digest(payload) != change.after:
                raise ProjectError(
                    f"The pending data for {change.file} are incomplete."
                )
            replacements.append((change, payload))
    for change, staged in replacements:
        if _file_digest(root / change.file) != change.before:
            raise ProjectConflictError((change.file,))
        if staged is None:
            (root / change.file).unlink()
            _sync_directory((root / change.file).parent)
        else:
            _replace_file(root, change.file, staged)
    conflicts = tuple(c.file for c in changes if _file_digest(root / c.file) != c.after)
    if conflicts:
        raise ProjectConflictError(conflicts)
    # A crash during cleanup must leave either a complete journal or none.
    complete = pending.with_name(f"complete-{uuid4().hex}")
    rename_new(pending, complete)
    _sync_directory(pending.parent)
    shutil.rmtree(complete, ignore_errors=True)


def _commit(
    root: Path,
    previous: dict[str, str],
    updates: dict[str, bytes],
    after: dict[str, str],
) -> str:
    revision = uuid4().hex
    updates[_REVISION] = _json({"revision": revision, "files": after.copy()})
    after[_REVISION] = _digest(updates[_REVISION])
    pending = root / _PENDING
    with TemporaryDirectory(dir=pending.parent, prefix="stage-") as directory:
        stage = Path(directory) / "journal"
        stage.mkdir()
        changes = []
        # The revision is replaced after adding or removing files.
        names = (*sorted((previous.keys() | after.keys()) - {_REVISION}), _REVISION)
        for i, name in enumerate(names):
            changes.append(_Change(name, previous.get(name), after.get(name)))
            if name in after and after[name] != previous.get(name):
                _write(stage / f"{i}.after", updates[name])
        _write(stage / "changes.json", _json([asdict(c) for c in changes]))
        _sync_directory(stage)
        rename_new(stage, pending)
        _sync_directory(pending.parent)
    _recover(root)
    return revision


def _read_revision(root: Path) -> tuple[str, dict[str, str]]:
    data = (root / _REVISION).read_bytes()
    payload = json.loads(data)
    digests: dict[str, str] = payload["files"]
    if (
        not valid_layout(set(digests))
        or not isinstance(payload["revision"], str)
        or any((root / name).resolve() != root / name for name in digests)
    ):
        raise ProjectError(
            "The project revision has an unexpected file list or identifier."
        )
    return payload["revision"], digests | {_REVISION: _digest(data)}


class Project:
    """A saved multi-recording project with a content-checked revision."""

    def __init__(self, path: Path, draft: Draft) -> None:
        """Pair a folder with the last draft successfully opened or saved."""
        self.path = path
        self.draft = draft

    @classmethod
    def create(cls, path: Path | str, draft: Draft) -> Project:
        """Write the first complete revision to a new directory."""
        root = Path(path).resolve()
        if root.exists():
            raise FileExistsError(f"Choose a new project folder: {root}")
        draft._current.validate()
        files = encode(draft._current, include_source=True)
        revision = uuid4().hex
        files[_REVISION] = _json(
            {
                "revision": revision,
                "files": {name: _digest(data) for name, data in files.items()},
            }
        )
        root.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=root.parent, prefix=".oscarkit-create-") as temp:
            stage = Path(temp) / "project"
            stage.mkdir()
            for name, data in files.items():
                target = stage / name
                target.parent.mkdir(parents=True, exist_ok=True)
                _write(target, data)
                if name.startswith(RAW):
                    target.chmod(0o444)
            for directory in sorted({(stage / f).parent for f in files}, reverse=True):
                _sync_directory(directory)
            if (stage / "raw").exists():
                for folder in (stage / "raw").iterdir():
                    _sync_directory(folder)
                _sync_directory(stage / "raw")
            _sync_directory(stage / "recordings")
            rename_new(stage, root)
            _sync_directory(root.parent)
        return cls(root, replace(draft, _saved=draft._current, base_revision=revision))

    @classmethod
    def open(cls, path: Path | str) -> Project:
        """Recover a pending save and read the current complete revision."""
        root = Path(path).resolve()
        with _lock(root):
            _recover(root)
            revision, digests = _read_revision(root)
            files = {}
            conflicts = []
            for name in digests.keys() - {_REVISION}:
                try:
                    data = (root / name).read_bytes()
                except FileNotFoundError:
                    conflicts.append(name)
                    continue
                if _digest(data) != digests[name]:
                    conflicts.append(name)
                files[name] = data
            if conflicts:
                raise ProjectConflictError(tuple(conflicts))
        state = decode(files)
        return cls(root, Draft(state, state, base_revision=revision))

    def _export_copy(self, draft: Draft, *, include_samples: bool) -> dict[str, bytes]:
        """Read the opened revision under its lock before publishing measurements."""
        if draft.dirty or draft.base_revision is None:
            raise ProjectError("Save the project before exporting edits or previews.")
        with _lock(self.path):
            _recover(self.path)
            revision, digests = _read_revision(self.path)
            if draft.base_revision != revision or draft._current != self.draft._saved:
                raise ProjectConflictError((_REVISION,))
            copied = {}
            for name, digest in digests.items():
                if name.startswith(RAW) or (
                    (name.endswith("/samples.csv") or name == _REVISION)
                    and not include_samples
                ):
                    if _file_digest(self.path / name) != digest:
                        raise ProjectConflictError((name,))
                    continue
                try:
                    data = (self.path / name).read_bytes()
                except FileNotFoundError as exc:
                    raise ProjectConflictError((name,)) from exc
                if _digest(data) != digest:
                    raise ProjectConflictError((name,))
                copied[name] = data
            if include_samples and any(name.startswith(RAW) for name in digests):
                # The normalized copy must reopen without sharing the acquisition.
                copied[_REVISION] = _json(
                    {
                        "revision": revision,
                        "files": {k: digests[k] for k in copied if k != _REVISION},
                    }
                )
        return copied

    def export(
        self,
        directory: Path | str,
        *,
        draft: Draft | None = None,
        include_spectra: bool = False,
        include_samples: bool = False,
        include_workbook: bool = False,
    ) -> Path:
        """Export measurements and a copy of the saved project decisions."""
        from oscarkit.export import export_project

        return export_project(
            self,
            directory,
            draft=draft,
            include_spectra=include_spectra,
            include_samples=include_samples,
            include_workbook=include_workbook,
        )

    def save(self, draft: Draft) -> Draft:
        """Commit the draft and return it rebased, with undo history intact.

        A conflict raises ProjectConflictError. The caller still owns its draft.
        """
        draft._current.validate()
        updates = encode(draft._current)
        with _lock(self.path):
            _recover(self.path)
            revision, digests = _read_revision(self.path)
            conflicts = tuple(
                name
                for name, digest in digests.items()
                if _file_digest(self.path / name) != digest
            )
            if conflicts:
                raise ProjectConflictError(conflicts)
            previous = {
                key: value for key, value in digests.items() if key != _REVISION
            }
            intended = {name: _digest(data) for name, data in updates.items()}
            # Detaching an outline, re-importing or undoing an addition
            # cannot delete any source already accepted into this project.
            for name, digest in previous.items():
                if name.startswith(RAW) and intended.setdefault(name, digest) != digest:
                    raise ProjectConflictError((name,))
            new_conflicts = tuple(
                name
                for name in intended.keys() - previous.keys()
                if (self.path / name).exists()
                or (self.path / name).resolve() != self.path / name
            )
            if new_conflicts:
                raise ProjectConflictError(new_conflicts)
            if revision != draft.base_revision and intended != previous:
                raise ProjectConflictError((_REVISION,))
            if intended != previous:
                revision = _commit(self.path, digests, updates, intended)
        self.draft = replace(draft, _saved=draft._current, base_revision=revision)
        return self.draft


__all__ = ["Project", "ProjectConflictError"]
