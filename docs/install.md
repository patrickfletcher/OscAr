# Install OscarKit

You need Python 3.13 or later. You do not need Microsoft Excel. If the inspector
already opens on your computer, go to the [practice recording](getting-started.md).

## From a package file

OscarKit currently comes as a file ending in `.whl`. Put it in a folder you can
write to. If your filename differs from the one below, use yours. The first
installation also downloads the desktop components.

**Windows.** Open the folder in File Explorer. Type `powershell` in the address
bar and press Enter. Run these commands.

```powershell
python --version
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install "./oscarkit-0.2.0.dev0-py3-none-any.whl[gui]"
.\.venv\Scripts\oscarkit-inspect.exe
```

**macOS or Linux.** Open a terminal in the folder. Run these commands. They have
not been tried on a lab computer yet.

```sh
python3 --version
python3 -m venv .venv
.venv/bin/python -m pip install "./oscarkit-0.2.0.dev0-py3-none-any.whl[gui]"
.venv/bin/oscarkit-inspect
```

The first command shows your Python version. If it is older than 3.13, install a
newer Python first. The second command creates a private environment in this
folder. To open the inspector next time, return to the folder and run only the
last command.

## Without the desktop

To use only the [Python library](python.md), replace `[gui]` with `[excel]` in the
third command and skip the fourth. Delete `[excel]` too if you need only NumPy
arrays and CSV files.

## From a source checkout

With [uv](https://docs.astral.sh/uv/) installed, run these commands from the
repository root.

```console
uv sync --no-default-groups --extra gui
uv run oscarkit-inspect
```

Next, [inspect a practice recording](getting-started.md).
