# Install OscarKit

If the inspector already opens on your computer, go to the
[practice recording](getting-started.md). You do not need Microsoft Excel.

| You want to | Follow |
| --- | --- |
| Try OscarKit | [Quick run](#quick-run) |
| Keep the same version for a whole study | [From the source code](#from-the-source-code) |
| Use a file ending in `.whl` that someone gave you | [From a package file](#from-a-package-file) |

OscarKit is not on PyPI yet. Version 0.1.0 under **Releases** on GitHub is the earlier
MATLAB toolbox.

## Quick run

1. Install [uv](https://docs.astral.sh/uv/getting-started/installation/), a free tool
   that runs Python programs. It also supplies Python if your computer needs it.
2. Open a new terminal. On Windows, open the Start menu, type `powershell` and press
   Enter.
3. Run this command.

```console
uvx --python 3.13 --from "oscarkit[gui] @ https://github.com/patrickfletcher/OscAr/archive/refs/heads/main.zip" oscarkit-inspect
```

The inspector opens. The first run downloads OscarKit and the desktop components. To
open the inspector again, run the same command. To get the newest version, add
`--refresh` after `uvx`.

To open a recording or a project directly, add its path to the end of the command.

## From the source code

Your copy stays the same until you replace it, so a study can keep one version.

1. Install [uv](https://docs.astral.sh/uv/getting-started/installation/).
2. On the [repository page](https://github.com/patrickfletcher/OscAr), choose
   **Code → Download ZIP**. Extract the file into a folder you can write to.
3. Open a terminal in the extracted folder that contains `pyproject.toml`. On Windows,
   open that folder in File Explorer, type `powershell` in the address bar and press
   Enter.
4. Run this command. The first run also downloads the desktop components.

```console
uv run --no-default-groups --extra gui oscarkit-inspect
```

To open the inspector next time, run the same command in the same folder.

Write down the date of your download. Exports from a ZIP copy do not record the exact
source version. If you use Git, clone the repository instead. Exports then record it.

## From a package file

You need Python 3.13 or later. Put the `.whl` file in a folder you can write to. If
your filename differs from the one below, use yours. The first installation also
downloads the desktop components.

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

### Without the desktop

To use only the [Python library](python.md), replace `[gui]` with `[excel]` in the
third command and skip the fourth. Delete `[excel]` too if you need only NumPy
arrays and CSV files.

Next, [inspect a practice recording](getting-started.md).
