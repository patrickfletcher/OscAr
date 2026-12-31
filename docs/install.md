# Install and open the inspector

If the inspector already opens on your computer, go straight to the
[practice recording](getting-started.md). The desktop can read Excel files
on a computer without Microsoft Excel.

## If a colleague gave you a package file

The current development package comes as a file ending in `.whl`. Keep
it in a folder you can write to. You need Python 3.13 or later. The first
installation also downloads the Excel readers and desktop components.
Use the commands for your computer. Substitute the filename you received
if it differs from the one shown.

### Windows

Open the folder containing the file in File Explorer. Type `powershell`
in the address bar and press Enter. Run these commands in that window.

```powershell
python --version
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install "./oscarkit-0.2.0.dev0-py3-none-any.whl[gui]"
.\.venv\Scripts\oscarkit-inspect.exe
```

### macOS or Linux

Run these commands in a terminal opened in the folder containing the file.

```sh
python3 --version
python3 -m venv .venv
.venv/bin/python -m pip install "./oscarkit-0.2.0.dev0-py3-none-any.whl[gui]"
.venv/bin/oscarkit-inspect
```

The first command shows your Python version. If it is older than 3.13 or
the command is unavailable, use a lab Python installation that meets that
version before continuing. The second command creates a private environment
for this application in the folder. To open the inspector next time, return
to the same folder and run just the last command.

## If you have an OscAr source checkout

From the checkout, run the following commands with `uv` installed.

```console
uv sync --no-default-groups --extra gui
uv run oscarkit-inspect
```

The opening window has **Open recording…** and **Open example…**. Choose
**Open example…** to start with a writable practice file. [Follow the walkthrough](getting-started.md)

The development build has been exercised on Windows. The macOS and Linux
instructions await a lab-machine trial.
