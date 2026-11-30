# CSHORE-GUI

A Jupyter Notebook graphical user interface for **CSHORE-VEG**, the CSHORE cross-shore model with vegetation. The GUI lets you set up a model run, generate the CSHORE input file, run the model, plot and save the results, and evaluate vegetation breakage, all without editing input files by hand.

## Repository contents

| Item | Description |
|---|---|
| `CSHORE_GUI.ipynb` | The notebook that launches the GUI. Open this file to start. |
| `CSHOREUI.py` | GUI layout and button actions. |
| `generate_input_file.py` | Writes the CSHORE-VEG input file (`infile`) and runs the model for breakage evaluation. |
| `BreakageEvaluation.py`, `BendingStress_ANNModel.py` | Vegetation breakage evaluation (random sampling and the trained neural-network bending-stress model). |
| `CMTB_predata/` | Readers for the CSHORE-VEG output files. |
| `Auxiliary/` | Figures and the trained neural-network parameters used by the GUI. |
| `cshore_exe/` | Compiled CSHORE-VEG executables. |
| `Test0_…/`, `Test1_TSLee_Evaluation/` | Example cases. |
| `CSHORE_manual.pdf` | CSHORE user manual. |
| `cshoreveg_environment.yml` | Conda environment with all required Python packages. |

## Installation

You need [Anaconda](https://www.anaconda.com/download) or [Miniconda](https://docs.anaconda.com/miniconda/). The same steps work on Windows, macOS and Linux.

1. Download this repository: click the green **Code** button, choose **Download ZIP**, and unzip it.
2. Open **Anaconda Prompt** (Windows) or **Terminal** (macOS/Linux). On Windows, do not run it as administrator.
3. Go to the unzipped folder, for example:
   ```
   cd path/to/CSHORE-GUI
   ```
4. Create the environment (only needed once):
   ```
   conda env create -f cshoreveg_environment.yml
   ```

## Running the GUI

1. Open Anaconda Prompt or Terminal and activate the environment:
   ```
   conda activate cshoreveg
   ```
2. Go to the repository folder and start Jupyter:
   ```
   cd path/to/CSHORE-GUI
   jupyter notebook
   ```
3. In the browser window that opens, click `CSHORE_GUI.ipynb` and run both cells (**Run → Run All Cells**).

## CSHORE-VEG executable

The GUI runs a compiled CSHORE-VEG executable, which must match your operating system.

- **macOS:** use the executable in `cshore_exe/executables_MacOS`.
- **Windows:** download `cshore_veg_release.exe` from the [Releases](../../releases) page, or compile it yourself as described below.

### Compiling on Windows

If the executable fails with *"The application was unable to start correctly (0xc000007b)"*, recompile it as a self-contained (static) executable:

1. Install [MSYS2](https://www.msys2.org) using the **x86_64** installer.
2. Open **MSYS2 UCRT64** from the Start menu. The prompt should show "UCRT64" in purple.
3. Install the Fortran compiler:
   ```
   pacman -S mingw-w64-ucrt-x86_64-gcc-fortran
   ```
4. Go to the folder with the CSHORE-VEG Fortran source code (for example, `C:\Users\you\cshore_src` becomes `cd /c/Users/you/cshore_src`) and compile with the `-static` option:
   ```
   gfortran -O2 -static -o cshore_veg_release.exe <source files>
   ```
5. Check that the executable is self-contained:
   ```
   objdump -p cshore_veg_release.exe | grep "DLL Name"
   ```
   The list should show only Windows system files (such as `KERNEL32.dll`) and nothing starting with `libgfortran` or `libgcc`.

## Troubleshooting

| Problem | Solution |
|---|---|
| "Javascript Error: IPython is not defined", "Error displaying widget: model not found", or an error when uploading a file | You are using an older version of the GUI files. Download the latest version of this repository. |
| Widgets or plots do not appear | Close Jupyter completely (press Ctrl+C in the window running it), start it again, and refresh the browser page (Ctrl+Shift+R on Windows, Cmd+Shift+R on macOS). |
| `PermissionError` mentioning `notebook_cookie_secret` when starting Jupyter | You are using the old environment. Create the new one from `cshoreveg_environment.yml` (see Installation). |
| Executable error 0xc000007b on Windows | See [Compiling on Windows](#compiling-on-windows). |

## Version history

**v2.0 (November 2026)**: Updated for current Python software (Jupyter Notebook 7, ipywidgets 8, NumPy 2, pandas 2 and later).
- File uploads work with ipywidgets 7 and 8.
- Interactive plots now use ipympl; the classic-notebook JavaScript has been removed.
- Spatial plots no longer overlap when updated.
- Output files are read correctly with NumPy 2.
- Saving data at a gage location works with pandas 2 and later.
- New conda environment file, `cshoreveg_environment.yml`.

**v1.0 (2023)**: Initial release.

## Contact

Questions and bug reports: please open an issue on the [Issues](../../issues) page.
