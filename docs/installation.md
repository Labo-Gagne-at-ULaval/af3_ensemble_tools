# Installation

You need a terminal, Python 3.9 or later, and, for hydrogen bonds only, UCSF ChimeraX.

## The programs

```
git clone https://github.com/Labo-Gagne-at-ULaval/af3_ensemble_tools.git
cd af3_ensemble_tools
pip install -r requirements.txt
```

This installs numpy, scipy (1.9 or later) and matplotlib (3.5 or later), and, for Python 3.9 and 3.10, tomli, which reads the [configuration file](configuration.md). Check that it works:

```
python af3_ensemble_dedup.py --help
```

If `pip` refuses because the Python is managed by the system, make an environment for these programs, and activate it in each new terminal:

```
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

The programs use each other, so **keep all the `.py` files in the same folder**. You can call them from anywhere by giving that folder:

```
python ~/af3_ensemble_tools/af3_ensemble_asa.py models/
```

On Linux and macOS, you can also start them by their name alone, from any folder. Add the folder of the programs to your `PATH`, with this line at the end of `~/.bashrc` (or `~/.zshrc` on macOS), then open a new terminal:

```
export PATH="$HOME/af3_ensemble_tools:$PATH"
```

`python` and the path are then no longer needed:

```
af3_ensemble_asa.py models/
```

The programs run with the `python3` of the terminal, so activate your environment first if you made one. This documentation always writes `python program.py`, which works on every system.

To update them later, run `git pull` in that folder.

Several cores are used on Linux only. On macOS and Windows the programs run on a single core, with the same results. The exception is `chimerax_addh_hbonds.py`, which starts several ChimeraX on any system.

## ChimeraX, for the hydrogen bonds

AlphaFold 3 writes no hydrogens, and the hydrogen bond program needs them. [Download UCSF ChimeraX](https://www.cgl.ucsf.edu/chimerax/download.html) and install it as usual. `chimerax_addh_hbonds.py` finds it in the usual places. If it does not, give its path once and for all:

```
export CHIMERAX=/path/to/ChimeraX
```

Another program can add the hydrogens, with one condition on the bond lengths: see [Hydrogens](methods.md#hydrogens).

## PyMOL, to look at the results

`af3_ensemble_query.py` can write a script for [PyMOL](https://pymol.org) or for ChimeraX. Neither is needed for anything else.

---

Next: the [tutorial](tutorial.md).
