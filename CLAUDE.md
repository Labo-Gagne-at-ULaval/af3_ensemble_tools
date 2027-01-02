# CLAUDE.md

Rules for this repository, for Claude Code and for anyone who changes the code. They always apply. This file is read at every step, so keep it short: details go in [docs/development.md](docs/development.md).

This file is public. Keep unpublished results, personal details and private paths out of it.

## Read only what the task needs

- **Before changing a program, a plot, `gui/` or the documentation:** the sections of [docs/development.md](docs/development.md) that apply. They give the scientific choices, the role of each file, what else to update, and how to check the change.
- What a program does: its page in `docs/reference/`. Definitions and cutoffs: [docs/methods.md](docs/methods.md). Read the page rather than guess.

## Before a pull request

- **Do not open a pull request until the maintainer has confirmed that they reviewed or tested the change.** Push the branch, give the commands to test it, and wait for the answer.
- Say what was tested and what was not (for example "not run with a real ChimeraX").

## Rules for every program

- **Residue numbers:** every program that reads models has both `--start` and `--offset`, mutually exclusive, which behave as in `af3_ensemble_dedup.py`. They apply to the ranges that the user types and to all output. Only `af3_ensemble_sort.py` has neither.
- **Cutoffs stay with the results:** in the column names (`n_models_4.0A`, `percent_exposed_rsa25`), and in `report.json` with the other settings.
- **Plots:** only on request, with `--png`, `--svg` and `--pdf` (none given: no plot), and `--title`. 16:9 where it suits the plot. Always the colorblind-safe Okabe-Ito palette, whose constants (`BLUE`, `ORANGE`, ...) and `STYLE` are in `af3_ensemble_dedup.py`.
- **Molecular viewers:** PyMOL first. ChimeraX is an optional addition, never the only choice.
- **Easy to start:** a program is run as `python program.py models`, with no special command to remember. It never erases earlier results without `--overwrite`.
- **Executable:** a Python program meant to be run directly starts with `#!/usr/bin/env python3` and is committed executable (`git add --chmod=+x program.py`). A module that is only imported has neither.
- **Dependencies:** Python 3.9 or later, with numpy, scipy and matplotlib only (and tomli before Python 3.11). Ask before adding one. Parallel work uses `fork`, on Linux only; elsewhere the programs must give the same results on one core.
- **`af3_ensemble_query.html` is generated** and holds a copy of the scripts. Never edit it by hand: run `python gui/build.py`.

## Science

- The maintainer decided the definitions, cutoffs and defaults. Do not change one without asking.
- **Frequencies in an AlphaFold 3 ensemble are not thermodynamic populations.** Never word a result, a plot or the documentation as if they were.
- The spread given with a median is always MAD_scaled (MAD × 1.4826), never the unscaled MAD. SD is with n − 1.
- For a new measurement, use a published, widely used definition, and check the numbers against an established program before refining the code.

Do not commit models (`.cif`, `.pdb`), results or `af3_ensemble.toml`.
