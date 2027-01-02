# CLAUDE.md

Working rules for this repository, for Claude Code and for anyone who changes the code. What the programs do and compute is in [README.md](README.md) and [docs/](docs/): read the relevant page rather than guess, and do not copy its content here.

This file is public. Keep unpublished results, personal details and private paths out of it.

## Before a pull request

- **Do not open a pull request until the maintainer has confirmed that they reviewed or tested the change.** Push the branch, give the commands to test it, and wait for the answer.
- Say what was tested and what was not (for example "not run with a real ChimeraX").

## Rules for every program

- **Residue numbers:** every program that reads models has both `--start` and `--offset`, mutually exclusive, which behave as in `af3_ensemble_dedup.py`. They apply to the ranges that the user types and to all output. `af3_ensemble_sort.py` is the exception: it writes no residue number, and renumbering its copies would shift them twice.
- **Cutoffs stay with the results:** the cutoff used is in the column names, e.g. `n_models_4.0A`, `percent_4.0A`, `percent_exposed_rsa25`. Settings also go in `report.json`.
- **Plots:** only on request, with `--png`, `--svg` and `--pdf` (none given: no plot), and `--title`. 16:9 where it suits the plot. Always the colorblind-safe Okabe-Ito palette, whose constants (`BLUE`, `ORANGE`, ...) and `STYLE` are in `af3_ensemble_dedup.py`.
- **Molecular viewers:** PyMOL first. ChimeraX is an optional addition, never the only choice.
- **Easy to start:** a program is run as `python program.py models`, with no special command to remember. It never erases earlier results without `--overwrite`.

## Scientific choices

These were decided by the maintainer. Do not change a default without asking. Definitions and references are in [docs/methods.md](docs/methods.md).

- `af3_ensemble_sort.py`: no default cutoffs. A `ranking_score` below 0 (clash) is always discarded, and statistics leave out the models with `has_clash` = 1. The seed is always in the new names, because `seed_of` reads it there.
- Hydrogen bonds: Mills & Dean limits, relaxed by 0.4 Å and 20°. The frequency with the strict limits is always given beside.
- Bonds to hydrogen must have their nuclear length (N–H about 1.01 Å). The programs state this requirement and **do not correct the lengths**.
- Salt bridges: 4.0 Å. His counts only when the model has hydrogens on both of its ring nitrogens, or with `--his`.
- Hydrophobic interactions: 5.0 Å.
- pLDDT: `backbone` is N, CA, C; `sidechain` is all heavy atoms except N, CA, C, O (and OXT). Residues whose mean or median is below 50 are proposed for `--exclude`, and so is a single residue between two of them; in the sidechain proposal and plots, Gly takes the value of its backbone, but it stays empty in the table.
- Best and worst ranked models in `af3_ensemble_plddt.py`: 20% each (`--top-bottom`; 100 gives all the models as one group). The core is found on N, CA, C with all the models, chain by chain, by the method of `af3_ensemble_dedup.py --suggest rmsf`; `--core-cutoff` (0.5 Å) is the only parameter of the core.
- The spread given with a median is always MAD_scaled (MAD × 1.4826), never the unscaled MAD. SD is with n − 1.
- ASA: both raw and relative. A residue is exposed above 25% relative ASA.
- `af3_ensemble_dedup.py --contacts`, with ASA results: a side-chain contact is ignored when at least one of its residues is exposed in every model.
- Adding models back keeps an interaction seen in even one model (minimum count 1), because a rare conformation can be the right one.
- **Frequencies in an AlphaFold 3 ensemble are not thermodynamic populations.** Never word a result, a plot or the documentation as if they were.
- For a new measurement, use a published, widely used definition, and check the numbers against an established program before refining the code.

## How the code fits together

All the `.py` files stay in one folder and import each other:

- `af3_ensemble_dedup.py`: reduces an ensemble. It also holds what the others share: reading models (`Ensemble`), `Log`, `pmap`, the palette. Hence its name must not change.
- `af3_ensemble_sort.py`: ranks, renames and selects the models of an AlphaFold 3 job, before all the others.
- `af3_ensemble_hbonds.py`: hydrogen bonds, and the helpers shared by the measurement programs (`prepare`, `find_models`, `write_csv`, `Comparison`, `save_report`, ...).
- `af3_ensemble_contacts.py`, `af3_ensemble_asa.py`, `af3_ensemble_phipsi.py`: the other measurements. `af3_ensemble_asa.py` is a good model for a new one.
- `af3_ensemble_plddt.py`: pLDDT of the models and residues, and the residues proposed for `--exclude`. Also the backbone RMSF and pLDDT of the best and worst ranked models. It has no `--exclude` and no `--compare`, and the query program does not read it.
- `af3_ensemble_plots.py`: draws the plots from the `.csv` files that the measurement programs and the sort wrote.
- `af3_ensemble_query.py`: looks up and compares results.
- `af3_ensemble_config.py`: its `parse` replaces `p.parse_args`, and reads `af3_ensemble.toml`.
- `af3_ensemble_all.sh`: runs all the programs. Must work with bash 3.2 (macOS).
- `chimerax_addh_hbonds.py`: ChimeraX also runs this file, so it must not import the other files at the top.
- `gui/`: source of `af3_ensemble_query.html`, which **is generated and holds a copy of the scripts**. Never edit it by hand.

Python 3.9 or later, with numpy, scipy and matplotlib only (and tomli before Python 3.11). Ask before adding a dependency. Parallel work uses `fork`, on Linux only; elsewhere the programs must give the same results on one core.

## When you change something

| Change | Also update |
|---|---|
| an option or an output of a program | its docstring and its page in `docs/reference/` |
| a new option | `af3_ensemble_example.toml`, or `ONE_RUN` in `af3_ensemble_config.py` if it only makes sense for a single run |
| a definition or a cutoff | `docs/methods.md`, and the values in `docs/results.md` and `docs/tutorial.md` that depend on it |
| what the page shows or saves (`gui/`) | `docs/gui.md`, and its `docs/images/gui_*.png` |
| a new plot | `PLOTS` in `af3_ensemble_plots.py`, `docs/results.md`, and its picture in `docs/images/` |
| a new output folder, or an option that several programs share | `af3_ensemble_all.sh` and `docs/reference/af3_ensemble_all.md` |
| `config`, `dedup`, `plots`, `hbonds`, `phipsi` or `query`, or anything in `gui/` | run `python gui/build.py` and commit the new `af3_ensemble_query.html` |

## Checking a change

There is no automatic test suite. Try the programs on a few models (20 are enough for most changes), in a folder outside the repository:

```
python gui/build.py --check                      # is the .html up to date?
/path/to/af3_ensemble_all.sh models --png --reduce --hydrogens models_H    # everything, without starting ChimeraX
/path/to/af3_ensemble_all.sh models --png --nohbonds                       # when there are no hydrogens
```

Look at the plots that changed, not only at the exit status. Compare the `.csv` files with those made before the change: a value that should not move must be identical.

`.cif` and `.pdb` files, results and `af3_ensemble.toml` are in `.gitignore`. Do not commit models.

## Documentation

- For a structural biologist who can use a terminal but does not know the programs. Plain words, short sentences.
- The README stays short: an overview, a few figures, and links. Details go in `docs/`.
- Show example commands, files, plots and printed output, and explain them. The examples use the tLRAT ensemble with `--start 30`.
- Author: Stéphane M. Gagné, Université Laval, Québec, Canada. The credits are in the README. There is no paper yet, so cite only this repository.
