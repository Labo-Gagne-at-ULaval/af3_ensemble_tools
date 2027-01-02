# Development notes

For Claude Code and for anyone who changes the code. The rules that always apply are in [CLAUDE.md](../CLAUDE.md). This page holds the details: read the section that the change needs.

- [Scientific choices](#scientific-choices): before changing what a program computes, selects or reports
- [How the code fits together](#how-the-code-fits-together): before changing a program
- [When you change something](#when-you-change-something): what else to update, before the commit
- [Checking a change](#checking-a-change): before the push
- [Documentation](#documentation): before writing in the README or in `docs/`

## Scientific choices

These were decided by the maintainer. Do not change a default without asking. Definitions and references are in [methods.md](methods.md).

- `af3_ensemble_sort.py`: it writes no residue number, and renumbering its copies would shift them twice, so it has no `--start` or `--offset`. No default cutoffs. A `ranking_score` below 0 (clash) is always discarded, and statistics leave out the models with `has_clash` = 1. The seed is always in the new names, because `seed_of` reads it there.
- Hydrogen bonds: Mills & Dean limits, relaxed by 0.4 Å and 20°. The frequency with the strict limits is always given beside.
- Bonds to hydrogen must have their nuclear length (N–H about 1.01 Å). The programs state this requirement and **do not correct the lengths**.
- Salt bridges: 4.0 Å. His counts only when the model has hydrogens on both of its ring nitrogens, or with `--his`.
- Hydrophobic interactions: 5.0 Å.
- pLDDT: `backbone` is N, CA, C; `sidechain` is all heavy atoms except N, CA, C, O (and OXT). Residues whose mean or median is below 50 are proposed for `--exclude`, and so is a single residue between two of them; in the sidechain proposal and plots, Gly takes the value of its backbone, but it stays empty in the table.
- Best and worst ranked models in `af3_ensemble_plddt.py`: 20% each (`--top-bottom`; 100 gives all the models as one group). The core is found on N, CA, C with all the models, chain by chain, by the method of `af3_ensemble_dedup.py --suggest rmsf`; `--core-cutoff` (0.5 Å) is the only parameter of the core.
- ASA: both raw and relative. A residue is exposed above 25% relative ASA.
- `af3_ensemble_dedup.py --contacts`, with ASA results: a side-chain contact is ignored when at least one of its residues is exposed in every model.
- Phi/psi coverage in `af3_ensemble_dedup.py`: limits of 5°, 10° and 20° (`COVERAGE`), with the same distance as `--phipsi` (the larger of the φ and ψ differences). `--phipsi-joint` asks for one kept model at all the measured residues at once; limits of 20°, 30° and 60° (`CHAIN`) in the summary.
- Adding models back keeps an interaction seen in even one model (minimum count 1), because a rare conformation can be the right one.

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
- `af3_ensemble_update_config.py`: writes the options in use of an older `af3_ensemble.toml` into the current example. It knows the options from `af3_ensemble_example.toml` only, and turns off those that are not there.
- `af3_ensemble_all.sh`: runs all the programs. Must work with bash 3.2 (macOS).
- `chimerax_addh_hbonds.py`: ChimeraX also runs this file, so it must not import the other files at the top.
- `gui/`: source of `af3_ensemble_query.html`, which **is generated and holds a copy of the scripts**. Never edit it by hand.

## When you change something

| Change | Also update |
|---|---|
| an option or an output of a program | its docstring and its page in `docs/reference/` |
| a new option | `af3_ensemble_example.toml`, or `ONE_RUN` in `af3_ensemble_config.py` if it only makes sense for a single run |
| a line of `af3_ensemble_example.toml` that is removed, or whose explanation or default changes | add the earlier line to `EARLIER` in `af3_ensemble_update_config.py` |
| the Documentation section of `README.md` (a new page, a new program, a description) | `docs/README.md`, which is a copy of it: [make it again](#documentation) |
| a definition or a cutoff | `docs/methods.md`, and the values in `docs/results.md` and `docs/tutorial.md` that depend on it |
| what the page shows or saves (`gui/`) | `docs/gui.md`, and its `docs/images/gui_*.png` |
| a new program that is run directly | `#!/usr/bin/env python3` as its first line, and `git add --chmod=+x program.py` (`git ls-files -s` then shows `100755`). The documentation keeps the form `python program.py`, which also works on Windows |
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
- `docs/README.md` is a copy of the Documentation section of `README.md`, with links that work from `docs/`. Keep the two the same: change `README.md`, never the copy, then run this from the main folder:

  ```
  awk '/^## /{p = /^## Documentation/} p' README.md | sed 's/^## /# /; s|](docs/|](|g' > docs/README.md
  ```

- Show example commands, files, plots and printed output, and explain them. The examples use the tLRAT ensemble with `--start 30`.
- Author: Stéphane M. Gagné, Université Laval, Québec, Canada. The credits are in the README. There is no paper yet, so cite only this repository.
