# af3_ensemble_all.sh

Runs all the analysis programs on an ensemble, one after the other, with one command.

[Tutorial](../tutorial.md) · [Configuration file](../configuration.md) · [All reference pages](../../README.md#documentation)

```
./af3_ensemble_all.sh models --start 30 --png             # hydrogens, then the five measurements
./af3_ensemble_all.sh models --start 30 --png --reduce    # and the reduction, its measurements and the comparison
./af3_ensemble_all.sh models --nohbonds                   # without ChimeraX
./af3_ensemble_all.sh models --results results_msa2       # instead of results_full
```

It is a bash script, for Linux and macOS. On Windows, run it in WSL. From another folder, give its path: `~/af3_ensemble_tools/af3_ensemble_all.sh models`.

**It does not sort the output of AlphaFold 3.** Do that first, with [`af3_ensemble_sort.py`](af3_ensemble_sort.md#using-the-result), and make `models` a link to the selected models.

## What it does

| Step | Program | Results |
|---|---|---|
| Hydrogens | `chimerax_addh_hbonds.py` | `models_H/`, beside `models/` |
| Hydrogen bonds | `af3_ensemble_hbonds.py` | `results_full/hbonds/` |
| Salt bridges, hydrophobic interactions | `af3_ensemble_contacts.py` | `results_full/contacts/` |
| Solvent exposure | `af3_ensemble_asa.py` | `results_full/asa/` |
| Backbone angles | `af3_ensemble_phipsi.py` | `results_full/phipsi/` |
| pLDDT | `af3_ensemble_plddt.py` | `results_full/plddt/` |

With `--reduce`, it goes on with

| Step | Program | Results |
|---|---|---|
| Reduction, with `--keep-interactions results_full` | `af3_ensemble_dedup.py` | `reduced/` |
| The same five measurements, on the kept models | as above | `results_reduced/` |
| Comparison of the full and reduced ensembles | as above, with `--compare`. The pLDDT has no comparison | `compare/` |

These are the commands and folders of the [tutorial](../tutorial.md). Each command is printed before it runs, so you can repeat one by itself.

**Before `--reduce`, choose the threshold.** The reduction uses 0.3 Å unless the configuration file has another `eps` in `[dedup]`. See [Choose a threshold](../tutorial.md#3-choose-a-threshold).

## Options

| Option | Purpose |
|---|---|
| `MODELS` | folder that holds the `.cif` models |
| `--reduce` | also reduce the ensemble, measure the reduced one, and compare the two |
| `--nohbonds` | leave out the hydrogens and the hydrogen bonds. ChimeraX is then not needed |
| `--hydrogens FOLDER` | the models with hydrogens are already in this folder: ChimeraX is not started. For hydrogens added by [another program](../methods.md#hydrogens) |
| `--results FOLDER` | folder of the results, instead of `results_full` |
| `--results-reduced FOLDER` | with `--reduce`, folder of the results of the reduced ensemble, instead of `results_reduced` |
| `--comparison FOLDER` | with `--reduce`, folder of the comparison, instead of `compare` |
| `-o FOLDER` | folder in which all these folders are written (default: the current one) |
| `--resume` | keep the results that are already there, and do only what is missing |
| `--overwrite` | replace the results that are already there. The hydrogens are kept: delete `models_H/` to add them again |
| `--dry-run` | only show the commands |
| `--start N`, `--offset N` | residue numbers, given to all the programs that read the models |
| `--exclude RANGES` | residues left out of the measurements, e.g. `A:194-211` for a tag. The pLDDT and the reduction do not have this option. The pLDDT program proposes which residues to give here |
| `--title TEXT` | title on top of every plot, in quotes |
| `--png`, `--svg`, `--pdf` | write the plots in this format. Without them, only the reduction has plots |
| `--nopng`, `--nosvg`, `--nopdf` | do not write this format, when the configuration file asks for it |
| `--threads N` | number of processes |
| `--config FILE`, `--noconfig` | use another [configuration file](../configuration.md) than `af3_ensemble.toml`, or none |

**Everything else goes in the configuration file**: cutoffs, `eps`, the core, the number of ChimeraX. Every program reads `af3_ensemble.toml` in the current folder. With this file, `./af3_ensemble_all.sh models --reduce` needs no other option:

```toml
[shared]
start = 30
title = "tLRAT"
png = true

[contacts]
salt-cutoff = 4.0

[dedup]
eps = 0.3
```

### Names of the folders

**The main folders.** `--results`, `--results-reduced`, `--comparison` and `-o` can also be in the configuration file, in the section `[all]`. The command line wins over it.

```toml
[all]
results = "results_msa1"
results-reduced = "results_msa1_reduced"
comparison = "compare_msa1"
```

They can be paths, which begin in the folder of `-o`, or in the current one without `-o`. With `--reduce`, none of them can be inside another. To keep several complete analyses apart, the simplest is one `-o` for each: `-o msa1`, `-o msa2`. The other programs have no fixed name for these folders: give them yours, for example `python af3_ensemble_query.py 47 results_msa1`.

**The folder of each program.** An `out` in the section of a program gives the name of its folder, instead of `hbonds`, `contacts`, `asa`, `phipsi` and `plddt`:

```toml
[hbonds]
out = "hbonds_out"

[dedup]
out = "dedup_out"
```

The hydrogen bonds then go in `results_full/hbonds_out/`, and with `--reduce` also in `results_reduced/hbonds_out/` and `compare/hbonds_out/`. The `out` of `[dedup]` is used instead of `reduced`. Only the last part of a path is used: `out = "results_full/hbonds"` is the same as `out = "hbonds"` here.

With `hbonds` in `[contacts]`, the program also says which salt bridges are hydrogen bonds. Whatever the folder written there, this script uses the hydrogen bonds that it has just measured, except with `--nohbonds`.

## Printed summary

What the programs print appears as they run. It is kept twice: each program writes its own part in the `run.log` of its folder, and `results_full/run.log` holds the whole run, with the date, the command, what ChimeraX did, the messages of what failed, and the summary. `--resume` adds to this file; any other run begins it again. `--dry-run` writes nothing.

The script ends with a list of the steps:

```
=== Summary (0 min 5 s)
  FAILED  hydrogens
  FAILED  full ensemble: hbonds, as there are no hydrogens
  done    full ensemble: contacts (1 s)
  done    full ensemble: asa (4 s)
  done    full ensemble: phipsi (0 s)
  done    full ensemble: plddt (1 s)
```

Here ChimeraX was not installed. The other measurements were made all the same. The reduction is not started when a measurement failed, because it uses them.

## When results are already there

The script stops before doing anything, and lists them. Then add

- `--resume` after an interruption or a failure, or to add `--reduce` to a run made without it. Finished steps are kept **as they are**, even if you have changed the options or the configuration file since.
- `--overwrite` after changing an option. Everything is done again, except the hydrogens.

With `--resume`, when a result was missing and is made again, the results of the reduced ensemble and the comparisons that depend on it are made again too. An existing `reduced/` is never replaced, and a note says so if it was made before some of the measurements.

**If you change an `out` after a run**, the script stops and lists the results that are there under the former name, because two results of the same kind in `results_full/` would stop the reduction and the query program. To keep them, rename their folders as shown, and add `--resume`.
