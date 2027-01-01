# chimerax_addh_hbonds.py

Adds hydrogens to the models with UCSF ChimeraX, for [af3_ensemble_hbonds.py](af3_ensemble_hbonds.md).

[Method](../methods.md#hydrogens) · [Installing ChimeraX](../installation.md#chimerax-for-the-hydrogen-bonds) · [All reference pages](../../README.md#documentation)

```
python chimerax_addh_hbonds.py models                 # results in models_H/
python chimerax_addh_hbonds.py models other_folder    # results in other_folder/
python chimerax_addh_hbonds.py models test_H 50       # one model in 50 only, to try it
```

Run it with `python`, not inside ChimeraX: it finds ChimeraX and starts it by itself, without a window. Several run at the same time.

## Arguments and options

| | Purpose |
|---|---|
| input | folder that holds the AlphaFold 3 `.cif` models |
| out | output folder (default: the name of the input folder followed by `_H`) |
| every | use one model in this many, in name order (default 1: all) |
| `--jobs N` | how many ChimeraX run at the same time (default: one per core, 8 at most). Use fewer if the computer runs out of memory |
| `--chimerax PATH` | the ChimeraX program, when it is not found by itself. It can also be given once and for all in the environment variable `CHIMERAX` |
| `--config FILE`, `--noconfig` | use another [configuration file](../configuration.md) than `af3_ensemble.toml`, or none |

There is no `--start` or `--offset` here: the files keep their residue numbers, and the programs that read them renumber.

## Files

For each model `NAME.cif`:

| File | Content |
|---|---|
| `NAME_H.cif` | the model with hydrogens. The heavy atoms have not moved |
| `NAME_hbonds.txt` | hydrogen bonds found by ChimeraX, strict limits |
| `NAME_hbonds_relaxed.txt` | the same, relaxed by 0.4 Å and 20° |

The two lists serve only to check the results, with `af3_ensemble_hbonds.py --check models_H`.

## Interrupted runs

Models that already have their three files are skipped, so the same command resumes an interrupted run. To do a model again, delete its files.

## Protonation of histidine

ChimeraX decides which nitrogen of each His carries the hydrogen, from its surroundings, and the choice can differ between models. To impose a protonation, prepare the models yourself in ChimeraX or in another program. A His with hydrogens on both nitrogens is then [counted as charged](af3_ensemble_contacts.md#protonated-histidines) in the salt bridges.
