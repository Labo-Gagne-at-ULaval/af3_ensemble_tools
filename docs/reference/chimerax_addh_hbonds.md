# chimerax_addh_hbonds.py

Adds hydrogens to the models with UCSF ChimeraX, for [af3_ensemble_hbonds.py](af3_ensemble_hbonds.md).

[Method](../methods.md#hydrogens) · [Installing ChimeraX](../installation.md#chimerax-for-the-hydrogen-bonds) · [All reference pages](../../README.md#documentation)

```
python chimerax_addh_hbonds.py models                 # results in models_H/
python chimerax_addh_hbonds.py models other_folder    # results in other_folder/
python chimerax_addh_hbonds.py models --every 50      # one model in 50 only, to try it
```

Run it with `python`, not inside ChimeraX: it finds ChimeraX and starts it by itself, without a window. Several run at the same time.

## Arguments and options

| | Purpose |
|---|---|
| input | folder that holds the AlphaFold 3 `.cif` models |
| out | output folder (default: the name of the input folder followed by `_H`) |
| `--every N` | use one model in N only, in name order (default 1: all). The same command without it then does the others |
| `--jobs N` | how many ChimeraX run at the same time (default: one per core, 8 at most). Use fewer if the computer runs out of memory |
| `--chimerax PATH` | the ChimeraX program, when it is not found by itself. It can also be given once and for all in the environment variable `CHIMERAX` |
| `--log true\|false` | keep all that ChimeraX prints, in `chimerax.log` (default `true`) |
| `--config FILE`, `--noconfig` | use another [configuration file](../configuration.md) than `af3_ensemble.toml`, or none |

### Options of the addh command

These are given as they are to the [`addh`](https://www.cgl.ucsf.edu/chimerax/docs/user/commands/addh.html) command of ChimeraX. Without them, the defaults of ChimeraX are used.

| | In `addh` | Purpose |
|---|---|---|
| `--hbond true\|false` | `hbond` | consider hydrogen bonds to place the hydrogens, and not only clashes (default `true`). With `false`, hydrogens that can turn are not directed towards an acceptor, so fewer hydrogen bonds can be expected |
| `--in-isolation true\|false` | `inIsolation` | ignore the other open models (default `true`). It has no effect here, because each model is opened alone |
| `--metal-dist D` | `metalDist` | an O or N closer than this to a metal, in Å, can be left without a hydrogen that points to it (default 3.95). It has no effect on free ions, which this program deletes first. It matters only for a metal that is part of a ligand |
| `--template true\|false` | `template` | find the atom types of nonstandard residues, such as ligands, from their ideal coordinates in the PDB and not from those of the model (default `false`). It has no effect on standard amino acids |

They can also be in the [configuration file](../configuration.md), for example `hbond = false`.

The models of one folder are always made with the same settings. If the output folder holds models made with others, the program stops and shows both. Use another output folder, or delete the first one.

There is no `--start` or `--offset` here: the files keep their residue numbers, and the programs that read them renumber.

## Files

For each model `NAME.cif`:

| File | Content |
|---|---|
| `NAME_H.cif` | the model with hydrogens. The heavy atoms have not moved |
| `NAME_hbonds.txt` | hydrogen bonds found by ChimeraX, strict limits |
| `NAME_hbonds_relaxed.txt` | the same, relaxed by 0.4 Å and 20° |

For all the models:

| File | Content |
|---|---|
| `run.log` | the date, the folder, the command that you typed, how ChimeraX was started, its version, the exact commands that it ran, and the result. A run that resumes another adds to this file |
| `report.json` | the settings of the latest run, with the version of ChimeraX and the `addh` command |
| `chimerax.log` | all that ChimeraX printed, with the exact commands of every model. `--log false` leaves it out. A run that resumes another adds to this file |

The two lists of hydrogen bonds serve only to check the results, with `af3_ensemble_hbonds.py --check models_H`.

## Printed output

```
$ python chimerax_addh_hbonds.py models
1000 models, 0 already done in /data/tLRAT/models_H
Starting ChimeraX, 8 at the same time:
  /usr/bin/ChimeraX --nogui --exit --script '"/data/af3_ensemble_tools/chimerax_addh_hbonds.py"'
ChimeraX 1.11.1 ran these commands for tLRAT_0001.cif, and the same for each model:
  close
  open /data/tLRAT/models/tLRAT_0001.cif
  delete ions
  addh hbond true inIsolation true metalDist 3.95 template false
  hbonds intraRes false namingStyle simple log false relax false saveFile /data/tLRAT/models_H/tLRAT_0001_hbonds.txt
  hbonds intraRes false namingStyle simple log false relax true distSlop 0.4 angleSlop 20 saveFile /data/tLRAT/models_H/tLRAT_0001_hbonds_relaxed.txt
  save /data/tLRAT/models_H/tLRAT_0001_H_unfinished.cif format mmcif
1000/1000 models, 175 s
1000 models done in 175 s, in /data/tLRAT/models_H
```

This is an illustration: your folders, version and time will differ. The commands are those of the first model. Only the file names change for the others. You can type them in ChimeraX to see what they do. The `_H_unfinished.cif` file is renamed `_H.cif` once it is complete.

## Interrupted runs

Models that already have their three files are skipped, so the same command resumes an interrupted run. To do a model again, delete its files.

## Protonation of histidine

ChimeraX decides which nitrogen of each His carries the hydrogen, from its surroundings, and the choice can differ between models. To impose a protonation, prepare the models yourself in ChimeraX or in another program. A His with hydrogens on both nitrogens is then [counted as charged](af3_ensemble_contacts.md#protonated-histidines) in the salt bridges.
