# af3_ensemble_query.py

Looks up what the four measuring programs found on one residue, a pair or a range, in one ensemble or compared between two. It can also split an ensemble in two groups, and write scripts for PyMOL or ChimeraX.

The same in a web browser, without commands: the [graphical interface](../gui.md).

[Examples in the tutorial](../tutorial.md#7-look-up-a-residue-or-a-pair) · [How to read the results](../results.md#one-residue-one-pair-one-split) · [All reference pages](../../README.md#documentation)

## What you ask

What you give decides what is shown, in any order:

| Command | Shows |
|---|---|
| `python af3_ensemble_query.py 76 results_full` | one residue: exposure, angles and all its interactions |
| `python af3_ensemble_query.py 76 96 results_full` | the interactions between two residues, with their distances |
| `python af3_ensemble_query.py 80-90 results_full` | several residues, one line each. Also `47,49,60-65` |
| `python af3_ensemble_query.py results_full` | what the folder holds, and the interactions that vary most |
| `python af3_ensemble_query.py 76 results_full results_reduced` | the same residue, compared between two ensembles; also with a pair or a range |
| `python af3_ensemble_query.py results_full results_reduced` | what differs most between two ensembles |

**A residue** is written `76`, `D76`, `ASP76` or `A:76`. Without a chain, it is the first chain that has this number.

**An ensemble** is one folder that holds the output folders of the four programs, whatever their names. Missing ones are reported, and the others are used. When they are not together, give them with commas and no space: `hb_full,ct_full,asa_full,pp_full`.

The models themselves are not read, so this is fast.

## Splitting an ensemble

`--split` separates the models of one ensemble in two groups, and compares them as if they were two ensembles:

| Option | Groups |
|---|---|
| `--split 76 96` | models with an interaction between residues 76 and 96, and those without. It is the salt bridge if there is one, else the hydrogen bonds, else the hydrophobic interaction |
| `--split 76 96 hbond` | the same, choosing the interaction: `salt`, `hbond`, `hydrophobic` or `any` |
| `--split 82 A` | residue 82 in region A of the Ramachandran plot, or not. Also `B`, `G` and `E` |
| `--split 76 exposed` | residue 76 exposed, or not |

```
python af3_ensemble_query.py results_full --split 76 96             # what else changes with this interaction
python af3_ensemble_query.py 82 results_full --split 76 96          # residue 82 in the two groups
python af3_ensemble_query.py results_full --split 76 96 --models    # which models are in each group
```

## Options

| Option | Purpose |
|---|---|
| `--split WHAT` | see above |
| `--models` | with `--split`: list the models of each group, and write them in two text files that `--only` of the other programs can read |
| `--csv` | also write what is shown as `.csv` |
| `--png`, `--svg`, `--pdf` | also draw it, on one page; several can be given |
| `--nopng`, `--nosvg`, `--nopdf` | do not write this format, when the [configuration file](../configuration.md) asks for it |
| `--title TEXT` | title on top of the page, in quotes |
| `--pymol MODELS` | write a [PyMOL](https://pymol.org) script; MODELS is the folder of the models. When the two ensembles are in two folders, give both with a comma and no space |
| `--chimerax MODELS` | the same for ChimeraX |
| `--change POINTS` | a change of this many points or more is marked by `*` (default 10) |
| `--min PERCENT` | on the page of one residue, leave out the interactions in fewer than this percentage of the models (default 1) |
| `--top N` | how many residues and interactions are listed when no residue is given (default 15) |
| `--names A B` | what to call the two ensembles, or the two groups of `--split` |
| `--start N`, `--offset N` | renumber the residues. **Not needed when the results were already renumbered** by the programs that made them |
| `-o FOLDER` | output folder of all files (default `query_out`) |
| `--overwrite` | replace the files of an earlier run that asked the same |
| `--config FILE`, `--noconfig` | use another [configuration file](../configuration.md) than `af3_ensemble.toml`, or none |

## Printed results

A range gives one line per residue:

```
  residue   rel. ASA %  exposed %  region  entropy  salt bridges  H-bonds  hydrophobic
  ALA 80    43.4 ± 3.3       99.6  A 100%     0.64          0.00     1.01         2.85
  LEU 81    60.4 ± 9.2       96.6  A 100%     0.73          0.00     1.04         2.03
  THR 82    22.2 ± 6.7        7.5   B 94%     0.66          0.00     2.01         0.00
```

The region is the most frequent one, with the percentage of models in it. The last three columns are the mean number of interactions per model.

A comparison gives both ensembles, or groups, and their difference:

```
                                          results_full (1000)  results_reduced (144)  difference
Salt bridges (4 A), % of models
  formed                                                 94.3                   60.4       -33.9 *
    distance when formed, A                       2.60 ± 0.04            2.57 ± 0.07       -0.03
    distance in all models, A                     3.41 ± 3.38            8.20 ± 7.27       +4.79
```

`*` marks a large change: 10 points or more, 30° for a mean angle, 0.5 for an entropy. When the two ensembles share no model, each difference has a 95% interval, and `*` also needs an interval that excludes 0.

## Files

Nothing is written unless you ask. The names say what was asked, for example `A76-A96_results_full_vs_results_reduced.png`.

## Scripts for PyMOL and ChimeraX

![PyMOL](../images/query_pymol.png)

The script shows one typical model of each ensemble or group, superposed on the residues that are alike in both. The residues asked for and their partners are drawn as sticks, and the interactions of that model as dashed lines: salt bridges in vermillion, hydrogen bonds in blue, hydrophobic interactions in green. The typical model is the one whose interactions and backbone regions are nearest to the average of its group.

Without a residue, the cartoon is coloured by how much each residue changes, from white (nothing) to vermillion (100 points).

```
python af3_ensemble_query.py 76 results_full --split 76 96 --pymol models/
pymol query_out/A76_results_full_split_A76-A96_salt.pml
```

The script holds the full path of the models. If you move them, write it again.

The PyMOL scripts have been run in PyMOL. **The ChimeraX ones have not been tested in ChimeraX yet.**
