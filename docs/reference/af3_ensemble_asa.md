# af3_ensemble_asa.py

Gives the solvent accessible surface area (ASA) of each residue over an ensemble, raw (Å²) and relative (%), and compares two ensembles.

[Method](../methods.md#solvent-accessible-surface-area) · [How to read the results](../results.md#solvent-exposure) · [All reference pages](../../README.md#documentation)

```
python af3_ensemble_asa.py models/ -o results_full/asa --png
python af3_ensemble_asa.py models/ --only reduced/models -o results_reduced/asa
python af3_ensemble_asa.py --compare results_full/asa results_reduced/asa -o compare/asa
```

## Input

A folder, a glob or a list of single-model `.cif` or `.pdb` files, or one multi-model `.pdb`. All models must hold the same protein heavy atoms in the same order. Ligands and ions are ignored. Only heavy atoms are used, so hydrogens are not needed. All protein chains are taken together: a residue covered by another chain is buried.

## Options

| Option | Purpose |
|---|---|
| `-o FOLDER` | output folder (default `asa_out`) |
| `--overwrite` | replace the results of an earlier run in that folder. Without it, the program stops rather than erase them |
| `--only WHAT` | analyse only these models: a folder that holds models of the same names, such as `reduced/models`, or a text file with one name per line. A final `_H` in the names does not matter |
| `--compare A B` | instead of analysing models, compare two output folders of this program |
| `--names A B` | with `--compare`, what to call the two ensembles (default: the names of the folders) |
| `--exposed PERCENT` | relative ASA above which a residue is exposed (default 25) |
| `--exclude RANGES` | residues **removed before the calculation**, e.g. `A:194-211` for a tag. The surface that they cover then counts as exposed. Without it, a disordered tag covers other residues in each model where it lies on them |
| `--probe A` | radius of the probe (default 1.4 Å) |
| `--slices N` | slices per atom (default 20); more are slower and more exact |
| `--start N` | number given to residue 1 of the files, for the ranges that you type and for all output. `25` renumbers chain A only, `A:25,B:3` the chains named |
| `--offset N` | instead of `--start`: added to the residue numbers of all chains. `--start 25` does the same as `--offset 24` |
| `--png`, `--svg`, `--pdf` | write the plots in this format; several can be given. Without them there are no plots |
| `--nopng`, `--nosvg`, `--nopdf` | do not write this format, when the [configuration file](../configuration.md) asks for it |
| `--title TEXT` | title on top of every plot, in quotes |
| `--threads N` | number of processes (default: all cores, 8 at most; Linux only) |
| `--config FILE`, `--noconfig` | use another [configuration file](../configuration.md) than `af3_ensemble.toml`, or none |

## Printed summary

```
Total ASA: 12414 ± 410 A2 (mean ± SD)
Exposed residues (relative ASA above 25%): 101.4 ± 4.8 of 182 per model
95 residues are exposed in 90% of the models or more, 17 in 10-90%, 70 in fewer than 10%
Residues whose relative ASA varies most (%, mean ± SD, range):
  A:THR56     39.1 ± 26.0, 9-79
  A:ILE98     24.3 ± 18.3, 1-79
```

The 17 residues in between are exposed in some models and buried in others. The list that follows names those that vary most, with their lowest and highest values.

## Files

| File | Content |
|---|---|
| `asa.csv` | one line per residue |
| `asa_per_model.csv`, `rsa_per_model.csv` | raw and relative ASA; one line per model, one column per residue |
| `models.csv` | one line per model: its seed, total ASA and number of exposed residues |
| `compare_asa.csv` | with `--compare` |
| `run.log` | the date, the command and all that was printed |
| `report.json` | the settings, for other programs |

### Columns of `asa.csv`

| Column | Meaning |
|---|---|
| `asa_mean`, `asa_sd`, `asa_median`, `asa_min`, `asa_max` | raw ASA (Å²) over the models |
| `rsa_mean`, `rsa_sd`, `rsa_median`, `rsa_min`, `rsa_max` | relative ASA (%) over the models |
| `percent_exposed_rsa25` | percentage of models in which the residue is exposed. The name carries the limit used |
| `asa_backbone_mean`, `asa_sidechain_mean` | the two parts of the mean raw ASA |
| `max_asa` | the maximum used for the relative ASA |
| `chain_end` | `yes` for the first and last residues of a chain, whose relative ASA can exceed 100% |
| `plddt` | mean pLDDT of the residue |

## Plots

`asa_relative`, `asa_raw` and `asa_variable`; with `--compare`, `compare_asa`. [What they show](../results.md#solvent-exposure).

## Comparing

The two ensembles must have the same residues and numbering, and must have been analysed with the same settings. The program stops if they were not. When the two ensembles share no model, each difference also has a 95% interval, in columns that end in `_low95` and `_high95`.
