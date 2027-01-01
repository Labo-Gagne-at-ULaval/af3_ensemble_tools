# af3_ensemble_phipsi.py

Gives the φ and ψ angles of each residue over an ensemble, with their mean, spread, entropy and region of the Ramachandran plot, and compares two ensembles.

[Method](../methods.md#backbone-angles) · [How to read the results](../results.md#backbone-angles) · [All reference pages](../../README.md#documentation)

```
python af3_ensemble_phipsi.py models/ -o results_full/phipsi --png
python af3_ensemble_phipsi.py models/ --only reduced/models -o results_reduced/phipsi
python af3_ensemble_phipsi.py --compare results_full/phipsi results_reduced/phipsi -o compare/phipsi
```

## Input

A folder, a glob or a list of single-model `.cif` or `.pdb` files, or one multi-model `.pdb`. All models must hold the same protein heavy atoms in the same order. Ligands and ions are ignored. Hydrogens are not needed.

## Options

| Option | Purpose |
|---|---|
| `-o FOLDER` | output folder (default `phipsi_out`) |
| `--overwrite` | replace the results of an earlier run in that folder. Without it, the program stops rather than erase them |
| `--only WHAT` | analyse only these models: a folder that holds models of the same names, such as `reduced/models`, or a text file with one name per line. A final `_H` in the names does not matter |
| `--compare A B` | instead of analysing models, compare two output folders of this program |
| `--names A B` | with `--compare`, what to call the two ensembles (default: the names of the folders) |
| `--entropy-bin DEG` | width of the bins of the entropy (default 15°); 360 must be a multiple of it |
| `--exclude RANGES` | residues left out of the results, e.g. `A:194-211` for a tag |
| `--start N` | number given to residue 1 of the files, for the ranges that you type and for all output. `25` renumbers chain A only, `A:25,B:3` the chains named |
| `--offset N` | instead of `--start`: added to the residue numbers of all chains. `--start 25` does the same as `--offset 24` |
| `--png`, `--svg`, `--pdf` | write the plots in this format; several can be given. Without them there are no plots |
| `--nopng`, `--nosvg`, `--nopdf` | do not write this format, when the [configuration file](../configuration.md) asks for it |
| `--title TEXT` | title on top of every plot, in quotes |
| `--threads N` | number of processes (default: all cores, 8 at most; Linux only) |
| `--config FILE`, `--noconfig` | use another [configuration file](../configuration.md) than `af3_ensemble.toml`, or none |

## Printed summary

```
Residues per model in each region: A 81.8, B 86.0, G 10.2, E 2.0
2 of 180 residues have less than 90% of the models in one region: A:56-57
Residues whose angles vary most (circular mean ± SD, entropy of phi and psi together, % of the models in A/B/G/E):
  A:HIS57    phi   69 ± 76   psi    1 ± 9     1.79  30/0/70/0
  A:THR56    phi    6 ± 55   psi   42 ± 64    1.86  24/19/52/4
```

Only residues 56 and 57 have several conformations in a large part of the models. For Thr56, 24% of the models are in region A, 19% in B, 52% in G and 4% in E. Its mean φ of 6° describes none of them, which is why the regions are given.

## Files

| File | Content |
|---|---|
| `phipsi.csv` | one line per residue |
| `phi_per_model.csv`, `psi_per_model.csv` | each angle; one line per model, one column per residue |
| `models.csv` | one line per model: its seed and its number of residues in each region |
| `compare_phipsi.csv` | with `--compare` |
| `run.log` | the date, the command and all that was printed |
| `report.json` | the settings, for other programs |

### Columns of `phipsi.csv`

| Column | Meaning |
|---|---|
| `phi_mean`, `phi_sd`, `psi_mean`, `psi_sd` | circular mean and SD (°). The SD can exceed 180° when the angles are spread all around |
| `phi_range`, `psi_range` | the smallest arc that holds all models (°) |
| `phi_entropy_15deg`, `psi_entropy_15deg`, `phipsi_entropy_15deg` | entropy of φ, of ψ and of the two together. The names carry the width of the bins |
| `main_region` | the most frequent region |
| `percent_A`, `percent_B`, `percent_G`, `percent_E` | percentage of models in each region |
| `percent_cis` | percentage of models in which the peptide bond before the residue is cis |
| `plddt` | mean pLDDT of the residue |

φ does not exist for the first residue of a chain, nor ψ for the last, so these cells are empty.

In `compare_phipsi.csv`, `phi_shift` and `psi_shift` are the change of the mean, the shorter way round, and `region_change` is the percentage of models that would have to change region for the two ensembles to agree.

## Plots

`phipsi_entropy`, `ramachandran`, `ramachandran_variable`, `phipsi_map` and `phipsi_regions`; with `--compare`, `compare_phipsi` and `compare_ramachandran`. [What they show](../results.md#backbone-angles).

## Comparing

The two ensembles must have the same residues and numbering, and must have been analysed with the same settings. The program stops if they were not. When the two ensembles share no model, each shift of a mean angle also has a 95% interval. None is given for the entropy, which resampling itself would lower.
