# af3_ensemble_contacts.py

Lists the salt bridges and hydrophobic interactions of an ensemble, with the percentage of models that have each one, and compares two ensembles.

Method: [salt bridges](../methods.md#salt-bridges), [hydrophobic interactions](../methods.md#hydrophobic-interactions) · How to read the results: [salt bridges](../results.md#salt-bridges), [hydrophobic interactions](../results.md#hydrophobic-interactions) · [All reference pages](../../README.md#documentation)

```
python af3_ensemble_contacts.py models/ -o results_full/contacts --png
python af3_ensemble_contacts.py models/ --only reduced/models -o results_reduced/contacts
python af3_ensemble_contacts.py --compare results_full/contacts results_reduced/contacts -o compare/contacts
```

## Input

A folder, a glob or a list of single-model `.cif` or `.pdb` files, or one multi-model `.pdb`. All models must hold the same protein heavy atoms in the same order. Ligands and ions are ignored. Distances are between heavy atoms, so hydrogens are not needed.

### Protonated histidines

Without hydrogens, His never forms a salt bridge, because its charge is not known. If you give models **with hydrogens**, each His that carries one on both ND1 and NE2 is counted as charged, in the models where this is so. The program says which:

```
Protonated His (hydrogens on both ND1 and NE2), counted as charged: 72 in 10 models
```

or `none`. When a folder holds each model with and without hydrogens, those without are used, so put the protonated ones in a folder of their own.

## Options

| Option | Purpose |
|---|---|
| `-o FOLDER` | output folder (default `contacts_out`) |
| `--overwrite` | replace the results of an earlier run in that folder. Without it, the program stops rather than erase them |
| `--only WHAT` | analyse only these models: a folder that holds models of the same names, such as `reduced/models`, or a text file with one name per line. A final `_H` in the names does not matter |
| `--compare A B` | instead of analysing models, compare two output folders of this program |
| `--names A B` | with `--compare`, what to call the two ensembles (default: the names of the folders) |
| `--salt-cutoff A` | longest N···O distance of a salt bridge (default 4.0 Å) |
| `--his` | count every His as charged, whatever its hydrogens |
| `--hydrophobic-cutoff A` | longest distance between side-chain C or S atoms of a hydrophobic interaction (default 5.0 Å) |
| `--separation N` | for hydrophobic interactions, the residues must be at least N apart in the sequence (default 2, which leaves out neighbours) |
| `--hbonds FOLDER` | results of `af3_ensemble_hbonds.py` for the same models: adds how often each salt bridge is also a hydrogen bond |
| `--exclude RANGES` | residues left out, e.g. `A:194-211` for a tag |
| `--start N` | number given to residue 1 of the files, for the ranges that you type and for all output. `25` renumbers chain A only, `A:25,B:3` the chains named |
| `--offset N` | instead of `--start`: added to the residue numbers of all chains. `--start 25` does the same as `--offset 24` |
| `--png`, `--svg`, `--pdf` | write the plots in this format; several can be given. Without them there are no plots |
| `--nopng`, `--nosvg`, `--nopdf` | do not write this format, when the [configuration file](../configuration.md) asks for it |
| `--title TEXT` | title on top of every plot, in quotes |
| `--threads N` | number of processes (default: all cores, 8 at most; Linux only) |
| `--config FILE`, `--noconfig` | use another [configuration file](../configuration.md) than `af3_ensemble.toml`, or none |

## Printed summary

```
Salt bridges, 4 A: 9.4 ± 0.9 per model (mean ± SD); 15.4 at 6 A
22 different ones: 6 in 90% of the models or more, 6 in 10-90%, 10 in fewer than 10%

Hydrophobic interactions, 5 A: 106.3 ± 3.9 per model (mean ± SD); 55.9 at 4 A
174 different ones: 97 in 90% of the models or more, 22 in 10-90%, 55 in fewer than 10%
```

A typical model has 9 salt bridges. The number at the second cutoff shows how much depends on the choice. The second line counts the different bridges over the whole ensemble, and sorts them by how often they are formed.

## Files

| File | Content |
|---|---|
| `salt_bridges.csv`, `hydrophobic.csv` | one line per pair of residues |
| `salt_bridges_per_model.csv`, `hydrophobic_per_model.csv` | every interaction of every model, with its two closest atoms |
| `salt_bridges_distances_per_model.csv` | distance between the charged groups in all models, bridge or not; one line per model, one column per bridge |
| `models.csv` | one line per model: its seed and its numbers of interactions |
| `compare_salt_bridges.csv`, `compare_hydrophobic.csv` | with `--compare` |
| `run.log` | the date, the command and all that was printed |
| `report.json` | the settings, for other programs |

### Columns of `salt_bridges.csv` and `hydrophobic.csv`

| Column | Meaning |
|---|---|
| `acid_...` and `base_...`, or `..._1` and `..._2` | chain, number and name of the two residues |
| `separation` | number of residues between them along the sequence |
| `n_models_4.0A`, `n_models_5.0A` | number of models that have the interaction. The name carries the cutoff used |
| `percent_4.0A`, `percent_5.0A` | percentage of models that have it, at the cutoff used |
| `percent_6.0A` (salt bridges), `percent_4.0A` (hydrophobic) | the same at the second cutoff |
| `distance_...` | shortest distance (Å): mean, SD, minimum and maximum over the models that have the interaction |
| `closest_atoms` | salt bridges: the closest N and O, the most frequent pair first |
| `percent_with_hbond` | with `--hbonds`: percentage of models in which it is also a hydrogen bond |
| `atom_pairs_mean` | hydrophobic: mean number of pairs of atoms within the cutoff, i.e. the size of the contact |
| `lowest_plddt` | mean pLDDT of the less confident of the two residues |

## Plots

`salt_bridges_arcs`, `salt_bridges_distances`, `salt_bridges_combinations`, `hydrophobic_network`, `hydrophobic_map` and `hydrophobic_fingerprint`; with `--compare`, `compare_salt_bridges` and `compare_hydrophobic`. [What they show](../results.md#salt-bridges).

## Comparing

The two ensembles must have the same residues and numbering, and must have been analysed with the same settings. The program stops if they were not. When the two ensembles share no model, each difference also has a 95% interval, in columns that end in `_low95` and `_high95`. If protonated His are counted in one ensemble and the other was analysed without hydrogens, the program warns you, as the comparison of these bridges is then meaningless.
