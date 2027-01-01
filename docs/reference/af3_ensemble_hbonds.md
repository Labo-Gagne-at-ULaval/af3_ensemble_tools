# af3_ensemble_hbonds.py

Lists the hydrogen bonds of an ensemble, with the percentage of models that have each one, and compares two ensembles.

[Method](../methods.md#hydrogen-bonds) · [How to read the results](../results.md#hydrogen-bonds) · [All reference pages](../../README.md#documentation)

```
python af3_ensemble_hbonds.py models_H/ -o results_full/hbonds --png
python af3_ensemble_hbonds.py models_H/ --only reduced/models -o results_reduced/hbonds
python af3_ensemble_hbonds.py --compare results_full/hbonds results_reduced/hbonds -o compare/hbonds
```

## Input

A folder, a glob or a list of single-model `.cif` or `.pdb` files, or one multi-model `.pdb`. All models must hold the same protein heavy atoms in the same order. Ligands and ions are ignored.

**The models must have hydrogens**, with bonds of nuclear length: see [Hydrogens](../methods.md#hydrogens) and [chimerax_addh_hbonds.py](chimerax_addh_hbonds.md). In a folder that also holds models without hydrogens, only the files whose name ends in `_H` are read.

## Options

| Option | Purpose |
|---|---|
| `-o FOLDER` | output folder (default `hbonds_out`) |
| `--overwrite` | replace the results of an earlier run in that folder. Without it, the program stops rather than erase them |
| `--only WHAT` | analyse only these models: a folder that holds models of the same names, such as `reduced/models`, or a text file with one name per line. A final `_H` in the names does not matter |
| `--compare A B` | instead of analysing models, compare two output folders of this program |
| `--names A B` | with `--compare`, what to call the two ensembles (default: the names of the folders) |
| `--definition NAME` | which limits decide that there is a bond: `relaxed` (default), `strict` or `baker-hubbard` |
| `--dist-tol A` | added to the distance limits by the relaxed definition (default 0.4 Å) |
| `--angle-tol DEG` | by which it widens the angle limits (default 20°) |
| `--separate` | do not take equivalent atoms together, such as OD1 and OD2 of Asp |
| `--exclude RANGES` | residues whose bonds are left out, e.g. `A:194-211` for a tag |
| `--distance ATOM ATOM` | also give the distance between two heavy atoms in all models, bonded or not, e.g. `--distance A:161:SG A:60:ND1`. Can be repeated |
| `--check FOLDER` | also compare the bonds with the lists that `chimerax_addh_hbonds.py` saved in this folder |
| `--start N` | number given to residue 1 of the files, for the ranges that you type and for all output. `25` renumbers chain A only, `A:25,B:3` the chains named |
| `--offset N` | instead of `--start`: added to the residue numbers of all chains. `--start 25` does the same as `--offset 24` |
| `--png`, `--svg`, `--pdf` | write the plots in this format; several can be given. Without them there are no plots |
| `--nopng`, `--nosvg`, `--nopdf` | do not write this format, when the [configuration file](../configuration.md) asks for it |
| `--title TEXT` | title on top of every plot, in quotes |
| `--threads N` | number of processes (default: all cores, 8 at most; Linux only) |
| `--config FILE`, `--noconfig` | use another [configuration file](../configuration.md) than `af3_ensemble.toml`, or none |

## Files

| File | Content |
|---|---|
| `hbonds.csv` | one line per bond |
| `hbonds_residues.csv` | one line per pair of residues, whatever the atoms and the direction |
| `hbonds_per_model.csv` | every bond of every model |
| `models.csv` | one line per model: its seed, and its number of bonds by each definition |
| `distances.csv`, `distances_per_model.csv` | with `--distance` |
| `compare_hbonds.csv`, `compare_residues.csv` | with `--compare` |
| `run.log` | the date, the command and all that was printed |
| `report.json` | the settings, for other programs |

### Columns of `hbonds.csv`

| Column | Meaning |
|---|---|
| `donor_chain`, `donor_number`, `donor_residue`, `donor_atom` | the donor. `NH*` is NH1 or NH2 of Arg |
| `acceptor_chain`, `acceptor_number`, `acceptor_residue`, `acceptor_atom` | the acceptor. `OD*` and `OE*` are either O of Asp or Glu, `O*` either O of the C-terminus |
| `type` | backbone or side chain, for the donor then the acceptor |
| `donor_class` | `fixed`: the position of the hydrogen follows from the heavy atoms; `rotatable` or `his`: it was a choice of the program that added it |
| `sulphur_estimate` | `yes` for bonds of Cys S–H, whose limits are an estimate |
| `separation` | number of residues between the two along the sequence |
| `n_models` | number of models that have the bond, by the chosen definition |
| `percent_relaxed`, `percent_strict`, `percent_baker_hubbard` | percentage of models that have it, by each definition |
| `DA_distance_...` | donor–acceptor distance (Å): mean, SD, minimum and maximum over the models that have the bond |
| `HA_distance_...` | hydrogen–acceptor distance (Å), the same |
| `DHA_angle_...` | angle donor–hydrogen···acceptor (°), the same |
| `lowest_plddt` | mean pLDDT of the less confident of the two residues |

In `hbonds_per_model.csv`, the columns `relaxed`, `strict` and `baker-hubbard` are 1 or 0. Bonds that meet any of the three definitions are listed, so filter on the one you want.

## Plots

`hbonds_map`, `hbonds_amides`, `hbonds_variable` and `hbonds_fingerprint`; with `--compare`, `compare_hbonds` and `compare_residues`. [What they show](../results.md#hydrogen-bonds).

## Comparing

The two ensembles must have the same residues and numbering, and must have been analysed with the same settings. The program stops if they were not. When the two ensembles share no model, each difference also has a 95% interval, in columns that end in `_low95` and `_high95`.
