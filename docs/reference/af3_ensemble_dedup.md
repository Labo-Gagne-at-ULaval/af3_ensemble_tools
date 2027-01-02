# af3_ensemble_dedup.py

Reduces an ensemble to the fewest models that still represent all of them.

[Method](../methods.md#reducing-an-ensemble) · [Choosing eps](../results.md#choosing-eps) · [How to read the results](../results.md#the-reduced-ensemble) · [All reference pages](../../README.md#documentation)

```
# show the residues that the program suggests, and stop
python af3_ensemble_dedup.py models/ --suggest

# compare a range of thresholds before choosing one
python af3_ensemble_dedup.py models/ --sweep -o reduced

# reduce, keeping every measured interaction
python af3_ensemble_dedup.py models/ --keep-interactions results_full -o reduced

# with your own residues, and without the measurements
python af3_ensemble_dedup.py models/ --core A:38-54+58-76+103-178 --measure-rmsd A:38-178 --phipsi 90 --contacts -o reduced
```

## Input

A folder, a glob or a list of single-model `.cif` or `.pdb` files, or one multi-model `.pdb`. All models must hold the same protein atoms in the same order. Ligands, ions and hydrogens are ignored.

If the `_summary_confidences.json` files of AlphaFold 3 are beside the models, the model with the best `ranking_score` is always kept.

**Residue ranges** are written as in PyMOL: `A:38-54+58-76` is residues 38 to 54 and 58 to 76 of chain A.

## Main options

| Option | Purpose |
|---|---|
| `-o FOLDER` | output folder (default `dedup_out`) |
| `--overwrite` | replace the results of an earlier run in that folder |
| `--eps A` | threshold: models closer than this are redundant (default 0.3 Å RMSD) |
| `--core RANGES` | residues used to superpose the models (default: suggested) |
| `--measure-rmsd RANGES` | residues whose RMSD is compared (default: all except the floppy chain ends) |
| `--keep-interactions FOLDER` | add back models so that no measured hydrogen bond, salt bridge or hydrophobic interaction is lost |
| `--start N` | number given to residue 1 of the files, for the ranges that you type and for all output. `25` renumbers chain A only, `A:25,B:3` the chains named |
| `--offset N` | instead of `--start`: added to the residue numbers of all chains. `--start 25` does the same as `--offset 24` |
| `--suggest [METHOD]` | print the suggested residues and stop; METHOD is `ca-ca` (default) or `rmsf`, see [below](#suggested-residues) |
| `--sweep [VALUES]` | compare thresholds and stop. Without values: 0.1 to 1 Å. With START END STEP [MULTIPLIER]: your own, e.g. `--sweep 0.1 0.6 0.05` |

## All other options

| Option | Purpose |
|---|---|
| **What is compared** | |
| `--atoms KIND` | `ca`, `backbone` (N, CA, C; default), `bb_extended` (N, CA, C, O, CB) or `heavy` (all heavy atoms) |
| `--core-cutoff A` | how rigid the suggested core must be (default 0.5 Å) |
| `--flex-loops RANGES` | very flexible regions, compared separately with their own threshold, e.g. `A:86-103` |
| `--eps-flex-loop A` | threshold of each of these regions (default 1.0 Å) |
| `--window N` | also compare sliding windows of N residues, each superposed on its own (default 0: off) |
| `--eps-window A` | threshold of these windows (default 1.0 Å) |
| **How models are chosen** | |
| `--method NAME` | `cover` (default, the fewest models), `farthest` or `minimax`, see [Methods](../methods.md#2-keep-the-fewest-models-that-cover-the-ensemble) |
| `--prefer-rank NAME` | which confidence score decides the best model, always kept: `ranking_score` (default), `ptm`, `iptm`, `plddt`, or `none` to turn this off |
| `--time-limit S` | longest time spent proving how few models are needed (default 10 s) |
| `--seed N` | seed of the random numbers used by the search |
| **What is added back** | |
| `--phipsi DEG` | add back models until each model has a kept one within this many degrees for φ and ψ, at each measured residue. 90 keeps the distinct states, 10 nearly every detail. See [`phipsi_coverage`](../results.md#phipsi_coverage) |
| `--phipsi-joint DEG` | the same, but one kept model must be within this many degrees at all the measured residues at once, so that no combination of states is lost. 30 is a sensible start, e.g. `--phipsi 10 --phipsi-joint 30`. See [`phipsi_pairs`](../results.md#phipsi_pairs) |
| `--contacts` | add back lost side-chain contacts and hydrogen bonds, found without the other programs |
| `--contact-min-count N` | with `--contacts`, ignore states seen in fewer than N models (default 1) |
| `--interaction-min-count N` | with `--keep-interactions`, ignore what is seen in fewer than N models (default 1) |
| `--exposed-contacts` | with `--contacts` and an ASA in the folder of `--keep-interactions`, do not ignore the side-chain contacts of surface residues |
| **Scores and plots** | |
| `--main-group-gap A` | models linked by steps of at most this RMSD form the main group (default 1.5 Å). It changes the scores and the map, not the models kept |
| `--vendi-width DEG` | differences of φ or ψ well below this are not different states (default 30°) |
| `--map-regions X Y` | also draw a map with one region per axis, e.g. `--map-regions A:53-59 A:77-102` |
| `--png`, `--svg`, `--pdf` | format of the plots; several can be given. PNG when none is, as this program always draws its plots |
| `--nopng`, `--nosvg`, `--nopdf` | do not write this format, when the [configuration file](../configuration.md) asks for it. `--nopng` without another format: no plots |
| `--title TEXT` | title on top of every plot, in quotes |
| `--threads N` | number of processes (default: all cores, 8 at most; Linux only). It changes the speed, not the result |
| `--config FILE`, `--noconfig` | use another [configuration file](../configuration.md) than `af3_ensemble.toml`, or none |

## Suggested residues

- `--suggest ca-ca` (default) finds the rigid residues from the distances between CA atoms. A run without `--core` and `--measure-rmsd` uses the same ones.
- `--suggest rmsf` superposes the models and drops the most mobile residue, again and again, until all move less than `--core-cutoff`. Each step is printed and drawn in `suggest_rmsf.pdf`.

In the example, the first gives

```
core (superposition)   A:38-54+58-76+103-178  [suggested]
measured (RMSD)        A:38-178  [suggested]
excluded               A:30-37+179-211
```

and the second a slightly smaller core, `A:40-53+59-75+105-177`. To use the result of `rmsf`, copy it to `--core` and `--measure-rmsd`.

## Keeping the measured interactions

`--keep-interactions` takes the folder that holds the outputs of the measuring programs, whatever their names. They must have been run on **all** the models. Some can be missing: the program says which, and uses the others. They can also be given one by one, with commas and no space: `--keep-interactions hb_full,ct_full`.

Only interactions between two measured residues are looked at. Make the measurements without `--exclude`, as what it leaves out cannot be kept.

## Files

| File | Content |
|---|---|
| `models/` | links to the kept models and to their AlphaFold 3 `.json` files. The originals are not copied, so do not move them |
| `members.csv` | what became of each model, and which kept model represents it |
| `models_metrics.csv` | confidence scores of each kept model and of those that it represents |
| `interactions.csv` | with `--keep-interactions`: how often each interaction is formed before and after |
| `added_back.csv` | with `--phipsi`, `--phipsi-joint`, `--contacts` or `--keep-interactions`: what each added model restores |
| `contacts.csv`, `contact_states.npz` | with `--contacts`: the contacts found, and their state in each model (for numpy) |
| `rmsf.csv`, `map.csv`, `map_axes.csv`, `phipsi_coverage.csv`, `phipsi_pairs.csv`, `phipsi_vendi.csv` | the data of each plot |
| `rmsf`, `map`, `map_axes`, `phipsi_coverage`, `phipsi_pairs`, `phipsi_vendi` | [the plots](../results.md#the-reduced-ensemble) |
| `run.log` | the date, the command and all that was printed |
| `report.json` | settings and scores, for other programs |
| `sweep.csv`, `sweep.json`, `sweep.log`, `sweep` | with `--sweep`, instead of the above. The results of a run in the same folder are left alone |
| `suggest_rmsf.pdf`, `suggest_rmsf.log` | with `--suggest rmsf` |
| `map_regions.csv`, `map_regions` | with `--map-regions` |
| `windows.csv` | with `--window`: spread of the RMSD of each window, before and after |

If the input is one multi-model `.pdb`, the kept models are written out instead of linked.

### Columns of `members.csv`

| Column | Meaning |
|---|---|
| `status` | `shape_set`: kept for its shape. `added_hbonds`, `added_salt_bridges`, `added_hydrophobic`, `added_phipsi`, `added_phipsi_joint`, `added_contacts`, or several joined by `+`: added back for these. `discarded` |
| `represented_by` | the nearest kept model |
| `measured (A)` | RMSD to it |
| `clashes` | pairs of non-bonded heavy atoms closer than 2.0 Å |
| `phipsi_drmsd (deg)` | dihedral RMSD to the kept model that is nearest by this measure: the root mean square of all the φ and ψ differences, over the measured residues. 0 for a kept model |
| `phipsi_max_distance (deg)` | the same with the largest φ or ψ difference in place of the root mean square. `--phipsi-joint` sets its upper limit |

### Columns of `phipsi_coverage.csv`

One line per residue, the excluded ones included.

| Column | Meaning |
|---|---|
| `role` | `core`, `measured`, `flex_loop` or `excluded` |
| `max_distance (deg)` | the largest φ/ψ distance from a model of the full ensemble to its nearest kept one. The distance is the larger of the φ and ψ differences |
| `worst_represented_model` | the model at that distance |
| `percent_within_5deg`, `percent_within_10deg`, `percent_within_20deg` | percentage of all models, kept ones included, that have a kept one within this distance |
| `n_models_beyond_5deg`, `n_models_beyond_10deg`, `n_models_beyond_20deg` | number of models that do not |

### Columns of `phipsi_pairs.csv`

One line per pair of measured residues whose distance is above 10°, near or far in the sequence, the largest first.

| Column | Meaning |
|---|---|
| `residue_1`, `residue_2` | the pair |
| `max_distance_together (deg)` | the largest φ/ψ distance from a model to its nearest kept one, when the same kept model must represent both residues |
| `max_distance_alone (deg)` | the same when each residue may have its own kept model, for the worse of the two. When it is much smaller, a combination was lost |
| `worst_represented_model` | the model at the distance of the pair |
| `n_models_beyond_5deg`, `n_models_beyond_10deg`, `n_models_beyond_20deg` | number of models without a kept one within this distance for the pair |

### Columns of `interactions.csv`

| Column | Meaning |
|---|---|
| `kind`, `definition` | hydrogen bond, salt bridge or hydrophobic interaction, and the limits used |
| `residue_1`, `atom_1`, `residue_2`, `atom_2` | the two sides |
| `n_models_all`, `percent_all` | how often it is formed in the full ensemble |
| `n_models_reduced`, `percent_reduced` | the same in the reduced one |
| `lost` | `formed` or `not_formed` when the reduced ensemble no longer has this state. Empty is what you want |
