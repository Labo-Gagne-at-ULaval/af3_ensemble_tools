# af3_ensemble_plddt.py

Gives the pLDDT of each model and of each residue over an ensemble, for all atoms, the backbone and the side chains, and proposes residues to leave out of the other analyses.

[Method](../methods.md#plddt) · [How to read the results](../results.md#plddt) · [All reference pages](../../README.md#documentation)

```
python af3_ensemble_plddt.py models/ --start 30 -o results_full/plddt --png
python af3_ensemble_plddt.py models/ --start 30 --only reduced/models -o results_reduced/plddt
```

## Input

A folder, a glob or a list of single-model `.cif` or `.pdb` files, or one multi-model `.pdb`. All models must hold the same protein heavy atoms in the same order, and have the pLDDT in the B-factor column, as AlphaFold 3 writes it. Ligands, ions and hydrogens are ignored.

## Options

| Option | Purpose |
|---|---|
| `-o FOLDER` | output folder (default `plddt_out`) |
| `--overwrite` | replace the results of an earlier run in that folder. Without it, the program stops rather than erase them |
| `--only WHAT` | analyse only these models: a folder that holds models of the same names, such as `reduced/models`, or a text file with one name per line. A final `_H` in the names does not matter |
| `--start N` | number given to residue 1 of the files, for all output. `25` renumbers chain A only, `A:25,B:3` the chains named |
| `--offset N` | instead of `--start`: added to the residue numbers of all chains. `--start 25` does the same as `--offset 24` |
| `--png`, `--svg`, `--pdf` | write the plots in this format; several can be given. Without them there are no plots |
| `--nopng`, `--nosvg`, `--nopdf` | do not write this format, when the [configuration file](../configuration.md) asks for it |
| `--title TEXT` | title on top of every plot, in quotes |
| `--threads N` | number of processes (default: all cores, 8 at most; Linux only) |
| `--config FILE`, `--noconfig` | use another [configuration file](../configuration.md) than `af3_ensemble.toml`, or none |

There is no `--exclude` here: all residues are always measured.

## Printed summary

```
Over the 1000 models:
                     mean ± SD     median ± MAD_scaled
  pLDDT             81.59 ± 1.89    81.90 ± 1.94
  backbone_pLDDT    85.33 ± 1.79    85.63 ± 1.78
  sidechain_pLDDT   78.23 ± 1.96    78.57 ± 2.04

Residues whose mean or median pLDDT is below 50, to be given to the other programs:
  backbone (19)    --exclude A:30-37+201-211
  sidechain (24)   --exclude A:30-39+196-197+199+201-211
These numbers are those of --start 30: give it to the other programs too.
```

**The ensemble.** Each model has one average. The first table gives their mean and median over the models.

**The two proposals** can be copied as they are into the commands of `af3_ensemble_hbonds.py`, `af3_ensemble_contacts.py`, `af3_ensemble_asa.py`, `af3_ensemble_phipsi.py` and `af3_ensemble_all.sh`. Choose the first to leave out the parts that have no confident fold, and the second to also leave out residues of which only the side chain is uncertain. Isolated residues are listed. Gly has no side chain, so the second list uses the pLDDT of its backbone.

With `af3_ensemble_asa.py`, `--exclude` removes the residues **before** the calculation, so their neighbours become more exposed. Removing isolated residues from the middle of a fold opens holes in it. Use the backbone proposal there, or none.

## Files

| File | Content |
|---|---|
| `per_model_plddt.csv` | one line per model |
| `per_residue_plddt.csv` | one line per residue |
| `run.log` | the date, the command and all that was printed |
| `report.json` | the settings, the statistics of the ensemble and the two proposals, for other programs |

### Columns of `per_model_plddt.csv`

| Column | Meaning |
|---|---|
| `model` | name of the model |
| `model_pLDDT` | average over all heavy atoms of the protein |
| `model_backbone_pLDDT` | average over N, CA and C |
| `model_sidechain_pLDDT` | average over the side-chain heavy atoms |

### Columns of `per_residue_plddt.csv`

After `chain`, `number` and `residue`, there are four columns for each of the three sets of atoms:

| Column | Meaning |
|---|---|
| `mean_per_residue_pLDDT`, `SD_per_residue_pLDDT` | mean and SD over the models |
| `median_per_residue_pLDDT`, `MAD_scaled_per_residue_pLDDT` | median and MAD_scaled over the models |
| `..._per_residue_backbone_pLDDT` | the same four for the backbone |
| `..._per_residue_sidechain_pLDDT` | the same four for the side chain; empty for Gly |

## Plots

`plddt_mean` and `plddt_median`. In the plot of the side chains, Gly has the value of its backbone, marked by an open circle; in the table it stays empty. With several protein chains, each has its own: `plddt_mean_A`, `plddt_mean_B`, and so on. [What they show](../results.md#plddt).
