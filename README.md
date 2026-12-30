# af3_ensemble_dedup

Reduce an ensemble of AlphaFold 3 models of one protein to the fewest conformers that still represent all of them.

Every model of the input ensemble lies within a chosen RMSD threshold of a kept one, and in the shape-based selection no two kept models are within that threshold of each other. The number of models in each cluster plays no part. Optional steps then add back the fewest models needed to preserve every local phi/psi state, and every side-chain contact and hydrogen bond.

**Scope:** the program is designed for AlphaFold 3 ensembles and has only been tested on those.

## Requirements

- Python 3.9 or later
- numpy, scipy (1.9 or later), and matplotlib (3.5 or later) for the plots

```
git clone https://github.com/Labo-Gagne-at-ULaval/af3_ensemble_dedup.git
cd af3_ensemble_dedup
pip install -r requirements.txt
```

Parallel processing is used on Linux only; on other systems the program runs on a single core.

## Input

A folder, a glob or a list of single-model `.cif` or `.pdb` files, or one multi-model `.pdb`. All models must hold the same protein atoms in the same order. Ligands, ions and hydrogens are ignored.

If AlphaFold 3's `*_summary_confidences.json` files are beside the models, the model with the best `ranking_score` is always kept (see `--prefer-rank`).

## Usage

The residue ranges below are examples only. They use the PyMOL style.

```
# show the regions that the program suggests, from CA-CA distances, and stop
python af3_ensemble_dedup.py models/ --suggest ca-ca

# the same from the RMSF, with a plot of each step in dedup_out/suggest_rmsf.pdf
python af3_ensemble_dedup.py models/ --suggest rmsf

# compare a range of thresholds before choosing one
python af3_ensemble_dedup.py models/ --core A:36-54+62-85+104-128 --measure-rmsd A:32-144 --sweep

# reduce the ensemble at 0.3 A, keeping local phi/psi states, contacts and hydrogen bonds
python af3_ensemble_dedup.py models/ --core A:36-54+62-85+104-128 --measure-rmsd A:32-144 \
    --eps 0.3 --phipsi 90 --contacts -o reduced
```

| Option | Purpose |
| --- | --- |
| `--core` | residues used to superpose the models (default: suggested by the program) |
| `--suggest` | print suggested regions and stop: `ca-ca` (default) or `rmsf`, see below |
| `--core-cutoff` | how rigid the suggested core must be, in Å (default 0.5) |
| `--measure-rmsd` | residues used to compute the RMSD (default: all except the floppy chain ends) |
| `--eps` | RMSD threshold, in Å (default 0.3) |
| `--flex-loops`, `--eps-flex-loop` | very flexible regions, compared separately with their own threshold |
| `--atoms` | `ca`, `backbone` (N, CA, C; default), `bb_extended` (N, CA, C, O, CB) or `heavy` |
| `--method` | `cover` (default, fewest models), `farthest` or `minimax` |
| `--phipsi`, `--contacts` | add back models that hold otherwise lost local states |
| `--start` | number given to residue 1 of the files |
| `--sweep` | compare thresholds instead of reducing the ensemble |

`python af3_ensemble_dedup.py --help` describes all the options, the methods and the scores.

### Suggested regions

- `--suggest ca-ca` drops the residue whose CA-CA distances to the others vary most, until the spread is at most `--core-cutoff` for all. It needs no superposition, and is what a run uses when `--core` or `--measure-rmsd` is not given.
- `--suggest rmsf` superposes all models on the first one, drops the core residue with the highest RMSF and superposes again, until the highest RMSF in the core is below `--core-cutoff`. The superposition and the RMSF both use the `--atoms` chosen. Each step is printed (number of core residues, their highest RMSF, their mean RMSF ± SD, and the core residues) and plotted on its own page of `suggest_rmsf.pdf`, on the full scale and zoomed to 10 × `--core-cutoff`. The date, the command and all that was printed are saved in `suggest_rmsf.log`. To use the result, give it to `--core` and `--measure-rmsd`.

The two cutoffs are different quantities, so the same value does not give the same core.

## Output

Results go to `dedup_out/`, or to the folder given with `-o`. The main files are:

- `models/`: links to the kept models and their AlphaFold 3 `.json` files
- `members.csv`: what became of each model, and which kept model represents it
- `models_metrics.csv`: confidence metrics of the kept models and of those they represent
- `report.json` and `run.log`: settings, scores and everything the program printed
- `rmsf`, `map`, `map_axes` and `phipsi_vendi`: plots, each with its data as `.csv`

## Licence

The program is released under the [MIT License](LICENSE). The licence covers the program only. AlphaFold 3 models are subject to Google's [output terms of use](https://github.com/google-deepmind/alphafold3/blob/main/OUTPUT_TERMS_OF_USE.md), which restrict commercial use.

This is an independent project, not affiliated with or endorsed by Google DeepMind.
