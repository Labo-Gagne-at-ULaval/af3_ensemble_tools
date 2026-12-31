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
| `--keep-interactions` | add back models so that no measured hydrogen bond, salt bridge or hydrophobic interaction is lost, see below |
| `--start` | number given to residue 1 of the files |
| `--sweep` | compare thresholds instead of reducing the ensemble |

`python af3_ensemble_dedup.py --help` describes all the options, the methods and the scores.

### Suggested regions

- `--suggest ca-ca` drops the residue whose CA-CA distances to the others vary most, until the spread is at most `--core-cutoff` for all. It needs no superposition, and is what a run uses when `--core` or `--measure-rmsd` is not given.
- `--suggest rmsf` superposes all models on the first one, drops the core residue with the highest RMSF and superposes again, until the highest RMSF in the core is below `--core-cutoff`. The superposition and the RMSF both use the `--atoms` chosen. Each step is printed (number of core residues, their highest RMSF, their mean RMSF ± SD, and the core residues) and plotted on its own page of `suggest_rmsf.pdf`, on the full scale and zoomed to 10 × `--core-cutoff`. The date, the command and all that was printed are saved in `suggest_rmsf.log`. To use the result, give it to `--core` and `--measure-rmsd`.

The two cutoffs are different quantities, so the same value does not give the same core.

### Keeping the measured interactions

`--keep-interactions` uses what the scripts below measured in the full ensemble. Run them first, with their output in one folder, then reduce the ensemble:

```
python af3_ensemble_hbonds.py models_H/ -o interactions_full_ensemble/hbonds
python af3_ensemble_contacts.py models/ -o interactions_full_ensemble/contacts
python af3_ensemble_asa.py models/ -o interactions_full_ensemble/asa

python af3_ensemble_dedup.py models/ --keep-interactions interactions_full_ensemble -o reduced
```

Each hydrogen bond, salt bridge and hydrophobic interaction between measured residues then has a kept model where it is formed, and one where it is not, if the ensemble has both. The fewest models are added back for this. `interactions.csv` lists how often each one is formed in the full and reduced ensembles.

- The folder may hold only some of these results; the program says which are missing and uses the others.
- `--interaction-min-count N` ignores what is seen in fewer than N models. The default is 1, so everything is kept, because how often a state is seen in an AlphaFold 3 ensemble says little about its importance.
- It can be combined with `--phipsi` and `--contacts`. When the folder has the ASA, `--contacts` ignores the side-chain contacts of surface residues, those with a relative ASA above 25% in all the models. `--exposed-contacts` keeps them.

## Output

Results go to `dedup_out/`, or to the folder given with `-o`. The main files are:

- `models/`: links to the kept models and their AlphaFold 3 `.json` files
- `members.csv`: what became of each model, and which kept model represents it
- `models_metrics.csv`: confidence metrics of the kept models and of those they represent
- `report.json` and `run.log`: settings, scores and everything the program printed
- `rmsf`, `map`, `map_axes` and `phipsi_vendi`: plots, each with its data as `.csv`

## Hydrogen bonds of an ensemble

`af3_ensemble_hbonds.py` lists the hydrogen bonds of an ensemble, full or reduced, with the percentage of models that have each one, and compares two ensembles.

AlphaFold 3 writes no hydrogens, so they are added first, once, with [UCSF ChimeraX](https://www.cgl.ucsf.edu/chimerax/). The script finds ChimeraX and starts it by itself:

```
python chimerax_addh_hbonds.py models
```

The models with hydrogens go to `models_H/`. An interrupted run is resumed with the same command. Several ChimeraX run at the same time, one per core and 8 at most (`--jobs`). If ChimeraX is not found, give its path with `--chimerax`.

If you add the hydrogens with another program, **the bonds to hydrogen must have their nuclear length (N-H about 1.01 Å)**. ChimeraX makes them so, and the Mills & Dean limits assume it. Reduce and Reduce2 make shorter bonds by default (electron-cloud length, N-H 0.86 Å), with which hydrogen bonds are missed. Ask them for nuclear lengths: `-Nuclear` for Reduce, `use_neutron_distances=True` for Reduce2:

```bash
mmtbx.reduce2 model.cif use_neutron_distances=True output.filename=model_H.cif
```

```
# the full ensemble, then only the models kept by af3_ensemble_dedup.py
python af3_ensemble_hbonds.py models_H/ -o hb_full
python af3_ensemble_hbonds.py models_H/ --only dedup_out/models -o hb_reduced

# the two compared
python af3_ensemble_hbonds.py --compare hb_full hb_reduced -o hb_compare
```

A bond is decided by the limits of [Mills & Dean (1996)](https://doi.org/10.1007/BF00134183), which depend on the kind of donor and acceptor, relaxed by 0.4 Å and 20° (`--dist-tol`, `--angle-tol`). The frequencies by the published limits and by the Baker-Hubbard criterion are given beside, and `--definition` makes either of them the main one.

- `hbonds.csv`: one line per bond, with its frequencies, distances and angle
- `hbonds_residues.csv`: the same per pair of residues
- `hbonds_per_model.csv` and `models.csv`: every bond of every model, and the number of bonds of each model
- `compare_hbonds.csv` and `compare_residues.csv`: with `--compare`, both frequencies and their difference

`--exclude` leaves out residues such as a tag, `--distance` follows a distance between two atoms in all models, and `--check` compares the bonds with the ChimeraX lists. On 20 models of one protein of 182 residues, 3365 of the 3366 relaxed bonds of ChimeraX and all 2108 strict ones were found, with no other, bonds of Cys S-H aside: Mills & Dean give no limits for these, so they are an estimate and are marked in the results.

`--start` and `--offset` renumber the residues, as in `af3_ensemble_dedup.py`.

`python af3_ensemble_hbonds.py --help` describes the method and all the options.

## Salt bridges and hydrophobic interactions

`af3_ensemble_contacts.py` does the same for salt bridges and hydrophobic interactions. It uses heavy atoms only, so it reads the AlphaFold 3 models as they are, with or without added hydrogens.

```
# the full ensemble, then only the models kept by af3_ensemble_dedup.py
python af3_ensemble_contacts.py models/ -o ct_full
python af3_ensemble_contacts.py models/ --only dedup_out/models -o ct_reduced

# the two compared
python af3_ensemble_contacts.py --compare ct_full ct_reduced -o ct_compare
```

| Interaction | Atoms | Cutoff | Option |
|---|---|---|---|
| Salt bridge | side-chain O of Asp or Glu, to Lys NZ or Arg NE, NH1, NH2 | 4.0 Å, [Barlow & Thornton (1983)](https://doi.org/10.1016/S0022-2836%2883%2980079-5) | `--salt-cutoff` |
| Hydrophobic | side-chain C or S atoms of Ala, Val, Leu, Ile, Met, Phe, Trp, Pro, Tyr | 5.0 Å, as in [PIC](https://doi.org/10.1093/nar/gkm423) | `--hydrophobic-cutoff` |

- `salt_bridges.csv` and `hydrophobic.csv`: one line per pair of residues, with the percentage of models that have the interaction, the same at a second cutoff, and the shortest distance. The column names carry the cutoff, e.g. `n_models_4.0A` and `percent_4.0A`
- `salt_bridges_per_model.csv`, `hydrophobic_per_model.csv` and `models.csv`: every interaction of every model, and their number in each model
- `salt_bridges_distances_per_model.csv`: the distance between the charged groups in every model, whether they form the bridge or not
- `compare_salt_bridges.csv` and `compare_hydrophobic.csv`: with `--compare`, both frequencies and their difference

His is left out of the salt bridges, as AlphaFold 3 does not say if it is charged; `--his` counts it. Residues next to each other in the sequence are left out of the hydrophobic interactions; `--separation 1` keeps them. `--hbonds` takes the results of `af3_ensemble_hbonds.py` and adds how often each salt bridge is also a hydrogen bond. `--start` and `--offset` renumber the residues, as in `af3_ensemble_dedup.py`.

## Solvent accessible surface area

`af3_ensemble_asa.py` gives the raw and relative solvent accessible surface area (ASA) of each residue over an ensemble, and compares two ensembles. It uses heavy atoms only, so it reads the AlphaFold 3 models as they are.

```
# the full ensemble, then only the models kept by af3_ensemble_dedup.py
python af3_ensemble_asa.py models/ -o asa_full
python af3_ensemble_asa.py models/ --only dedup_out/models -o asa_reduced

# the two compared
python af3_ensemble_asa.py --compare asa_full asa_reduced -o asa_compare
```

The raw ASA is computed as [FreeSASA](https://doi.org/10.12688/f1000research.7931.1) does by default (Lee & Richards, probe of 1.4 Å), without needing it: on 200 models of one protein of 182 residues, no residue differs by more than 0.01 Å². The relative ASA is its percentage of the theoretical maximum of [Tien et al. (2013)](https://doi.org/10.1371/journal.pone.0080635). It can exceed 100%, and does not hold for the ends of a chain, which are marked.

- `asa.csv`: one line per residue, with the mean, SD, median, minimum and maximum of the raw (`asa_`, Å²) and relative (`rsa_`, %) values, and the percentage of models in which the residue is exposed (`percent_exposed_rsa25`: relative ASA above 25%, `--exposed`)
- `asa_per_model.csv` and `rsa_per_model.csv`: each value, with one line per model and one column per residue
- `models.csv`: total ASA and number of exposed residues of each model
- `compare_asa.csv`: with `--compare`, the values of both ensembles and their difference

`--exclude` removes residues such as a tag before the calculation, so the surface that they cover counts as exposed. `--start` and `--offset` renumber the residues, as in `af3_ensemble_dedup.py`.

## Backbone angles

`af3_ensemble_phipsi.py` gives the phi and psi angles of each residue over an ensemble, with circular statistics, and compares two ensembles.

```
# the full ensemble, then only the models kept by af3_ensemble_dedup.py
python af3_ensemble_phipsi.py models/ -o pp_full
python af3_ensemble_phipsi.py models/ --only dedup_out/models -o pp_reduced

# the two compared
python af3_ensemble_phipsi.py --compare pp_full pp_reduced -o pp_compare
```

- `phipsi.csv`: one line per residue, with the circular mean, circular SD, range and entropy of phi and psi, and the percentage of models in each region of the Ramachandran plot
- `phi_per_model.csv` and `psi_per_model.csv`: each angle, with one line per model and one column per residue
- `models.csv`: the number of residues of each model in each region
- `compare_phipsi.csv`: with `--compare`, the values of both ensembles, the shift of the means, and the percentage of models that change region

The regions are those of the ABEGO classification ([Wintjens et al. 1996](https://doi.org/10.1006/jmbi.1996.0020)), with the limits used in Rosetta. They show when a residue has two conformations, which a mean hides.

| Region | phi | psi | Mostly |
|---|---|---|---|
| A | below 0 | -75 to 50 | right-handed helix |
| B | below 0 | all others | extended |
| G | 0 or above | -100 to 100 | left-handed helix |
| E | 0 or above | all others | extended, mostly glycine |

The entropy is the Shannon entropy (in nats) of a histogram, for phi, for psi and for the two together. It is 0 when all models are in the same bin, 0.69 for two equally frequent conformations, and 3.18 when an angle takes all values (6.36 for the two together). The bins are 15° wide (`--entropy-bin`), and the column names carry the width, e.g. `phi_entropy_15deg`.

`--exclude` leaves residues out of the results. `--start` and `--offset` renumber the residues, as in `af3_ensemble_dedup.py`.

## Looking up a residue or a pair

`af3_ensemble_query.py` prints what the four scripts above found for one residue, two residues or a range, in one ensemble or compared between two. It reads their output folders, not the models. An ensemble is one folder that holds these output folders, whatever their names; if they are not together, give them with commas and no space.

```
# one residue, a pair, a range, in one ensemble
python af3_ensemble_query.py 47 results_full
python af3_ensemble_query.py 47 67 results_full
python af3_ensemble_query.py 45-60 results_full

# the same, compared between two ensembles
python af3_ensemble_query.py 47 67 results_full results_reduced

# what differs most between two ensembles
python af3_ensemble_query.py results_full results_reduced

# output folders that are not together
python af3_ensemble_query.py 47 hb_full,ct_full,asa_full,pp_full
```

A residue is written `47`, `D47`, `ASP47` or `A:47`. In a comparison, `*` marks a change of 10 points or more (`--change`). When the two ensembles share no model, each difference has a 95% interval from resampling whole seeds.

`--split` compares the models of one ensemble that have an interaction with those that do not:

```
python af3_ensemble_query.py results_full --split 47 67             # what else changes when 47 and 67 interact
python af3_ensemble_query.py 53 results_full --split 47 67          # residue 53 in the two groups
python af3_ensemble_query.py results_full --split 47 67 --models    # lists the models of each group
```

It uses the salt bridge if there is one, else the hydrogen bonds, else the hydrophobic interaction; add `salt`, `hbond`, `hydrophobic` or `any` to choose. A state of one residue also works: `--split 53 A` (region of the Ramachandran plot) or `--split 47 exposed`.

| Option | Writes in `query_out/` |
|---|---|
| `--csv` | the values shown |
| `--png`, `--svg`, `--pdf` | one page of plots |
| `--pymol models/` | a PyMOL script: one typical model of each ensemble or group, superposed, with the interactions as dashed lines |
| `--chimerax models/` | the same for ChimeraX |

### Without the command line

`af3_ensemble_query.html` does the same in a web browser, on Windows, macOS or Linux, with nothing to install. Save the file, open it with a double-click, and choose the folder of results of one ensemble, or of two. The results are read by the page and are not sent anywhere. The first start downloads Python for the browser (about 35 MB), so it needs the internet.

The tables are those of `af3_ensemble_query.py`, whose code it contains. After a change to the scripts, `python gui/build.py` makes the page again.

## Plots of the ensemble scripts

The scripts above draw plots when `--png`, `--svg` or `--pdf` is given (several can be). Without them there is no plot. `--title` writes a title on top of every plot. The plots are 16:9, with the Okabe-Ito palette, which is readable with any type of colour blindness.

```
python af3_ensemble_phipsi.py models/ -o pp_full --png --title "Full ensemble"
python af3_ensemble_phipsi.py --compare pp_full pp_reduced -o pp_compare --png --pdf
```

| Script | Plot | Shows |
|---|---|---|
| `af3_ensemble_phipsi.py` | `phipsi_entropy` | entropy of phi and psi, two bars per residue |
| | `ramachandran` | phi and psi of all residues in all models; Gly, Pro and the positive phi of other residues apart |
| | `ramachandran_variable` | the 8 residues with the highest entropy, one plot each |
| | `phipsi_map` | where each angle lies along the sequence |
| | `phipsi_regions` | percentage of models in each region |
| `af3_ensemble_contacts.py` | `salt_bridges_arcs` | salt bridges as arcs over the sequence |
| | `salt_bridges_distances` | distance between the charged groups in all models, bridge or not |
| | `salt_bridges_combinations` | which salt bridges are formed at the same time |
| | `hydrophobic_network` | which residues hold together, and through which contacts |
| | `hydrophobic_map` | contact map, and the residues with the most partners |
| | `hydrophobic_fingerprint` | contacts that come and go together, model by model |
| `af3_ensemble_hbonds.py` | `hbonds_map` | bonds between backbones, and bonds of side chains |
| | `hbonds_amides` | how often each backbone N-H is bonded, and to what |
| | `hbonds_variable` | the bonds nearest to 50% of the models, by the relaxed and strict limits |
| | `hbonds_fingerprint` | bonds that come and go together, model by model |
| `af3_ensemble_asa.py` | `asa_relative`, `asa_raw` | relative and raw ASA of each residue |
| | `asa_variable` | the residues whose relative ASA varies most |

With `--compare`, the plots are `compare_phipsi` and `compare_ramachandran`, `compare_salt_bridges` and `compare_hydrophobic`, `compare_hbonds` and `compare_residues`, and `compare_asa`.

## Licence

The program is released under the [MIT License](LICENSE). The licence covers the program only. AlphaFold 3 models are subject to Google's [output terms of use](https://github.com/google-deepmind/alphafold3/blob/main/OUTPUT_TERMS_OF_USE.md), which restrict commercial use.

This is an independent project, not affiliated with or endorsed by Google DeepMind.
