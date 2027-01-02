# Tutorial: from AlphaFold 3 models to a comparison of two ensembles

This tutorial takes one ensemble through a whole analysis: measure it, reduce it, check what the reduction changed, and find out what sets apart a rare conformation. Every command, printed text and figure comes from the same real case.

**The example** is a construct of lecithin retinol acyltransferase (tLRAT), one chain of 182 residues, predicted 1000 times by AlphaFold 3 (100 seeds, 10 samples each). The models are not in this repository, so use your own: the commands are the same, only the numbers change.

![The programs and the order in which they are used](images/method_workflow.png)

*The whole analysis. The files of AlphaFold 3 are sorted, the models are measured, the measurements guide the reduction, and the results are then looked up and compared.*

- [Before you start](#before-you-start)
- [1. Add the hydrogens](#1-add-the-hydrogens)
- [2. Measure the full ensemble](#2-measure-the-full-ensemble)
- [3. Choose a threshold](#3-choose-a-threshold)
- [4. Reduce the ensemble](#4-reduce-the-ensemble)
- [5. Measure the reduced ensemble](#5-measure-the-reduced-ensemble)
- [6. Compare the two](#6-compare-the-two)
- [7. Look up a residue or a pair](#7-look-up-a-residue-or-a-pair)
- [8. Split the ensemble by an interaction](#8-split-the-ensemble-by-an-interaction)
- [9. See it in PyMOL](#9-see-it-in-pymol)

## Before you start

[Install](installation.md) the programs, then put all the models in one folder, here `models/`.

**From the output of AlphaFold 3.** AlphaFold 3 writes each model in a folder of its own, `seed-1_sample-0/` and so on. [`af3_ensemble_sort.py`](reference/af3_ensemble_sort.md) gathers them, ranks them by their `ranking_score`, and gives them short names. With `tLRAT/` the output folder of the job:

```
python af3_ensemble_sort.py tLRAT/ --discard-ions
ln -s tLRAT_models/selected models
```

```
Job: tLRAT
Reading the models ...
1000 models, 100 seeds
Without the ions: 1000 models, ions B, C, chains left A; pTM exact (chain_ptm), no ipTM

1000 selected, 0 discarded (no cutoff given)
Rank 1: seed 21 sample 3, ranking_score 0.878, selected
```

- This protein was predicted with two ions. `--discard-ions` removes them from the scores, which then describe the protein alone.
- No cutoff is given, so all the models are selected. Cutoffs such as `--ptm 0.70` set the others aside, but they can also remove a rare conformation. Here they would: see [Selection](reference/af3_ensemble_sort.md#selection).
- The files are copied in `tLRAT_models/`, and the originals are not changed. The second command makes `models` a link to the selected ones. Keep `tLRAT_models/` where it is.

**If you have the models already**, put them in `models/` yourself.

Either way, the folder looks like this:

```
models/
├── tLRAT_0001_s021-03_rs88_ptm79_iptmNA_plddt84.cif
├── tLRAT_0001_s021-03_rs88_ptm79_iptmNA_plddt84_confidences.json
├── tLRAT_0001_s021-03_rs88_ptm79_iptmNA_plddt84_summary_confidences.json
├── tLRAT_0002_...
```

- Only the `.cif` files are needed. With the `_summary_confidences.json` files beside them, the reduction always keeps the best ranked model.
- All models must be of the same protein: same residues, same atoms.
- The seed is read from the file name, written `seed-21_sample-3` as AlphaFold 3 does, or `s021-03` as here.

**Residue numbers.** AlphaFold 3 numbers the residues from 1. The first residue of this construct is residue 30 of the protein, so `--start 30` is given to every program that reads the models. All results then have the real numbers. Leave the option out if your numbers are right, and otherwise use the same value everywhere.

**Options that come back.** `--start 30` and `--png` are in most commands below. A [configuration file](configuration.md) in the folder where you work can hold them instead. The commands are written in full here.

**All at once.** [`af3_ensemble_all.sh`](reference/af3_ensemble_all.md) runs steps 1 and 2 with one command, and steps 4 to 6 too with `--reduce`. Do them one by one the first time, to see what each gives, and to choose the threshold in step 3.

The commands below are written as if the programs were in the current folder.

## 1. Add the hydrogens

```
python chimerax_addh_hbonds.py models
```

This starts ChimeraX by itself, adds hydrogens to each model without moving the other atoms, and saves the result in `models_H/`. It took about 3 minutes for the 1000 models on a desktop computer. If it is interrupted, the same command resumes it. The exact ChimeraX commands are printed, and kept in `models_H/run.log`.

Only the hydrogen bonds need this step. Skip it, and the hydrogen bond commands below, if they do not interest you.

## 2. Measure the full ensemble

Five programs measure the ensemble. Give them output folders side by side in one folder, here `results_full/`, because later steps read that folder as a whole:

```
python af3_ensemble_hbonds.py   models_H/ --start 30 -o results_full/hbonds   --png
python af3_ensemble_contacts.py models/   --start 30 -o results_full/contacts --png
python af3_ensemble_asa.py      models/   --start 30 -o results_full/asa      --png
python af3_ensemble_phipsi.py   models/   --start 30 -o results_full/phipsi   --png
python af3_ensemble_plddt.py    models/   --start 30 -o results_full/plddt    --png
```

The first reads `models_H/`, the others `models/`. `--png` draws the plots; without it there are only tables. The slowest is the ASA, about a minute here on 4 cores.

Each program prints a summary, which is also saved in `run.log`. This is the one of the hydrogen bonds:

```
Reading the models ...
1000 models, 182 residues

Hydrogen bonds per model (mean ± SD):
  relaxed         171.2 ± 4.3   <- used for the results
  strict          105.2 ± 3.5
  baker-hubbard   165.8 ± 3.7

338 different bonds in the ensemble: 134 in 90% of the models or more, 64 in 10-90%, 140 in fewer than 10%
258 pairs of residues are bonded
11% of the bonds depend on how the hydrogens of Ser, Thr, Tyr, Lys, Cys or His were placed (donor_class)

Plots (png): hbonds_map, hbonds_amides, hbonds_variable, hbonds_fingerprint

Results in results_full/hbonds/ (13 s)
```

- **Per model:** a typical model has 171 hydrogen bonds. The number depends on the definition, so the counts by [three definitions](methods.md#hydrogen-bonds) are given.
- **In the ensemble:** 338 different bonds occur at least once. The 134 found in 90% of the models or more are the stable framework. The 64 in between are the interesting ones: they are formed in some models and not in others.
- **The last lines:** for 11% of the bonds, the position of the hydrogen was a choice of ChimeraX. Trust their frequencies less.

The last program says how confident AlphaFold 3 is, and which residues you may want to leave out:

```
Residues whose mean or median pLDDT is below 50, to be given to the other programs (single residues between them added):
  backbone (19)    --exclude A:30-37+201-211
  sidechain (26)   --exclude A:30-39+196-211
```

These are only proposals. To follow one, copy it into the commands of the other measurements. This tutorial leaves nothing out.

What the tables and plots contain is explained in [Reading the results](results.md).

## 3. Choose a threshold

The reduction needs to know how different two models must be to deserve a place each. This is `--eps`, an RMSD in Å. `--sweep` tries a range of values and stops:

```
python af3_ensemble_dedup.py models/ --start 30 --sweep -o reduced
```

It first prints what it will compare:

```
1000 models, 182 residues, 1472 protein heavy atoms
core (superposition)   A:38-54+58-76+103-178  [suggested]
measured (RMSD)        A:38-178  [suggested], eps swept
excluded               A:30-37+179-211
best model             tLRAT_0001_s021-03_rs88_ptm79_iptmNA_plddt84, ranking_score 0.878, always kept
main group             943 of 1000 models, linked by RMSD steps of at most 1.5 A; other groups: 44, 6, 1, 1, 1, 1, 1, 1, ...
```

- **core:** the rigid residues on which the models are superposed. The program found them; residues 55-57 and 77-102 move, so they are left out of the core.
- **measured:** the residues whose differences count. They include the moving regions.
- **excluded:** the floppy ends, which would dominate the RMSD without meaning anything.
- **main group:** 943 models resemble each other, and 57 stand apart. We will come back to those 57.

Look at these ranges before going on. Give your own with `--core` and `--measure-rmsd` if they do not suit your protein, e.g. `--core A:38-54+58-76+103-178`.

Then comes a table with one line per threshold, of which these are some columns:

```
                         all 1000 models                                    main group (943)                     outside (57)
    eps   kept  diversity   at 0.3 A  evenness   at 0.3 A     kept  diversity   at 0.3 A  evenness   at 0.3 A            kept
  0.200    365      99.8%      99.9%      0.25       0.16      308      99.5%      99.7%      0.46       0.45              57
  0.250    186      98.9%      99.3%      0.36       0.30      129      96.3%      97.2%      0.60       0.58              57
  0.300    134      98.4%      98.4%      0.47       0.47       78      94.9%      94.9%      0.71       0.71              56
  0.400     90      97.6%      95.6%      0.72       0.83       35      91.6%      86.5%      0.87       0.91              55
  0.500     81      97.9%      94.0%      0.75       0.90       27      91.7%      81.0%      0.88       0.95              54
```

A larger threshold keeps fewer models and loses more detail. Read the column of the diversity *at 0.3 A* rather than the first one, because it measures all lines with the same ruler. Here 0.3 Å, the default, keeps 134 models of 1000 and 98% of the diversity, so we keep it. See [Choosing eps](results.md#choosing-eps) for the plot and for how to decide.

## 4. Reduce the ensemble

```
python af3_ensemble_dedup.py models/ --start 30 --keep-interactions results_full -o reduced
```

`--keep-interactions` uses the measurements of step 2: no hydrogen bond, salt bridge or hydrophobic interaction seen in the measured residues may disappear. After the lines seen above, it prints:

```
interactions           269 hydrogen bonds (relaxed), 15 salt bridges (4 A), 146 hydrophobic interactions (5 A), from results_full
                       104 others involve residues that are not measured, and are not looked at

shape set: 132 models (at least 124 needed with the best model kept)
measured interactions lost, formed or not: 10 of hydrogen bonds, 2 of salt bridges, 3 of hydrophobic interactions
12 models added back (at least 12 needed): 8 for hydrogen bonds, 1 for salt bridges, 2 for hydrophobic interactions, 1 for hydrogen bonds and salt bridges
reduced ensemble: 144 of 1000 models
models/: links to 144 models and 288 .json files
check: 8 kept models have non-bonded heavy atoms closer than 2.0 A (see members.csv)
diversity retained 99%, evenness 0.42
...
phi/psi coverage of the 141 measured residues (distance from each model to its nearest kept one)
  maximum distance    median 1.5 deg; highest 43.9 at THR 56, 12.6 at ARG 55, 11.5 at HIS 57, 10.5 at GLN 89, 9.8 at SER 38
  within  5 deg       all models at 126 residues; at least 96.8% of them at the others
  within 10 deg       all models at 137 residues; at least 98.6% of them at the others
  within 20 deg       all models at 140 residues; at least 99.4% of them at the others
phi/psi combinations (the same kept model for several residues)
  all residues        highest distance 101.7 deg; models beyond 20 deg: 38, 30 deg: 8, 60 deg: 3; highest dRMSD 8.0 deg
  two residues        largest loss THR 88 and GLN 89: 71.1 deg together, 10.5 alone
```

- **shape set:** 132 models are enough for each of the 1000 to lie within 0.3 Å of a kept one. No selection could do it with fewer than 124. The number can differ by a few from that of the sweep, which spends less time on each threshold.
- **lost, then added back:** 15 interaction states were seen in none of these 132 models, so 12 more were added.
- **check:** 8 kept models have a steric clash. They are kept, because the program never judges the quality of a model, but look at them before you use them for something else.
- **phi/psi coverage:** at 137 of the 141 residues, each of the 1000 models has a kept one within 10° for φ and ψ. Only Thr56 has models farther than 20°. Adding `--phipsi 10` to the command would bring back the models needed to have all residues within 10°. See [`phipsi_coverage`](results.md#phipsi_coverage).
- **phi/psi combinations:** three models have a combination of conformations that no kept model has within 60°. The conformations of Thr88 and Gln89, for example, are kept one by one, but not together. `--phipsi-joint 30` would bring these combinations back. See [`phipsi_pairs`](results.md#phipsi_pairs).

The kept models are in `reduced/models/`, as links to the originals.

![Map of the ensemble, with the kept models](images/dedup_map.png)

*`map.png`. Each point is a model, and close points are models of similar shape. Left: all models. Right: the main group alone. Grey models were discarded; each is represented by a kept one, in blue. The crowded areas need few models, while the 57 on the right of the first plot are all different, and are all kept (green).*

## 5. Measure the reduced ensemble

The same commands, with `--only reduced/models` to restrict them to the kept models:

```
python af3_ensemble_hbonds.py   models_H/ --only reduced/models --start 30 -o results_reduced/hbonds   --png
python af3_ensemble_contacts.py models/   --only reduced/models --start 30 -o results_reduced/contacts --png
python af3_ensemble_asa.py      models/   --only reduced/models --start 30 -o results_reduced/asa      --png
python af3_ensemble_phipsi.py   models/   --only reduced/models --start 30 -o results_reduced/phipsi   --png
```

There is no need to add hydrogens again: the names are matched, with or without the `_H` ending.

## 6. Compare the two

Each program compares two of its own output folders:

```
python af3_ensemble_hbonds.py   --compare results_full/hbonds   results_reduced/hbonds   --names full reduced -o compare/hbonds   --png
python af3_ensemble_contacts.py --compare results_full/contacts results_reduced/contacts --names full reduced -o compare/contacts --png
python af3_ensemble_asa.py      --compare results_full/asa      results_reduced/asa      --names full reduced -o compare/asa      --png
python af3_ensemble_phipsi.py   --compare results_full/phipsi   results_reduced/phipsi   --names full reduced -o compare/phipsi   --png
```

For the hydrogen bonds:

```
full: 1000 models from 100 seeds
reduced: 144 models from 63 seeds
Definition: relaxed
144 models are in both, so only the differences are given

338 bonds: 333 in both ensembles, 5 only in full, 0 only in reduced
Mean absolute difference 5.4 points; 27 bonds differ by 20 points or more
Largest differences (full -> reduced, % of models):
  A:GLN89 N -> A:MET85 O       88.6 ->  33.3
  A:ARG109 NH* -> A:GLN89 O    90.5 ->  38.9
```

333 of the 338 bonds are still there. The 5 that were lost involve the excluded ends of the chain, which `--keep-interactions` does not look at.

**The frequencies differ, and they should.** The reduction removes near-identical models, so a common conformation loses many of its models and a rare one loses few. A bond that goes from 89% to 33% has not become weaker. Use the reduced ensemble to know *which* states exist, and the full one to know how often AlphaFold 3 produced them. More on this in [What the numbers do not say](results.md#what-the-numbers-do-not-say).

The same commands compare any two ensembles with the same residues, such as those from two alignments or two clusters. When they share no model, each difference comes with a 95% interval.

## 7. Look up a residue or a pair

`af3_ensemble_query.py` brings together all that was measured on one residue. It reads the results, not the models, so the answer takes a few seconds. The results already have the real numbers, so `--start` is not needed.

```
python af3_ensemble_query.py 76 results_full --png
```

```
ASP 76 (chain A, pLDDT 94.1)
                                  results_full (1000)
Exposure
  relative ASA, %                           2.9 ± 7.0
  exposed (>25%), % of models                     4.6
Backbone
  region A, % of models                           5.0
  region B, % of models                          95.0
Salt bridges (4 A), % of models
  ARG 96                                         94.3   2.60 ± 0.04 A
Hydrogen bonds (relaxed), % of models
  N -> VAL 105 O                                 99.4   3.20 ± 0.06 A, 152 deg, strict in 13.4%
  ARG 96 NH* -> OD*                              94.3   2.60 ± 0.06 A, 169 deg, strict in 94.0%
```

(Some lines are left out here.) Asp76 is buried and forms a salt bridge with Arg96 in 94% of the models. In about 5%, it is exposed, in another backbone conformation, and has no salt bridge. Are these the same models? The next step answers that.

Two numbers show a pair, and two folders compare them:

```
python af3_ensemble_query.py 76 96 results_full
python af3_ensemble_query.py 76 96 results_full results_reduced
```

Without a residue, two folders list what differs most between them:

```
python af3_ensemble_query.py results_full results_reduced
```

To click on residues instead of writing these commands, use the [graphical interface](gui.md). It gives the same numbers, and can also split the ensemble and write PyMOL scripts, as in the next two steps.

## 8. Split the ensemble by an interaction

`--split 76 96` separates the models that have the Asp76–Arg96 salt bridge from those that do not, and lists what else differs:

```
python af3_ensemble_query.py results_full --split 76 96 --png
```

```
results_full, split by: ASP 76 - ARG 96 salt bridge (943 models with it, 57 without)

The 15 interactions that change most, % of models
  interaction                             with  without  difference
  salt bridge  ASP 76 - ARG 96           100.0      0.0    -100.0 *
  hydrophobic  MET 74 - VAL 92           100.0      0.0    -100.0 *
  hydrophobic  PRO 75 - LEU 97           100.0      0.0    -100.0 *
  hydrophobic  ALA 80 - VAL 105          100.0      0.0    -100.0 *
  hydrophobic  VAL 91 - TYR 118          100.0      0.0    -100.0 *
```

So the salt bridge does not come and go alone. In 57 models a whole group of contacts between residues 74 and 118 is lost with it. These 57 are exactly the models that stand apart from the main group in the map of step 4.

![What changes with the salt bridge](images/query_split.png)

*Left: the residues that change most, and what changes. Right: the interactions that change most, in the models with the bridge (black) and without it (orange).*

Now one residue in the two groups:

```
python af3_ensemble_query.py 82 results_full --split 76 96 --png
```

![Thr82 with and without the salt bridge](images/query_residue_split.png)

*Thr82 in the models with the salt bridge (black) and without it (orange). It is extended (region B) and mostly buried in all the models of the first group, and helical (region A) and exposed in the second.*

Do both groups come from several seeds? `--models` lists them, and writes their names in two files:

```
python af3_ensemble_query.py results_full --split 76 96 --models
```

The 57 models come from 19 different seeds of 100, so this is not one odd seed. The files can be given to `--only` of the measuring programs, to analyse one group alone:

```
python af3_ensemble_phipsi.py models/ --only query_out/results_full_A76-A96_salt_without.txt --start 30 -o results_without/phipsi
```

## 9. See it in PyMOL

```
python af3_ensemble_query.py 76 results_full --split 76 96 --pymol models/
pymol query_out/A76_results_full_split_A76-A96_salt.pml
```

![A typical model of each group in PyMOL](images/query_pymol.png)

*One typical model of each group, superposed: with the salt bridge (grey) and without it (orange). Dashed lines are the interactions of Asp76: salt bridge in vermillion, hydrogen bonds in blue. In the orange model, Arg96 has moved far to the left.*

The program chooses the model whose interactions and backbone are nearest to the average of its group. `--chimerax models/` does the same for ChimeraX.

## Where to go next

- [Reading the results](results.md): each plot and table, and what not to conclude from them.
- [Methods](methods.md): definitions, cutoffs and references, ready for a methods section.
- [Reference pages](../README.md#documentation): all the options and files of each program.
- [Problems and questions](troubleshooting.md).
