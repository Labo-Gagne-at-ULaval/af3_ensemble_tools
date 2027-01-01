# Problems and questions

## Messages

**`No module named 'scipy'`** (or `numpy`, `matplotlib`). The libraries are not installed for this Python. See [Installation](installation.md). If you made an environment, activate it first: `source .venv/bin/activate`.

**`No .cif or .pdb models found.`** The folder is wrong or empty. Give the folder that holds the models, or a glob in quotes, such as `"run1/*.cif"`.

**`... already holds results; choose another output folder, or add --overwrite.`** The program does not erase results by itself. Add `--overwrite` if you want to replace them.

**`...: atoms differ from those of ...`** The models are not all of the same protein, or some lack atoms. Put each construct in its own folder.

**`... backbone N have no hydrogen`**, followed by *The models must hold all their hydrogens*. You gave `af3_ensemble_hbonds.py` the models as AlphaFold 3 wrote them. Add the hydrogens first, with [`chimerax_addh_hbonds.py`](reference/chimerax_addh_hbonds.md), and give the `models_H/` folder.

**`The two ensembles were analysed with different settings (...)`** A comparison would mix the effect of the settings with that of the models. Analyse both again with the same ones.

**`The two ensembles do not have the same residues and numbering.`** Use the same `--start` or `--offset` for both. `--compare` needs the same construct on both sides. For constructs of different length, `af3_ensemble_query.py` compares the residues that have the same number.

**`--keep-interactions: ... of the ... models are not in ...`** The measurements were made on a part of the ensemble. Make them on all the models that you want to reduce.

**`... holds no seed-*_sample-* folder`** You gave `af3_ensemble_sort.py` the wrong folder. Give the one that AlphaFold 3 wrote for the job, which holds the `seed-..._sample-...` folders.

**`The name of the job was not found in ...`** The folder has neither `..._ranking_scores.csv` nor `..._model.cif`, from which the name is taken. Give it with `--job`.

**`... holds other files than ...`**, with `--overwrite`. `af3_ensemble_sort.py` replaces only its own results. There is something else in the output folder, and it will not erase it. Move those files, or choose another folder with `-o`.

**ChimeraX is not found.** Give its path with `--chimerax`, or see [Installation](installation.md#chimerax-for-the-hydrogen-bonds).

**`Options from af3_ensemble.toml: ...`** There is a [configuration file](configuration.md) in the folder where you started the program, and these options come from it. `--noconfig` ignores it.

Messages of the web page: see [the graphical interface](gui.md#problems).

## Questions

**How many models do I need?** The programs were made for 5 to 1000 models. With few of them, the percentages are coarse: with 5 models, the steps are 20 points.

**Which cutoffs should I use to select models?** There is no general answer, so `af3_ensemble_sort.py` has no default. Look at the [plot of the scores](results.md#scores-of-alphafold-3) first. A cutoff can [remove a rare conformation](reference/af3_ensemble_sort.md#selection). To have fewer models, prefer the [reduction](tutorial.md#4-reduce-the-ensemble).

**I have two jobs of the same protein.** Sort each one with its own `--name`. The programs recognise a model by its name.

**Too many models are kept.** Look at the [sweep](results.md#choosing-eps) and raise `--eps`. If one loop takes many shapes, give it its own threshold with `--flex-loops`. If floppy ends are measured, leave them out with `--measure-rmsd`.

**Many models are added back for rare interactions.** `--interaction-min-count 5` ignores what is seen in fewer than 5 models. By default everything is kept, because a rare state can be the right one.

**Does the reduced ensemble have the right proportions?** No, on purpose. See [What the numbers do not say](results.md#what-the-numbers-do-not-say).

**Why does the number of hydrogen bonds differ from that of another program?** Each program has its own limits. Compare the three definitions in `hbonds.csv`. Check also the length of the bonds to hydrogen: with N–H at 0.86 Å instead of 1.01 Å, [bonds are missed](methods.md#hydrogens).

**My protein has a tag.** For the measurements, `--exclude A:194-211` leaves it out. To do it in all the measurements, put it in the [configuration file](configuration.md). With `--keep-interactions`, the interactions of the residues left out are unknown, so they are not protected. This changes nothing when the tag is at a floppy end: the ends that are not measured by the RMSD are ignored anyway.

**How do I count a charged histidine?** Give `af3_ensemble_contacts.py` models with hydrogens in which this His is protonated on both nitrogens. See [Protonated histidines](reference/af3_ensemble_contacts.md#protonated-histidines).

**Can I use models from another program, or from molecular dynamics?** The files may be read, but the programs were made for AlphaFold 3 and tested only on its models.

**Can I analyse a complex?** Several chains are read, and interactions between chains are counted. Ligands and ions are ignored. The example of this documentation is a single chain, so check the first results on a complex by eye.

**How do I repeat an analysis exactly?** `run.log`, in each output folder, holds the date, the command and all that was printed. Keep the version of the programs too: `git log -1`.

## Reporting a problem

Open an issue on the [GitHub page](https://github.com/Labo-Gagne-at-ULaval/af3_ensemble_tools/issues) with the command, the full message, and the `run.log` if there is one.
