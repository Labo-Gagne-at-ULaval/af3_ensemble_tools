# af3_ensemble_tools

Tools to describe, analyse, reduce and compare ensembles of AlphaFold 3 models of a protein.

> [!WARNING]
> **Software under development.** The options, the output files and the calculations can still change from one version to the next. Check important results independently before you rely on them.
>
> - The tools were tested against similar software and closely reproduce its results: ChimeraX for hydrogen bonds, FreeSASA for solvent exposure and MDTraj for backbone angles ([details](docs/methods.md)).
> - They are currently being put into production for a research project.
> - Please do not hesitate to submit bugs and suggestions on the [issues page](https://github.com/Labo-Gagne-at-ULaval/af3_ensemble_tools/issues).

AlphaFold 3 can give hundreds of models of the same protein. Most are nearly identical, and a few are not. These programs

- **sort** the files that AlphaFold 3 wrote: rank the models, give them short names, and set aside those below your cutoffs;
- **measure** each model: hydrogen bonds, salt bridges, hydrophobic interactions, solvent exposure and backbone angles;
- **reduce** the ensemble to the fewest models that still represent all of them;
- **compare** two ensembles, or two groups of models within one;
- **look up** all that is known on a residue or a pair, in a table, a plot or PyMOL.

They run from the terminal, and write tables (`.csv`) and plots.

![The programs and the order in which they are used](docs/images/method_workflow.png)

## Examples

1000 models of a protein of 182 residues:

| | |
|---|---|
| [![Map of the ensemble](docs/images/dedup_map.png)](docs/results.md#map) | [![Hydrophobic network](docs/images/hydrophobic_network.png)](docs/results.md#hydrophobic_network) |
| **Reduction.** Each point is a model. 144 models represent the 1000. | **Hydrophobic interactions.** Which residues hold together. |
| [![Residues with several conformations](docs/images/ramachandran_variable.png)](docs/results.md#ramachandran_variable) | [![Two groups of models](docs/images/query_residue_split.png)](docs/tutorial.md#8-split-the-ensemble-by-an-interaction) |
| **Backbone angles.** The residues with several conformations. | **Two groups of models.** One residue, when a salt bridge is formed (black) and when it is not (orange). |

[All the plots, explained](docs/results.md)

## Quick start

```
git clone https://github.com/Labo-Gagne-at-ULaval/af3_ensemble_tools.git
cd af3_ensemble_tools
pip install -r requirements.txt
```

Start from the output folder of an AlphaFold 3 job, here `af3_job/`. This copies its models under short names, in a folder named `models/`:

```
python af3_ensemble_sort.py af3_job/ -o sorted --discard-ions
ln -s sorted/selected models
```

`--discard-ions` removes the ions from the scores; leave it out if the job has none. If your models (`.cif`) are already in one folder, name it `models/` and skip this step. Then:

```
# measure (the hydrogen bonds need hydrogens, added by ChimeraX)
python chimerax_addh_hbonds.py  models
python af3_ensemble_hbonds.py   models_H/ -o results_full/hbonds   --png
python af3_ensemble_contacts.py models/   -o results_full/contacts --png
python af3_ensemble_asa.py      models/   -o results_full/asa      --png
python af3_ensemble_phipsi.py   models/   -o results_full/phipsi   --png
python af3_ensemble_plddt.py    models/   -o results_full/plddt    --png

# reduce, without losing any measured interaction
python af3_ensemble_dedup.py models/ --keep-interactions results_full -o reduced

# all that was found on residue 47
python af3_ensemble_query.py 47 results_full
```

Or all of it with one command, which also measures the reduced ensemble and compares the two:

```
./af3_ensemble_all.sh models --png --reduce
```

If you add the hydrogens with another program than ChimeraX, **the bonds to hydrogen must have their nuclear length (N–H about 1.01 Å)**: see [Hydrogens](docs/methods.md#hydrogens).

If your protein does not start at residue 1, add for example `--start 30` to the commands that read the models. To set such options once for a whole folder, use a [configuration file](docs/configuration.md). `--help` lists the options of each program.

## Documentation

**Start here**

- [Installation](docs/installation.md)
- [Tutorial](docs/tutorial.md): a whole analysis, step by step, with what the programs print
- [Graphical interface](docs/gui.md): look up and compare the results in a web browser, without commands
- [Reading the results](docs/results.md): every plot explained, and what not to conclude
- [Methods](docs/methods.md): definitions, cutoffs, references, and a paragraph for a paper
- [Configuration file](docs/configuration.md): change the default options, instead of typing them each time
- [Problems and questions](docs/troubleshooting.md)

**Reference: options and files of each program**

| Program | Purpose |
|---|---|
| [`af3_ensemble_all.sh`](docs/reference/af3_ensemble_all.md) | runs the others, one after the other |
| [`af3_ensemble_sort.py`](docs/reference/af3_ensemble_sort.md) | ranks, renames and selects the models of an AlphaFold 3 job |
| [`chimerax_addh_hbonds.py`](docs/reference/chimerax_addh_hbonds.md) | adds hydrogens with ChimeraX |
| [`af3_ensemble_hbonds.py`](docs/reference/af3_ensemble_hbonds.md) | hydrogen bonds |
| [`af3_ensemble_contacts.py`](docs/reference/af3_ensemble_contacts.md) | salt bridges and hydrophobic interactions |
| [`af3_ensemble_asa.py`](docs/reference/af3_ensemble_asa.md) | solvent accessible surface area |
| [`af3_ensemble_phipsi.py`](docs/reference/af3_ensemble_phipsi.md) | backbone angles |
| [`af3_ensemble_plddt.py`](docs/reference/af3_ensemble_plddt.md) | pLDDT of the models and of the residues, which residues to leave out, and RMSF of the best and worst ranked models |
| [`af3_ensemble_dedup.py`](docs/reference/af3_ensemble_dedup.md) | reduces the ensemble |
| [`af3_ensemble_query.py`](docs/reference/af3_ensemble_query.md) | looks up and compares results |
| [`af3_ensemble_query.html`](docs/gui.md) | the same in a web browser, on Windows, macOS or Linux, with nothing to install |
| [`af3_ensemble_update_config.py`](docs/reference/af3_ensemble_update_config.md) | brings a configuration file written for an earlier version up to date |
| [`af3_ensemble_plots.py`](docs/reference/af3_ensemble_plots.md) | draws the plots; used by the others |

**Scope:** the programs are designed for AlphaFold 3 and tested only on its models. How often a state is seen in an ensemble is not a thermodynamic population.

## Citing

There is no paper yet. Please cite this repository:

> Stéphane M. Gagné, Université Laval, Québec, Canada. *af3_ensemble_tools*. https://github.com/Labo-Gagne-at-ULaval/af3_ensemble_tools

## Credits

- **Project management, design:** Stéphane M. Gagné
- **Coding:** mainly Claude, with minor contributions by Stéphane M. Gagné
- **Testing:** Stéphane M. Gagné, Sarah Roy and Claude

## Licence

The programs are released under the [MIT License](LICENSE). The licence covers the programs only. AlphaFold 3 models are subject to Google's [output terms of use](https://github.com/google-deepmind/alphafold3/blob/main/OUTPUT_TERMS_OF_USE.md), which restrict commercial use.

This is an independent project, not affiliated with or endorsed by Google DeepMind.
