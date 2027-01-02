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
| [`af3_ensemble_plots.py`](docs/reference/af3_ensemble_plots.md) | draws the plots; used by the others |

**Scope:** the programs are designed for AlphaFold 3 and tested only on its models. How often a state is seen in an ensemble is not a thermodynamic population.
