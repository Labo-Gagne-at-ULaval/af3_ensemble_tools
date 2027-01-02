# Documentation

**Start here**

- [Installation](installation.md)
- [Tutorial](tutorial.md): a whole analysis, step by step, with what the programs print
- [Graphical interface](gui.md): look up and compare the results in a web browser, without commands
- [Reading the results](results.md): every plot explained, and what not to conclude
- [Methods](methods.md): definitions, cutoffs, references, and a paragraph for a paper
- [Configuration file](configuration.md): change the default options, instead of typing them each time
- [Problems and questions](troubleshooting.md)

**Reference: options and files of each program**

| Program | Purpose |
|---|---|
| [`af3_ensemble_all.sh`](reference/af3_ensemble_all.md) | runs the others, one after the other |
| [`af3_ensemble_sort.py`](reference/af3_ensemble_sort.md) | ranks, renames and selects the models of an AlphaFold 3 job |
| [`chimerax_addh_hbonds.py`](reference/chimerax_addh_hbonds.md) | adds hydrogens with ChimeraX |
| [`af3_ensemble_hbonds.py`](reference/af3_ensemble_hbonds.md) | hydrogen bonds |
| [`af3_ensemble_contacts.py`](reference/af3_ensemble_contacts.md) | salt bridges and hydrophobic interactions |
| [`af3_ensemble_asa.py`](reference/af3_ensemble_asa.md) | solvent accessible surface area |
| [`af3_ensemble_phipsi.py`](reference/af3_ensemble_phipsi.md) | backbone angles |
| [`af3_ensemble_plddt.py`](reference/af3_ensemble_plddt.md) | pLDDT of the models and of the residues, which residues to leave out, and RMSF of the best and worst ranked models |
| [`af3_ensemble_dedup.py`](reference/af3_ensemble_dedup.md) | reduces the ensemble |
| [`af3_ensemble_query.py`](reference/af3_ensemble_query.md) | looks up and compares results |
| [`af3_ensemble_query.html`](gui.md) | the same in a web browser, on Windows, macOS or Linux, with nothing to install |
| [`af3_ensemble_update_config.py`](reference/af3_ensemble_update_config.md) | brings a configuration file written for an earlier version up to date |
| [`af3_ensemble_plots.py`](reference/af3_ensemble_plots.md) | draws the plots; used by the others |

**Scope:** the programs are designed for AlphaFold 3 and tested only on its models. How often a state is seen in an ensemble is not a thermodynamic population.

