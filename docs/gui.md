# The graphical interface

`af3_ensemble_query.html` is a web page that looks up your results: click a residue, and see its exposure, its backbone angles and all its interactions. It also compares two ensembles, or two groups of models. It gives the same numbers as [`af3_ensemble_query.py`](reference/af3_ensemble_query.md), without a command to write.

There is nothing to install, so a colleague on Windows or macOS who does not use the terminal can explore the results too.

- [Before you start](#before-you-start)
- [Start](#start)
- [The page](#the-page)
- [Choose residues](#choose-residues)
- [Compare two ensembles](#compare-two-ensembles)
- [Split an ensemble in two groups](#split-an-ensemble-in-two-groups)
- [Save the results](#save-the-results)
- [See it in PyMOL](#see-it-in-pymol)
- [Settings](#settings)
- [Problems](#problems)
- [Limits](#limits)

## Before you start

The page **looks up results; it does not measure the models**. The measuring programs must be run first, in a terminal: see the [tutorial](tutorial.md), or run them all with [`af3_ensemble_all.sh`](reference/af3_ensemble_all.md).

You need:

- **the results folder**: the one that holds the output folders of the measuring programs, such as `results_full`:

  ```
  results_full/
    asa/
    contacts/
    hbonds/
    phipsi/
  ```

  The names do not matter, and some can be missing. To work on another computer, copy this folder there. The plots in it are not needed;
- **the page**: `af3_ensemble_query.html`, in the main folder of the programs. This one file is enough. To get it alone, open [the file on GitHub](../af3_ensemble_query.html) and press the download button (*Download raw file*);
- **a recent browser and the internet**. The page downloads Python for the browser from cdn.jsdelivr.net, about 35 MB the first time.

## Start

1. Double-click `af3_ensemble_query.html`. It opens in your browser.
2. Wait for **Ready**, in the top right corner. It takes longer the first time.
3. Under **Ensemble A**, press **Choose results folder…** and choose the results folder.

The browser may ask whether to "upload" the files. This only lets the page read them: **your results stay on your computer**.

The page then shows an overview: the sequence, the interactions that vary most from one model to another, and the results that it has read, with their settings.

The warning at the top says that the software is under development. **Dismiss** hides it, and **⚠ Under development**, beside the title, shows it again.

## The page

![The page, with Asp76 chosen](images/gui_page.png)

*Asp76 in the full ensemble of 1000 models.*

1. **Ensemble A**: the results to look at. Below, the number of models and what was found. You can change the name that is written in the tables and figures.
2. **Ensemble B**: a second ensemble, to compare.
3. **Settings**: residue numbers and limits, [explained below](#settings).
4. **What to look at**: one ensemble, two ensembles, or two groups of models of ensemble A.
5. **Residues**: what you clicked, or what you write. **Whole protein** goes back to the overview.
6. **The sequence**. The darker a residue, the higher its value. **Colour** chooses the value: relative ASA, entropy of the backbone angles, or the number of interactions of each type per model. Hold the pointer on a residue to read its value.
7. **The table**. The percentages are percentages of the models. Lines with an orange bar, above it, are remarks, for example about rare interactions that are not shown.
8. **The figure**, which shows the same values. There is none for the overview.
9. **The files to save**, [explained below](#save-the-results).

The dots give the type of interaction: vermillion for a salt bridge, blue for a hydrogen bond, green for a hydrophobic interaction. Names in blue are links: **Arg96** opens the pair Asp76–Arg96. The Back button of the browser returns to the earlier question.

In this example, Asp76 is buried and forms a salt bridge with Arg96 in 94.3% of the models, at 2.60 ± 0.04 Å. [Reading the results](results.md#one-residue-one-pair-one-split) explains each kind of line and figure.

> A percentage of models is not a population. See [What the numbers do not say](results.md#what-the-numbers-do-not-say).

## Choose residues

| To see | Click | Or write, then **Show** |
|---|---|---|
| one residue | the residue | `76`, `D76`, `ASP76` or `A:76` |
| the interactions of a pair | the first residue, then the second with Ctrl (⌘ on macOS) | `76 96` |
| a range, one line per residue | the first residue, then the last with Shift | `80-90` |
| several residues, one line each | each of the others with Ctrl (⌘) | `47,49,60-65` |
| the whole protein | **Whole protein** | nothing |

Without a chain, a number is that of the first chain that has it.

## Compare two ensembles

Under **Ensemble B**, choose a second results folder, for example `results_reduced`. **Compare A and B** is then selected, and the page lists the residues and the interactions that differ most. The sequence is coloured by the largest change of each residue, from white (none) to vermillion (100 points).

Click a residue to compare it:

![Asp76 in two ensembles](images/gui_compare.png)

*Asp76 in the full ensemble (1000 models) and in the reduced one (144). The salt bridge with Arg96 is in 94.3% of the models of the first and 60.4% of the second: a difference of −33.9 points. This is expected, because the reduction removes near-identical models and keeps the rare ones.*

- **difference** is B minus A.
- **Highlighted lines** are large changes: 10 points or more, 30° for a mean angle, 0.5 for an entropy.
- **95% interval** is added when the two ensembles have no model in common. A line is then highlighted only if its interval also excludes 0.

Both ensembles must use the same residue numbers.

## Split an ensemble in two groups

What else changes when a salt bridge is lost? Select **Split ensemble A in two groups**, say what separates the models, and press **Show**:

| Models where | Write |
|---|---|
| **two residues interact** | both residues. The list beside chooses the type of interaction; at first it is the salt bridge if there is one, else the hydrogen bonds, else the hydrophobic interaction |
| **a residue is in a phi/psi region** | the residue, and the region: A (helix), B (strand), G (left-handed) or E (extended, positive phi) |
| **a residue is exposed** | the residue |

![The models with and without the salt bridge Asp76–Arg96](images/gui_split.png)

*The 943 models with the salt bridge Asp76–Arg96, against the 57 without it. The sequence shows where the two groups differ, mostly between residues 74 and 105. The first table lists the residues that change most, the second the interactions: several hydrophobic interactions and hydrogen bonds are lost together with the salt bridge.*

In the table of residues:

| Column | Meaning |
|---|---|
| largest change, points | what changes most for this residue, and by how much, in % of models |
| phi/psi region | the percentage of models that would have to change region for the two groups to be alike |
| relative ASA, entropy | the difference of their means, and of their entropies |
| interactions ≥ 10 | how many of its interactions change by 10 points or more |

While the split is on, click a residue to see it in both groups. **Whole protein** returns to the list, and **One ensemble** ends the split.

The residues that define the groups and those that you look at are two separate things: the first go in the small boxes, the second in the long one.

## Save the results

The buttons are under the results. The files go to the download folder of your browser.

| Button | File |
|---|---|
| **Save table (CSV)** | the table, for Excel, LibreOffice, R or Python. The list of what differs most gives two files, `..._residues.csv` and `..._interactions.csv`, with all the residues and interactions, not only the first 15 |
| **Figure PNG**, **SVG**, **PDF** | the figure, with the title that you write beside. PNG for a slide, SVG or PDF for a paper |
| **PyMOL script** | typical models with their interactions, [see below](#see-it-in-pymol) |
| **Lists of models** | after a split: the names of the models of each group, in two text files. `--only` of the measuring programs reads them |

The names say what was asked, for example `A76_results_full_split_A76-A96_salt.png`. The browser may ask for permission the first time that two files are saved together.

**The same on the command line**, at the bottom, gives the command of `af3_ensemble_query.py` that answers the same question. It is useful for a lab notebook, or to repeat it on other ensembles.

## See it in PyMOL

The results do not hold the structures, so the page needs the models for this:

1. Under **Ensemble A**, press **Choose models…** and choose the folder of the `.cif` or `.pdb` files. When you compare two ensembles and the models of B are in another folder, choose that one under **Ensemble B** too.
2. Choose a residue or a pair, or compare, or split. The overview has no PyMOL script.
3. Press **PyMOL script**, and open the `.pml` file in [PyMOL](https://pymol.org).

![A typical model of each group](images/query_pymol.png)

*Asp76, with the split above: one typical model of each group, superposed, with the salt bridge (grey) and without it (orange). Dashed lines are the interactions of Asp76: salt bridge in vermillion, hydrogen bonds in blue.*

The page writes the names of the models that it chose. They are inside the `.pml`, which therefore opens on any computer, without the folder of models.

## Settings

| Setting | Use |
|---|---|
| **Residue numbers: add this to all numbers** | when the results have the numbers of the AlphaFold 3 files and not those of your protein. With 29, residue 1 becomes 30. Same as `--offset` |
| **or: number of the first residue** | the same, by giving the number of the first residue: `30`, or `A:30,B:5` for two chains. Same as `--start` |
| **A change is large from** | the limit for highlighting a change, in points (10) |
| **hide interactions in fewer than** | on the page of one residue, leaves out the rarest interactions (1% of the models). 0 shows all |
| **Rows in the lists** | how many residues and interactions are listed (15) |

Leave both residue numbers empty if the measuring programs were already run with `--start` or `--offset`. They apply to both ensembles.

The page does not read the [configuration file](configuration.md).

## Problems

**"Python could not be loaded."** The page needs the internet, and access to cdn.jsdelivr.net, which some institutions block. Check both, then reload the page.

**"Unexpected token '/', "/\*SCRIPTS\*/" is not valid JSON".** You opened `gui/page.template`, which is only a part of the page. Open `af3_ensemble_query.html`, in the main folder.

**"This folder holds no results of ..."** Choose the folder that contains the output folders of the measuring programs, not the folder of the models.

**"This folder holds only comparisons of two ensembles, not the results of one."** You chose the output of `--compare`. Choose the results of each ensemble, under A and B: the page compares them itself.

**"This folder holds several results."** The folder holds more than one ensemble. Choose the right one in each list, then press **Read these**; or choose a folder that holds only one.

**"There is no residue 5; the results have A:30 to 211."** The message gives the numbers that exist. If they are not yours, change them in **Settings**.

**Compare A and B cannot be selected.** Choose a folder under Ensemble B first.

**PyMOL script is grey.** Choose the models first, under Ensemble A.

For anything else, open an issue on the [GitHub page](https://github.com/Labo-Gagne-at-ULaval/af3_ensemble_tools/issues) with the message and the name of your browser.

## Limits

- It does not measure the models.
- It makes no ChimeraX script; use `--chimerax` of [`af3_ensemble_query.py`](reference/af3_ensemble_query.md#scripts-for-pymol-and-chimerax).
- It was tested in Chromium and Firefox on Linux. **It has not been tested in Safari, nor on a real macOS or Windows computer.**

## If you change the programs

The page holds a copy of the programs. After a change, make it again, or it keeps the old version:

```
python gui/build.py            # makes af3_ensemble_query.html
python gui/build.py --check    # tells whether it is up to date
```

---

[Reading the results](results.md) · [Tutorial](tutorial.md) · [All the documentation](../README.md#documentation)
