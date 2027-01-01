# The graphical interface

`af3_ensemble_query.html` is a web page that looks up your results: click a residue, and see its exposure, its backbone angles and all its interactions. It also compares two ensembles, or two groups of models. It keeps a list of all the ensembles of a project, and a project can be saved and opened again. It gives the same numbers as [`af3_ensemble_query.py`](reference/af3_ensemble_query.md), without a command to write.

There is nothing to install, so a colleague on Windows or macOS who does not use the terminal can explore the results too.

- [Before you start](#before-you-start)
- [Start](#start)
- [The page](#the-page)
- [Choose residues](#choose-residues)
- [The list of ensembles](#the-list-of-ensembles)
- [Save a project, and come back to it](#save-a-project-and-come-back-to-it)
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

- **a project folder**: one folder that holds the results of all your ensembles, and if possible their models. Each ensemble is a folder that holds the output folders of the measuring programs:

  ```
  tLRAT/
    models_H/
    results_full/
      asa/
      contacts/
      hbonds/
      phipsi/
      plddt/         (not used by the page)
    results_reduced/
      asa/
      ...
  ```

  The names do not matter, and some results can be missing. The output folders of several ensembles can also be side by side, if their names tell them apart: `hb_full`, `asa_full`, `hb_reduced`, `asa_reduced`. To work on another computer, copy the project folder there. The plots in it are not needed;
- **the page**: `af3_ensemble_query.html`, in the main folder of the programs. This one file is enough. To get it alone, open [the file on GitHub](../af3_ensemble_query.html) and press the download button (*Download raw file*);
- **a recent browser and the internet**. Chrome and Edge are the best choice: they can save files in the project folder, and remember it. Firefox works too, but the folder must be chosen again at each visit. The page downloads Python for the browser from cdn.jsdelivr.net, about 35 MB the first time.

## Start

1. Double-click `af3_ensemble_query.html`. It opens in your browser.
2. Wait for **Ready**, in the top right corner. It takes longer the first time.
3. Press **Open project folder…** and choose the folder that holds your ensembles, here `tLRAT`. The page finds the results in it and lists the ensembles on the left. The folder of a single ensemble works too.

The browser may ask whether to "upload" the files, or to let the page "view" them. This only lets the page read them: **your results stay on your computer**.

The page then shows an overview of the first ensemble: the sequence, the interactions that vary most from one model to another, and the results that it has read, with their settings.

The warning at the top says that the software is under development. **Dismiss** hides it, and **⚠ Under development**, beside the title, shows it again.

## The page

![The page, with Asp76 chosen](images/gui_page.png)

*Asp76 in the full ensemble of 1000 models.*

1. **The project**: its name, and **Save**. Below, **Open…** opens another project folder, **Add folder…** adds the ensembles of one more folder, and **Define…** makes an ensemble from results that you choose one by one.
2. **The ensembles**, with their number of models: [explained below](#the-list-of-ensembles).
3. **Settings**: what is shown, residue numbers and limits, [explained below](#settings).
4. **What to look at**: one ensemble, two ensembles, or two groups of models of ensemble A. Changing the ensemble keeps the question.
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

## The list of ensembles

| To | Do |
|---|---|
| look at an ensemble | click its name, or its **A** |
| compare A with another ensemble | press the **B** of that one; press it again to stop |
| exchange A and B | **A ⇄ B** |
| go through the ensembles one by one | click a name, then use the ↑ and ↓ keys |
| find one in a long list | write a part of its name in **Filter by name**, shown when there are more than 12 |
| rename it | double-click its name, or press ✎ |
| change its results or its models, or remove it | press ✎ |

**The question stays the same** when you change the ensemble, so you can look at one residue in all of them, one click after the other. The Back button of the browser also returns to the earlier ensembles.

The page reads each ensemble when you first choose it, which takes a few seconds, and the others while you look at the results. It keeps up to 12 000 models in memory. Beyond that, the ensembles that you used least recently are read again when you need them.

The page looks for **the models** too, by their names, and prefers those with hydrogens. It uses them only for PyMOL.

## Save a project, and come back to it

Write a name at the top left and press **Save**. This makes the file `NAME.af3project.json` in the project folder, with:

- the ensembles: their names, and the folders of their results and of their models;
- the folder where files are saved, and the other settings;
- the ensembles and the question that are on the screen.

It does not hold the results themselves. The dot in **Save •** means that something is not saved yet.

To come back:

- **With a bookmark.** After **Save**, the address of the page is that of the project. Bookmark it (Ctrl-D, or ⌘-D). The bookmark opens the page with one button, **Open "NAME"**.
- **From the list of recent projects**, on the first page.
- **With the project file**, also on another computer or in another browser: press **Open project folder…** and choose *the folder that holds it*. A browser does not let a page find the results from the file alone.

Chrome and Edge ask whether the page may see the folder again; choose **Allow**. Firefox and Safari do not let a page remember a folder, so choose it again.

The paths in the file are relative to its folder. You can move or copy the whole project folder, or give it to a colleague. When ensembles are in a folder outside it, the page may ask you to open that one too.

With Firefox and Safari, **Save** downloads the project file: move it to the project folder.

## Compare two ensembles

Press **B** beside a second ensemble, for example `results_reduced`. **Compare A and B** is then selected, and the page lists the residues and the interactions that differ most. The sequence is coloured by the largest change of each residue, from white (none) to vermillion (100 points).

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

The buttons are under the results. With Chrome and Edge, once the project is saved, the files go to the folder `query_out` of the project folder; [Settings](#settings) changes it. The browser asks once whether the page may edit files there. A file is never replaced: a number is added to the name. In the other cases, the files go to the download folder of your browser.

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

1. If the models are in the project folder, there is nothing to do. If not, press **Add folder…** and choose the folder of the `.cif` or `.pdb` files. To see which models an ensemble uses, or to choose others, press ✎.
2. Choose a residue or a pair, or compare, or split. The overview has no PyMOL script.
3. Press **PyMOL script**, and open the `.pml` file in [PyMOL](https://pymol.org).

![A typical model of each group](images/query_pymol.png)

*Asp76, with the split above: one typical model of each group, superposed, with the salt bridge (grey) and without it (orange). Dashed lines are the interactions of Asp76: salt bridge in vermillion, hydrogen bonds in blue.*

The page writes the names of the models that it chose. They are inside the `.pml`, which therefore opens on any computer, without the folder of models.

## Settings

| Setting | Use |
|---|---|
| **Show** tables, figure | hides what you do not need. Without the figure, the page answers faster |
| **Residue numbers: add this to all numbers** | when the results have the numbers of the AlphaFold 3 files and not those of your protein. With 29, residue 1 becomes 30. Same as `--offset` |
| **or: number of the first residue** | the same, by giving the number of the first residue: `30`, or `A:30,B:5` for two chains. Same as `--start` |
| **A change is large from** | the limit for highlighting a change, in points (10) |
| **hide interactions in fewer than** | on the page of one residue, leaves out the rarest interactions (1% of the models). 0 shows all |
| **Rows in the lists** | how many residues and interactions are listed (15) |
| **Save files in this folder** | where files go in the project folder (`query_out`) |

The settings are saved with the project.

Leave both residue numbers empty if the measuring programs were already run with `--start` or `--offset`. They apply to all the ensembles of the project.

The page does not read the [configuration file](configuration.md).

## Problems

**"Python could not be loaded."** The page needs the internet, and access to cdn.jsdelivr.net, which some institutions block. Check both, then reload the page.

**"Unexpected token '/', "/\*SCRIPTS\*/" is not valid JSON".** You opened `gui/page.template`, which is only a part of the page. Open `af3_ensemble_query.html`, in the main folder.

**"This folder holds no results of the measuring programs."** Choose the folder that contains their output folders, or a folder above it, not the folder of the models.

**"This folder holds only comparisons of two ensembles, not the results of one."** You chose the output of `--compare`. Choose the results of each ensemble: the page compares them itself.

**An ensemble is missing from the list, or its results are mixed with those of another.** Press ✎ and choose its results in the lists, or **Define…** to make it yourself.

**"Can't open this folder because it contains system files."** Chrome and Edge refuse your home folder, and some others, as a whole. Choose a folder inside it.

**The name of an ensemble is crossed out.** Its folder is not open, or was moved. Hold the pointer on the name to read why.

**"There is no residue 5; the results have A:30 to 211."** The message gives the numbers that exist. If they are not yours, change them in **Settings**.

**Compare A and B cannot be selected.** The project has a single ensemble. Press **Add folder…**.

**PyMOL script is grey.** The page did not find the models of this ensemble: see [PyMOL](#see-it-in-pymol).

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
