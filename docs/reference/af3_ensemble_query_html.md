# af3_ensemble_query.html

[`af3_ensemble_query.py`](af3_ensemble_query.md) in a web browser: click a residue instead of writing a command. There is nothing to install.

[How to read the results](../results.md#one-residue-one-pair-one-split) · [All reference pages](../../README.md#documentation)

## Start

1. Save `af3_ensemble_query.html` and open it with a double-click.
2. Wait for "Ready" in the top right corner. The page downloads Python for the browser (about 35 MB the first time) from cdn.jsdelivr.net, so it needs the internet.
3. Under **Ensemble A**, choose the folder that holds the output folders of the measuring programs, such as `results_full`.

Your browser may ask whether to "upload" the files. This only lets the page read them; they are not sent anywhere.

**Dismiss** hides the warning at the top, and the browser remembers it. **⚠ Under development**, beside the title, shows it again.

## What you can do

| To see | Do this |
|---|---|
| one residue | click it on the sequence, or write `76` |
| a pair | Ctrl-click (⌘-click on macOS) the second residue, or write `76 96` |
| a range | Shift-click its last residue, or write `80-90` |
| two ensembles | choose a folder under **Ensemble B** |
| two groups of models | choose **Split ensemble A in two groups** |

**Settings** has the residue numbers (`--offset`, `--start`), `--change`, `--min` and `--top`.

The buttons under the results save the table (`.csv`), the figure (`.png`, `.svg`, `.pdf`) and the lists of models of a split. **PyMOL script** needs the models too: choose their folder under Ensemble A. The `.pml` holds the models that it shows, so it opens on any computer.

## Limits

- It looks up results; it does not measure the models. The measuring programs are still run in a terminal.
- There is no ChimeraX script; use `--chimerax` of `af3_ensemble_query.py`.
- It was tested in Chromium and Firefox on Linux, not in Safari.

## After a change to the programs

The page holds a copy of the programs. `python gui/build.py` makes it again.
