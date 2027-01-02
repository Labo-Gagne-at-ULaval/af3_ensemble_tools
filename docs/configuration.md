# Configuration file

A file named `af3_ensemble.toml` changes the default options of the programs, so that you do not type them each time. Every program looks for it **in the folder where you start it**. Copy it from one ensemble to the next, and change what differs.

```toml
[shared]
start = 30
exclude = "A:194-211"
title = "tLRAT"
png = true

[contacts]
salt-cutoff = 4.0

[asa]
exposed = 25
```

With this file, `python af3_ensemble_asa.py models/` does the same as

```
python af3_ensemble_asa.py models/ --start 30 --exclude A:194-211 --title tLRAT --png --exposed 25
```

and it begins by printing what it took from the file, which is also kept in `run.log`:

```
Options from af3_ensemble.toml: start 30, exclude A:194-211, title tLRAT, png true, exposed 25
```

[`af3_ensemble_example.toml`](../af3_ensemble_example.toml) lists all the options, with their defaults. Copy it under the name `af3_ensemble.toml`, and remove the `#` in front of those that you want to change.

## After an update of the programs

New versions add options. To have them in a file that you already use, run this in its folder:

```
python af3_ensemble_update_config.py
```

Your values and your own comments are kept, the new options are added with a `#`, and the earlier file stays beside as `af3_ensemble.toml.bak`. [Details](reference/af3_ensemble_update_config.md).

## Writing it

- An option has its command line name, without the dashes: `--salt-cutoff 4.0` becomes `salt-cutoff = 4.0`.
- Text goes between straight quotes: `exclude = "A:194-211"`.
- An option without a value is `true` or `false`: `png = true`.
- A line that begins with `#` is ignored.

A misspelt option or section stops the program with a message, rather than being ignored.

## Sections

| Section | For |
|---|---|
| `[shared]` | all the programs that have the option. It takes `start` or `offset`, `exclude`, `title`, `png`, `svg`, `pdf` and `threads` |
| `[sort]` | `af3_ensemble_sort.py` |
| `[hbonds]`, `[contacts]`, `[asa]`, `[phipsi]`, `[plddt]`, `[dedup]`, `[query]` | `af3_ensemble_hbonds.py`, and so on |
| `[chimerax_addh_hbonds]` | `chimerax_addh_hbonds.py` |
| `[all]` | `af3_ensemble_all.sh` |

An option of `[shared]` can also be in the section of a program, which then wins for that program.

What a single run does is given on the command line only: the models, `--compare`, `--only`, `--names`, `--check`, `--distance`, `--suggest`, `--sweep`, `--split`, `--models`, `--pymol`, `--chimerax` of the query program, `--every`, `--dry-run`, and `--overwrite`.

## For one run

**The command line always wins.**

| To | Type |
|---|---|
| use another value | the option, as usual: `--exposed 20`. `--offset` also replaces `start`, and the reverse |
| turn off an option without a value | `--no` and its name: `--nopng`, `--nosvg`, `--nopdf`, `--nohis`, `--nodiscard-ions`, `--nocsv`, ... |
| remove a text | an empty one: `--exclude ""` |
| use another file | `--config other.toml` |
| ignore the file | `--noconfig` |

Each plot format is an option of its own. With `png = true` in the file, `--svg` writes both formats, and `--svg --nopng` only SVG.

`[all]` holds only the folders of `af3_ensemble_all.sh`: `results`, `results-reduced`, `comparison` and `out`. The programs that it starts each read their own section. There, `out` gives the name of a folder inside `results_full/`: see [Names of the folders](reference/af3_ensemble_all.md#names-of-the-folders).

## What is not used

When a program does not use an option of the file, it says so: `(not used here: exclude)`.

- **`exclude` has no effect on `af3_ensemble_dedup.py`**, which has no such option. Its own are `core` and `measure-rmsd`, and it leaves out the floppy chain ends by itself.
- **`af3_ensemble_query.py` does not use `start` and `offset` of `[shared]`**: it reads results, which are already renumbered. If yours are not, put `start` in `[query]`.
- **With `--compare`**, only the output folder, the title, the plot formats and the number of processes are used. The rest concerns the models.
- **With `--suggest`**, `core` and `measure-rmsd` are ignored, as they are what is looked for.

`af3_ensemble_query.py` draws a plot for each question when a format is in the file. A plot that exists already is left as it is, unless you add `--overwrite`. To have plots only from the other programs, add `png = false` to `[query]`.

The [graphical interface](gui.md), `af3_ensemble_query.html`, does not read the file.
