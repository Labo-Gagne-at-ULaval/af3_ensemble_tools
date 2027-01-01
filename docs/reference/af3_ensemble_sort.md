# af3_ensemble_sort.py

Takes the output folder of an AlphaFold 3 job, ranks the models, gives them short names that carry their scores, and separates those that reach your cutoffs from the others. The result is ready for the other programs.

[Method](../methods.md#scores-of-alphafold-3) · [How to read the plot](../results.md#scores-of-alphafold-3) · [All reference pages](../../README.md#documentation)

```
python af3_ensemble_sort.py af3_job/ --discard-ions --dry-run                                   # only show the result
python af3_ensemble_sort.py af3_job/ --discard-ions                                             # rank and rename all the models
python af3_ensemble_sort.py af3_job/ --ranking-score 0.80 --ptm 0.70 --iptm 0.80 --plddt 75 --png   # with cutoffs, and a plot
```

## Input

The folder that AlphaFold 3 wrote for **one** job (`af3_job/` above stands for yours):

```
af3_job/
├── tLRAT_model.cif
├── tLRAT_ranking_scores.csv
├── seed-1_sample-0/
│   ├── tLRAT_seed-1_sample-0_model.cif
│   ├── tLRAT_seed-1_sample-0_confidences.json
│   └── tLRAT_seed-1_sample-0_summary_confidences.json
├── seed-1_sample-1/
└── ...
```

- **The name of the job**, here `tLRAT`, is taken from `tLRAT_ranking_scores.csv`.
- **Keep `tLRAT_ranking_scores.csv` in the folder.** It has the ranking scores with all their decimals. Without it, the program uses the rounded ones, and models with the same rounded score can be ranked in another order.
- The older files of AlphaFold 3, without the name of the job (`model.cif`), are also read.

The files of AlphaFold 3 are copied, never changed.

## Options

| Option | Purpose |
|---|---|
| `-o FOLDER` | output folder (default: the name of the job followed by `_models`, e.g. `tLRAT_models`) |
| `--overwrite` | replace the results of an earlier run in that folder. Without it, the program stops rather than erase them |
| `-n`, `--dry-run` | write nothing, only show how the models would be sorted |
| `--name TEXT` | how the new names begin (default: the name of the job) |
| `--naming scores` | what the names hold: `scores` (default) or `seed`, see [Names](#names) |
| `--job TEXT` | the name of the job, when it is not found by itself |
| `--ranking-score MIN` | lowest `ranking_score` of a selected model |
| `--ptm MIN`, `--iptm MIN` | lowest pTM and ipTM, 0 to 1 |
| `--plddt MIN` | lowest global pLDDT, 0 to 100 |
| `--discard-ions` | remove the ions from the scores, see [Ions](#ions) |
| `--png`, `--svg`, `--pdf` | write the plot in this format; several can be given. Without them there is no plot |
| `--nopng`, `--nosvg`, `--nopdf`, `--nodiscard-ions` | turn the option off, when the [configuration file](../configuration.md) asks for it |
| `--title TEXT` | title on top of the plot, in quotes |
| `--threads N` | number of processes (default: all cores, 8 at most; Linux only) |
| `--config FILE`, `--noconfig` | use another [configuration file](../configuration.md) than `af3_ensemble.toml`, or none |

There is no `--start` or `--offset`: the models are copied with the residue numbers of AlphaFold 3. Give `--start` to the programs that read them afterwards.

## Selection

A model is selected when it reaches **all** the cutoffs given. There are no default cutoffs: a score without one is not used, and without any, all the models are selected.

- **Clashes.** A model with a `ranking_score` below 0 is always discarded, whatever the cutoffs. AlphaFold 3 takes 100 off the score of a model with a clash (`has_clash`), so this is how such models are recognised. If a score is negative without a clash, the program warns you, because this should not happen.
- **No ipTM.** A single chain has no ipTM, so this cutoff is not applied to it.

**A cutoff can remove a rare conformation.** In the example, 57 models of 1000 have a [conformation of their own](../tutorial.md#8-split-the-ensemble-by-an-interaction). With `--discard-ions --ranking-score 0.80 --ptm 0.70 --plddt 75`, 44 models are discarded, and all 44 are among these 57. Sort without cutoffs first, and look at what the discarded models are before you leave them out. To have fewer models without losing conformations, use [`af3_ensemble_dedup.py`](af3_ensemble_dedup.md).

## Names

| `--naming` | The name holds | Example |
|---|---|---|
| `scores` (default) | rank, seed, sample and scores | `tLRAT_0001_s021-03_rs88_ptm79_iptmNA_plddt84.cif` |
| `seed` | rank, seed and sample | `tLRAT_0001_s021-03.cif` |

In the first example, `0001` is the rank by `ranking_score`, `s021-03` is seed 21, sample 3, and the scores are 0.88, 0.79, none and 84: all are multiplied by 100, except pLDDT. The rank is that among all the models, selected or not.

The seed is always in the name, because the other programs read it there to compute their [95% intervals](../methods.md#frequencies-and-comparisons).

**Comparing two jobs? Give each its own `--name`.** The other programs recognise a model by its name, and would take two models of the same name as one.

## Ions

With ions in the job, AlphaFold 3 includes them in its pTM, ipTM and `ranking_score`. For a single protein chain with ions, the ipTM then tells only how well the ions are placed, and it makes up most of the `ranking_score`.

`--discard-ions` removes them from the three scores, which are then used for the cutoffs, the ranks and the names. This can change the ranks a lot: in the example, the best model with the ions (seed 25, sample 0) is only number 190 without them. An ion is a chain made of a single atom. [How the new scores are obtained](../methods.md#without-the-ions).

The ions stay in the `.cif` files. The other programs ignore them.

## Printed summary

With the cutoffs of the third command above:

```
Job: tLRAT
Reading the models ...
1000 models, 100 seeds
Rank 1 confirmed: same coordinates as af3_job/tLRAT_model.cif

895 selected, 105 discarded (ranking_score >= 0.8, ptm >= 0.7, iptm >= 0.8, plddt >= 75)
Rank 1: seed 25 sample 0, ranking_score 0.993, selected

Mean ± SD              ranking_score              pTM             ipTM    fraction_disordered
all                    0.897 ± 0.020    0.764 ± 0.022    0.825 ± 0.023          0.168 ± 0.013
selected               0.900 ± 0.017    0.766 ± 0.020    0.829 ± 0.020          0.167 ± 0.012
discarded              0.869 ± 0.023    0.752 ± 0.034    0.792 ± 0.026          0.170 ± 0.021
```

- **Rank 1 confirmed:** AlphaFold 3 puts a copy of its best model beside the folders. The program checks that it is the one ranked first here. With `--discard-ions` there is no such check, as the ranking is another one.
- **The tables:** two more follow, with the median ± scaled MAD and the range. The scaled MAD is close to the SD when the values are normal; a much larger SD tells of outliers.
- **Clashes:** the tables do not include the models with a clash, whose `ranking_score` near −99 would hide everything else. A line below says how many there are.

With `--discard-ions`, a line says what was removed:

```
Without the ions: 1000 models, ions B, C, chains left A; pTM exact (chain_ptm), no ipTM
```

## Files

| File | Content |
|---|---|
| `all/` | all the models, each with its two `.json` files |
| `selected/` | links to the files of the selected models |
| `discarded/` | links to the files of the others |
| `models.csv` | one line per model, by rank |
| `ranking_scores.csv` | a copy of that of AlphaFold 3, if there is one. With `--discard-ions`, a link to the next file |
| `ranking_scores_discard_ions.csv` | with `--discard-ions`, the new ranking scores, laid out as those of AlphaFold 3 and not rounded |
| `scores.png`, `.svg`, `.pdf` | the plot, if asked for |
| `run.log` | the date, the command and all that was printed |
| `report.json` | the settings, for other programs |

**`selected/` and `discarded/` hold links, not files.** Keep them beside `all/`. To copy the selected models elsewhere, use `cp -rL tLRAT_models/selected my_folder`.

With `--discard-ions`, the copied `_summary_confidences.json` files have the new pTM, ipTM and `ranking_score`. The rest of these files is that of AlphaFold 3.

### Columns of `models.csv`

| Column | Meaning |
|---|---|
| `model` | new name, without `.cif` |
| `folder` | `selected` or `discarded` |
| `rank`, `seed`, `sample` | rank by `ranking_score`, then the seed and sample of AlphaFold 3 |
| `ranking_score`, `ptm`, `iptm`, `plddt` | the scores used; empty when there is none |
| `ranking_score_af3` | with `--discard-ions`, the `ranking_score` that AlphaFold 3 gave |
| `fraction_disordered`, `has_clash` | as AlphaFold 3 gave them; `has_clash` is 1 when there is a clash |
| `reaches_ptm_0.7`, ... | whether the model reaches each cutoff given. The name carries the cutoff |

## Plot

`scores`: how each score is distributed. [What it shows](../results.md#scores-of-alphafold-3).

## Using the result

Give `selected/` to the other programs, or make a link named `models` to follow the commands of the [tutorial](../tutorial.md):

```
ln -s tLRAT_models/selected models
```

Do not give the whole `tLRAT_models/` folder: each model would be found twice.
