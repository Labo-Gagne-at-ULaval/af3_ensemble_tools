# af3_ensemble_update_config.py

Brings a [configuration file](../configuration.md), `af3_ensemble.toml`, written for an earlier version of the programs up to date with the current `af3_ensemble_example.toml`. The values that you chose are kept.

[Configuration file](../configuration.md) · [All reference pages](../../README.md#documentation)

```
python af3_ensemble_update_config.py                        # af3_ensemble.toml of the current folder
python af3_ensemble_update_config.py --dry-run              # only tell what would change
python af3_ensemble_update_config.py */af3_ensemble.toml    # those of several folders
```

## Options

| Option | Purpose |
|---|---|
| `FILE ...` | the files to update (default: `af3_ensemble.toml` in the current folder) |
| `-n`, `--dry-run` | write nothing, only tell what would change |

## What it does

| In your file | In the new one |
|---|---|
| an option in use | the same, with your value |
| a comment of your own | kept, beside the same option |
| a value of your own behind a `#` | kept, below the line of the example |
| an explanation that came from the example | that of the current example |
| an option that does not exist, or no longer | turned off: `# no longer an option: plot-range = 0.3` |
| a new option of the example | added, turned off by a `#` |

The sections and options are put in the order of the example. **The earlier file is kept** beside the new one, as `af3_ensemble.toml.bak`, then `.bak2`, and so on. A file that is already up to date is not touched.

The values are not checked. Each program does this when it reads the file, and stops with a message if it does not accept one.

## Printed summary

```
af3_ensemble.toml: updated
  Your options, kept: 3
  Turned off, because this version has no such option there. Check their names:
    [sort] plot-range = 0.3
  New options, turned off. Remove the # of those that you want to use:
    [dedup] #phipsi_joint = 30              # example: add back lost combinations of backbone states, over all the measured residues
    [chimerax_addh_hbonds] #log = true                     # example: keep all that ChimeraX prints, in chimerax.log
    [chimerax_addh_hbonds] #hbond = true                   # the last four are options of the addh command of ChimeraX. true: consider hydrogen bonds
    [chimerax_addh_hbonds] #in-isolation = true            # no effect here, as each model is opened alone
    [chimerax_addh_hbonds] #metal-dist = 3.95              # A. No effect on free ions, which are deleted first
    [chimerax_addh_hbonds] #template = false               # true: find the atom types of ligands from their ideal coordinates
  Earlier file: af3_ensemble.toml.bak
```

- **Turned off:** look at these. The option was removed, or its name was misspelt.
- **New options:** they have no effect until you remove the `#`.

If there is a section that does not exist, or the file is not written correctly, the program says so and changes nothing.
