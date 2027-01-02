# af3_ensemble_plots.py

Draws the plots of the five measuring programs and of `af3_ensemble_sort.py`. **You do not run it yourself**: the programs call it when `--png`, `--svg` or `--pdf` is given. It must stay in the same folder as they do.

[How to read the plots](../results.md) · [All reference pages](../../README.md#documentation)

## Options of every program

| Option | Purpose |
|---|---|
| `--png` | for the screen, slides and documents: 3840 × 2160 pixels |
| `--svg` | to edit in Inkscape or Illustrator. The text stays text |
| `--pdf` | for print and papers |
| `--nopng`, `--nosvg`, `--nopdf` | do not write this format, when the [configuration file](../configuration.md) asks for it |
| `--title TEXT` | title on top of every plot, in quotes |

Several formats can be given at once. To draw the plots of results that you already have, run the same command again with `--overwrite` and a format.

```
python af3_ensemble_asa.py models/ -o results_full/asa --overwrite --png --pdf --title "Full ensemble"
```

The plots of these programs are 16:9, the format of slides. The colours are those of the Okabe-Ito palette, which can be told apart with any type of colour blindness.

## The plots

| Program | Plot | Shows |
|---|---|---|
| [`af3_ensemble_sort.py`](af3_ensemble_sort.md) | [`scores`](../results.md#scores) | the scores of AlphaFold 3, for the selected and discarded models |
| [`af3_ensemble_hbonds.py`](af3_ensemble_hbonds.md) | [`hbonds_map`](../results.md#hbonds_map) | which residues are bonded |
| | [`hbonds_amides`](../results.md#hbonds_amides) | how often each backbone N–H is bonded, and to what |
| | [`hbonds_variable`](../results.md#hbonds_variable) | the bonds nearest to 50% of the models |
| | [`hbonds_fingerprint`](../results.md#hbonds_fingerprint) | bonds that come and go together |
| [`af3_ensemble_contacts.py`](af3_ensemble_contacts.md) | [`salt_bridges_arcs`](../results.md#salt_bridges_arcs) | salt bridges along the sequence |
| | [`salt_bridges_distances`](../results.md#salt_bridges_distances) | distance between the charged groups in all models |
| | [`salt_bridges_combinations`](../results.md#salt_bridges_combinations) | which salt bridges are formed together |
| | [`hydrophobic_network`](../results.md#hydrophobic_network) | which residues hold together |
| | [`hydrophobic_map`](../results.md#hydrophobic_map) | contact map, and the residues with the most partners |
| | [`hydrophobic_fingerprint`](../results.md#hydrophobic_fingerprint) | contacts that come and go together |
| [`af3_ensemble_asa.py`](af3_ensemble_asa.md) | [`asa_relative`](../results.md#asa_relative), [`asa_raw`](../results.md#asa_raw) | exposure of each residue |
| | [`asa_variable`](../results.md#asa_variable) | the residues whose exposure varies most |
| [`af3_ensemble_phipsi.py`](af3_ensemble_phipsi.md) | [`phipsi_entropy`](../results.md#phipsi_entropy) | how widely φ and ψ are spread |
| | [`ramachandran`](../results.md#ramachandran) | all residues of all models |
| | [`ramachandran_variable`](../results.md#ramachandran_variable) | the 8 residues with the highest entropy |
| | [`phipsi_map`](../results.md#phipsi_map) | the angles along the sequence |
| | [`phipsi_regions`](../results.md#phipsi_regions) | percentage of models in each region |
| [`af3_ensemble_plddt.py`](af3_ensemble_plddt.md) | [`plddt_mean`](../results.md#plddt_mean), [`plddt_median`](../results.md#plddt_median) | pLDDT of each residue: all atoms, backbone and side chain |
| | [`top_bottom_20percent`](../results.md#top_bottom_20percent) | backbone RMSF and pLDDT of the best and worst ranked models |

With `--compare`: `compare_hbonds`, `compare_residues`, `compare_salt_bridges`, `compare_hydrophobic`, `compare_asa`, `compare_phipsi` and `compare_ramachandran`. See [Comparing two ensembles](../results.md#comparing-two-ensembles).
