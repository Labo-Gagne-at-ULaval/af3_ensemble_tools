# Reading the results

What each table and plot shows, what to look for, and what not to conclude. The examples are those of the [tutorial](tutorial.md): 1000 models of tLRAT, reduced to 144. The definitions behind the numbers are in [Methods](methods.md).

- [What the numbers do not say](#what-the-numbers-do-not-say)
- [How the tables are organised](#how-the-tables-are-organised)
- [Scores of AlphaFold 3](#scores-of-alphafold-3)
- [Hydrogen bonds](#hydrogen-bonds)
- [Salt bridges](#salt-bridges)
- [Hydrophobic interactions](#hydrophobic-interactions)
- [Solvent exposure](#solvent-exposure)
- [Backbone angles](#backbone-angles)
- [pLDDT](#plddt)
- [Comparing two ensembles](#comparing-two-ensembles)
- [Choosing eps](#choosing-eps)
- [The reduced ensemble](#the-reduced-ensemble)
- [One residue, one pair, one split](#one-residue-one-pair-one-split)

## What the numbers do not say

**A percentage of models is not a population.** AlphaFold 3 does not sample a thermodynamic ensemble. A salt bridge formed in 94% of the models is one that AlphaFold 3 proposes nearly always, not one that is formed 94% of the time in solution. A conformation seen in 1% of the models can be the one that matters.

**The percentages of a reduced ensemble say even less.** The reduction removes near-identical models, so common conformations shrink and rare ones grow. Use it to know which states exist, not how often.

**Look at the pLDDT.** All the tables give it, as `plddt` or `lowest_plddt` (the lower of the two residues). Where it is below 50, AlphaFold 3 has no confident structure to offer: in the example, the His tag at the end of the chain gives hydrogen bonds between neighbouring His that mean nothing. `--exclude` leaves such residues out, and [`af3_ensemble_plddt.py`](#plddt) tells which ones they are.

**A cutoff is a convention.** An interaction at 4.1 Å is not absent, it is above 4.0 Å. When a frequency matters to you, look at the distances behind it.

**A mean can describe no model at all.** When a residue has two conformations, its mean exposure or mean angle lies between them, where there may be no model. The plots of the variable residues show this at once.

**With many comparisons, some differences are chance.** The 95% intervals of a comparison are computed one by one, so about 1 in 20 excludes zero when nothing differs.

## How the tables are organised

All tables are `.csv` files, which open in Excel, LibreOffice, R or Python. Each measuring program writes the same kinds of files:

| File | One line per | Use it to |
|---|---|---|
| `hbonds.csv`, `salt_bridges.csv`, `asa.csv`, `phipsi.csv`... | interaction or residue | see the ensemble as a whole |
| `..._per_model.csv` | model, or interaction of a model | find which models have something, or make your own statistics |
| `models.csv` | model | compare models, e.g. by their number of interactions |
| `compare_....csv` | interaction or residue | see two ensembles side by side |
| `run.log` | | find again the command and all that was printed |
| `report.json` | | the settings, for programs |

Residues are given in three columns: chain, number and name. Columns that depend on a cutoff carry it in their name, such as `percent_4.0A` or `percent_exposed_rsa25`, so a table still says how it was made when it has been copied elsewhere.

The [reference pages](../README.md#documentation) explain every column.

Colours have the same meaning in most plots: **dark blue** for what is found in 90% of the models or more, **orange** for 10-90%, and **light blue** for fewer than 10%.

## Scores of AlphaFold 3

### `scores`

![Distribution of the scores](images/scores.png)

Drawn by [`af3_ensemble_sort.py`](reference/af3_ensemble_sort.md) with `--png`. Each panel is the distribution of one score over all the models: blue for the selected models, orange for the discarded ones. A dashed line is a cutoff. Orange to the right of a line is normal: those models failed another cutoff.

This example includes the ions and has a cutoff on each of the first four scores. The other examples of this page come from all 1000 models, without any cutoff.

- **The axes are always the same:** 0 to 1, or 0 to 100 for the pLDDT, and up to the total number of models. Two jobs can thus be compared side by side. When models lie outside an axis, the panel says how many.
- **Mean ± SD and median ± scaled MAD** are given for each group. The two agree when the values are spread evenly around the centre. A much larger SD tells of a few models far from the others: look for them in `models.csv`.
- **Models with a clash** are left out of these values, and the plot says how many there are.
- **Two peaks, or a tail on the left,** can be a second conformation rather than bad models. Look at those models before you discard them.
- **`fraction_disordered`** is the part of the chain that AlphaFold 3 leaves without structure. It has no cutoff. It adds to the `ranking_score`, so a high score does not always mean a better fold.

A score says how confident AlphaFold 3 is in a model, not how often the protein takes that shape. What each score is: [Methods](methods.md#scores-of-alphafold-3).

## Hydrogen bonds

### `hbonds_map`

![Map of the hydrogen bonds](images/hbonds_map.png)

Each symbol is a pair of residues linked by a hydrogen bond. **Above the diagonal**, bonds between two backbones show the secondary structure: a helix is a line right along the diagonal, two parallel strands a line parallel to it, two antiparallel strands a line across it. **Below the diagonal** are the bonds that involve a side chain. On the right, the number of bonds of each model: a separate group of models with fewer bonds is worth a look.

### `hbonds_amides`

![Bonds of each backbone N-H](images/hbonds_amides.png)

How often each backbone N–H gives a hydrogen bond, and to what: helix or turn (blue), sheet and others (orange), or a side chain only (green). An N–H without a bar is free in every model. This is the plot to set beside hydrogen exchange or NMR data. An amide that is protected in the experiment and free in all models points to a problem, or to a conformation that is missing.

### `hbonds_variable`

![The most variable hydrogen bonds](images/hbonds_variable.png)

The bonds nearest to 50% of the models. The circle is the frequency by the relaxed limits, the diamond by the strict ones. **Far apart**, the bond is distorted or long in most models: it exists mostly because the limits were relaxed. Gly35 N → Asp33 O is an example, with 52% against 0%. **Close together**, the bond is either well formed or absent, as for Ser194 OG → Arg190 O. The sign † marks bonds whose hydrogen was placed by a choice of the program that added it.

### `hbonds_fingerprint`

![Hydrogen bonds that come and go together](images/hbonds_fingerprint.png)

Each column is a model, each line a pair of residues. Models with the same bonds are side by side, so **a block is a group of models that share a conformation**. The narrow band near the left, where about fifteen lines change together, is the group of 57 models of the tutorial. Lines that change alone, with no block, are only fluctuating.

## Salt bridges

### `salt_bridges_arcs`

![Salt bridges along the sequence](images/salt_bridges_arcs.png)

The bridges along the sequence, between acids (▼) and bases (▲). Above the line are those formed in half of the models or more. The wider the arc, the more models have it. Long, wide arcs hold together parts that are far apart in the sequence: here Glu139 and Glu146 with Arg47, and Asp128 with Arg169.

### `salt_bridges_distances`

![Distance between the charged groups](images/salt_bridges_distances.png)

For each bridge, the distance between the charged groups in **all** models, whether the bridge is formed or not. This plot shows if a frequency can be trusted:

- **two separate dark areas** are two conformations, bridge and no bridge: Glu139–Arg143, near 3 Å and near 7 Å;
- **one area on the cutoff** is a bridge that is a matter of definition: Asp49–Arg169 lies just above 4 Å in nearly all models, so its 5% would become about 100% with a cutoff of 4.5 Å.

### `salt_bridges_combinations`

![Which salt bridges are formed together](images/salt_bridges_combinations.png)

Each column is a combination of the bridges that vary most; dots that are filled and joined are formed in the same models. The bars on top give the percentage of models with this exact combination. Look for bridges that are never together: they compete. Here Arg143 pairs with Glu139 or with Glu140, and seldom with both.

## Hydrophobic interactions

### `hydrophobic_network`

![Network of the hydrophobic interactions](images/hydrophobic_network.png)

Residues joined by a line are in contact in 10% of the models or more. Residues with many partners are large and near the middle of a cluster, which often is a hydrophobic core. Here there are two separate ones. The positions on the page come from the contacts only, not from the structure.

### `hydrophobic_map`

![Map of the hydrophobic interactions](images/hydrophobic_map.png)

Above the diagonal, how often two residues are in contact. Below, how large the contact is, as the number of pairs of atoms within the cutoff. A contact of a single pair of atoms can disappear with a small movement; one of ten cannot. On the right, the residues with the most partners.

### `hydrophobic_fingerprint`

![Hydrophobic interactions that come and go together](images/hydrophobic_fingerprint.png)

Read it as [`hbonds_fingerprint`](#hbonds_fingerprint). The same narrow group of models shows at the left.

## Solvent exposure

### `asa_relative`

![Relative ASA of each residue](images/asa_relative.png)

The bar is the mean over the models and the thin line goes from the lowest to the highest value. The colour says how often the residue is exposed, which means a relative ASA above 25%: dark blue residues are buried in nearly all models, light blue ones are exposed in nearly all, and **orange ones change**. A buried residue with a long line, such as Asp76, is exposed in a few models only. The first and last residues can exceed 100%, because the reference is that of a residue inside a chain.

### `asa_raw`

![Raw ASA of each residue](images/asa_raw.png)

The same in Å², separated into backbone (orange) and side chain (blue). Large residues have large values, so use the relative ASA to compare different residues, and the raw one to add up surfaces.

### `asa_variable`

![Residues whose exposure varies most](images/asa_variable.png)

The residues whose exposure varies most. The wider the shape, the more models have this value. **Two bulges are two conformations**, as for Thr56, which is either near 15% or near 70%. Its mean of 39% describes few models. A long thin tail, as for Leu81, is a small group of models that differ.

## Backbone angles

### `phipsi_entropy`

![Entropy of phi and psi](images/phipsi_entropy.png)

How widely φ and ψ are spread. It is 0 when all models agree, and 0.69 (dashed line) for two equally frequent conformations. High values show where the backbone is flexible or has several conformations: here residues 53-58, and to a lesser degree 80-93. See [Entropy](methods.md#entropy).

### `ramachandran_variable`

![The residues with the highest entropy](images/ramachandran_variable.png)

One Ramachandran plot for each of the 8 residues with the highest entropy, with one point per model. This tells apart the two reasons for a high entropy: **separate groups**, as for Thr56 and His57, are distinct conformations; **a single stretched group**, as for Leu58 and Val53, is a backbone that moves within one.

### `phipsi_regions`

![Regions of the Ramachandran plot along the sequence](images/phipsi_regions.png)

The percentage of models in each region: A (right-handed helix), B (extended), G (left-handed helix) and E. A bar of a single colour is a residue that never changes region. Runs of A are helices, runs of B are strands or extended segments.

### `phipsi_map`

![Phi and psi along the sequence](images/phipsi_map.png)

The angles themselves along the sequence. A residue with one dark mark has one conformation, with two marks two, and with a pale column many. The scale goes round, so the top meets the bottom.

### `ramachandran`

![Ramachandran plot of the ensemble](images/ramachandran.png)

All residues of all models. On the right are the residues other than Gly that have a positive φ. A few are normal, often in turns, but each deserves a look, as they can also reveal a poorly modelled region.

## pLDDT

Drawn by [`af3_ensemble_plddt.py`](reference/af3_ensemble_plddt.md). The first two pages have three plots each: all heavy atoms of the residue, its backbone (N, CA, C), and its side chain. The dotted lines are at 90, 70 and 50. The axis goes from 30 to 100, so lower values are cut. Gly has no side chain: in the third plot, its value is that of its backbone, marked by an open circle. With several protein chains, each has its own pages.

### `plddt_mean`

![Mean pLDDT of each residue](images/plddt_mean.png)

The line is the mean over the models, and the gray area one SD on each side. Look for

- **a low line:** AlphaFold 3 has no confident structure there. Here, these are the first residues (30-37) and the His tag (201-211), below 50 for the backbone;
- **a wide gray area:** the confidence depends on the model. Here residues 82-92 and 179-190. Such residues often have several conformations, so look at their [backbone angles](#backbone-angles) and [exposure](#solvent-exposure);
- **a side chain far below its backbone:** the backbone is well placed, but the side chain is not. Trust its salt bridges and hydrogen bonds less.

### `plddt_median`

![Median pLDDT of each residue](images/plddt_median.png)

The same with the median and MAD_scaled. A small group of unusual models hardly changes these. Where the gray area is **wide with the SD and narrow here**, a few models are far from all the others: here residues 76-81 and 95-101. Where it is wide in both, much of the ensemble varies.

### `top_bottom`

![RMSF and pLDDT of the best and worst ranked models](images/top_bottom.png)

The 20% of the models that AlphaFold 3 ranks best (blue) against the 20% that it ranks worst (vermillion). `--top-bottom` changes the 20%; with 100, there is a single curve, for all the models. To compare plots made with different percentages, give them the same RMSF axis with `--rmsf-max`. **Top:** the backbone RMSF, after superposition on the core, which is shaded. **Bottom:** the mean backbone pLDDT; the shaded residues are those proposed for `--exclude`, by the backbone or by the side chain. The numbers above each plot are the first and last residues of the shaded parts.

- **Both curves low:** AlphaFold 3 builds this part in the same way in good and bad models. This must be so in the core; if not, lower `--core-cutoff`.
- **Only the worst models move:** here residues 77-103, with an RMSF up to 12 Å against 2 Å, and a pLDDT near 70 against 88. The ranking mostly tells these models apart by this part. An RMSF this large often means several conformations, not a wide movement around one.
- **Both groups move:** the part is uncertain in all models, as at both ends of the chain here.

The RMSF compares the models of AlphaFold 3 with each other. It does not measure the mobility of the protein.

A low pLDDT is a lack of confidence. It is often found in disordered regions, but it is not a measurement of mobility.

## Comparing two ensembles

Ensembles are compared the same way for every interaction:

![Hydrogen bonds of two ensembles compared](images/compare_hbonds.png)

**Left:** each point is a bond, placed by its frequency in each ensemble. On the diagonal it is the same in both. Points outside the grey band differ by 20 points or more. **Right:** the largest differences, one line per bond, from the first ensemble (black circle) to the second (orange diamond).

`compare_residues`, `compare_salt_bridges` and `compare_hydrophobic` are read the same way. The two others show the sequence:

![Exposure of two ensembles compared](images/compare_asa.png)

*`compare_asa`: the mean relative ASA in both ensembles (top) and the difference (bottom), in vermillion when it is 10 points or more.*

![Backbone angles of two ensembles compared](images/compare_phipsi.png)

*`compare_phipsi`: entropy in both ensembles, its difference, and the percentage of models that would have to change region for the two ensembles to agree. `compare_ramachandran` then shows the residues that change most, one plot each.*

![Residues that change region](images/compare_ramachandran.png)

*`compare_ramachandran`: one point per model, black for the first ensemble and orange for the second.*

**Is a difference real?** It depends on what you compare.

- **Two ensembles that share no model** (two alignments, two sets of seeds): each difference comes with a 95% interval, in the columns `difference_low95` and `difference_high95`. It allows for the fact that models of the same seed resemble each other. When it excludes zero, the two runs of AlphaFold 3 differ; whether the protein does is another question.
- **A reduced ensemble and the full one:** no interval is given, as it would mean nothing. The reduction changes the frequencies on purpose. Look instead for what is **lost**, with a percentage of 0 in the reduced ensemble.

## Choosing eps

`--sweep` draws this page, `sweep.png`:

![Scores over a range of thresholds](images/dedup_sweep.png)

Each panel follows one score as the threshold `eps` grows. Black is the whole ensemble, blue its main group, and the dotted vertical line the value of `--eps`. To choose:

1. **Models kept** (top left) falls fast, then levels off. A good threshold is near the bend, which is about 0.25-0.4 Å here. Below it, near-duplicates are kept.
2. **Diversity retained, on a fixed scale** (third on the left) must still be high, e.g. above 90%. The panel above it, on the scale of each eps, always looks good and must not be used to choose.
3. **Vendi score per model, on a fixed scale** (third on the right) shows how much redundancy is left: 1 is none, and the full ensemble has 0.16.

The threshold also has a meaning of its own: two backbones within 0.3 Å RMSD over the measured residues are the same structure for most purposes. A loop that moves in a large protein weighs little in such an RMSD; give it its own threshold with `--flex-loops`.

What an RMSD misses, such as a side chain that turns or a single peptide that flips, is recovered by `--keep-interactions`, `--phipsi` and `--contacts`.

## The reduced ensemble

### `map`

![Map of the ensemble](images/dedup_map.png)

The models placed so that their distances on the page are close to their RMSD. Read distances and groups, not the axes themselves. The percentages say how much of the variation each axis shows: with 83% and 10% on the left plot, little is hidden. The kept models must be spread over all the area covered by the grey ones.

### `map_axes`

![Residues behind the axes of the map](images/dedup_map_axes.png)

Which residues move along each axis of the map. Here axis 1 of the whole ensemble is the movement of residues 77-102, and axis 1 of the main group that of residues 54-57. So the two groups of points in the right plot of `map` differ by the loop around residue 56.

### `rmsf`

![RMSF and pLDDT](images/dedup_rmsf.png)

How much each residue moves around its mean position, before (black) and after (blue) the reduction, with the pLDDT below. The blue area is the core, which must be flat, and the grey areas are excluded. The kept models move *more* on average, as the many similar models are gone. Residues that move and have a low pLDDT may be uncertain rather than flexible.

### `phipsi_coverage`

![Coverage of the phi and psi angles](images/dedup_phipsi_coverage.png)

What the reduction lost of the backbone conformations, residue by residue. For each model of the full ensemble, the program finds the kept model whose φ and ψ are nearest at that residue.

- **Top:** the largest of these distances, so the model that is worst represented. 0° means that nothing is lost, and above about 60° a whole conformation may be gone.
- **Bottom:** the percentage of the models that have a kept one within 5°, 10° or 20°. It tells whether a high peak in the top plot comes from one odd model or from many. Look at the scale, which does not start at 0.

Here every model is within 5° of a kept one at most residues. The weakest is Thr56: the worst model is 44° from any kept one, and 99.4% of the models are within 20°.

Each model counts the same way whether its conformation is common or rare, so a lost conformation shows even if few models had it. The entropy and the Vendi score do not show this reliably, because the reduction changes how many models each conformation has.

To lower the peaks, use `--phipsi` with the largest distance that you accept. With `--phipsi 10`, no measured residue is above 10°. The excluded residues are drawn but not corrected. Each residue is judged alone here. The next plot looks at their combinations.

### `phipsi_pairs`

![Combinations of two residues](images/dedup_phipsi_pairs.png)

*The combinations kept with `--phipsi 10`.*

Two residues can each keep all their conformations and still lose a combination of them. If A and B both exist in α and β, keeping only the models α-α and β-β loses α-β and β-α. To see this, the same kept model must represent both residues.

- **Map, above the diagonal:** the largest distance from a model to its nearest kept one, for both residues together. **Below:** the worse of the two residues alone. A dark spot above the diagonal with nothing at the same place below it is a lost combination.
- **Bars:** the pairs with the largest difference between the two. Blue is both residues together, and the orange dot the worse of the two alone.

Here `--phipsi 10` brought every residue within 10°, yet Phe39 and Thr56 together are at 102°. Each of their conformations is kept, but two of the 1000 models have a combination of them that no kept model has.

To keep the combinations, add `--phipsi-joint 30`. Each model then has one kept model within 30° at *all* the measured residues at once, which covers the combinations of two residues, of three, and of more. In this example it keeps 145 models instead of 143. Use a larger limit than for `--phipsi`, because small differences add up over a whole chain. A protein with several flexible regions that move independently has many combinations, and may need many more models.

This keeps the combinations, not how often they occur: compute correlations on the full ensemble.

`members.csv` gives, for each model, this distance over all the measured residues (`phipsi_max_distance`) and its dihedral RMSD (`phipsi_drmsd`) to the nearest kept model. The dihedral RMSD ranks the models well, but it is an average, so a large change at one or two residues gives a small value: 8° for the two models above.

### `phipsi_vendi`

![Effective number of backbone states](images/dedup_phipsi_vendi.png)

The effective number of states of φ and ψ for each residue: 1 is rigid, 2 is two equally frequent states. After the reduction (blue), it should never be clearly lower than before (black). If it is, states were lost there: use `--phipsi 90`.

### The scores

`af3_ensemble_dedup.py` ends with these, for the whole ensemble and for its main group:

| Score | Meaning | Look for |
|---|---|---|
| diversity retained | effective number of different models kept, as a share of that of the full ensemble | close to 100% |
| evenness | 1 when the kept models are equally different from each other, lower when some are crowded | no target: useful to compare runs |
| Vendi, RMSD | effective number of different shapes | per model: close to 1 means little redundancy |
| Vendi, phi/psi | effective number of backbone states per residue | not lower after than before |
| Vendi, contacts | effective number of sets of contacts and hydrogen bonds | not lower after than before |
| phi/psi coverage | largest φ/ψ distance from a model to its nearest kept one, and residues where all models are within 5°, 10° and 20°. Measured residues of the whole ensemble only | no residue far above the others |
| phi/psi combinations | the same when one kept model must represent all the measured residues, or two of them | few or no models beyond 60° |

The last four do not use the RMSD, so they check the reduction independently.

### Which model represents which

`members.csv` has one line per model of the full ensemble: `status` says what became of it (`shape_set`, `added_...` or `discarded`), and `represented_by` gives the nearest kept model. `clashes` counts the pairs of heavy atoms closer than 2.0 Å.

## One residue, one pair, one split

`af3_ensemble_query.py` prints a table and, with `--png`, draws one page.

![One residue](images/query_residue.png)

*One residue, Asp76 in the full ensemble: backbone angles with one point per model, exposure, and the frequency of each of its interactions.*

![One pair compared between two ensembles](images/query_pair_compared.png)

*One pair, Asp76 and Arg96, in the full (black) and reduced (orange) ensembles: frequency of each interaction, distance between the charged groups in all models, and exposure of both residues. The distances show two separate states, near 2.5 Å and beyond 12 Å, with nothing in between.*

In the printed tables, `*` marks a large change: 10 points or more, 30° for a mean angle, or 0.5 for an entropy. A line such as

```
  ARG 96 NH* -> OD*                              94.3   2.60 ± 0.06 A, 169 deg, strict in 94.0%
```

reads: the hydrogen bond given by either NH1 or NH2 of Arg96 to either carboxylate O of the residue asked for is formed in 94.3% of the models; when it is formed, the donor–acceptor distance is 2.60 ± 0.06 Å and the angle 169°; and it meets the strict limits in 94.0% of the models.
