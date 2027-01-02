# Methods

What the programs compute, with the cutoffs, the reasons for them, and the references. A [paragraph for a paper](#for-a-methods-section) is at the end.

- [Input](#input)
- [Scores of AlphaFold 3](#scores-of-alphafold-3)
- [Hydrogens](#hydrogens)
- [Hydrogen bonds](#hydrogen-bonds)
- [Salt bridges](#salt-bridges)
- [Hydrophobic interactions](#hydrophobic-interactions)
- [Solvent accessible surface area](#solvent-accessible-surface-area)
- [Backbone angles](#backbone-angles)
- [pLDDT](#plddt)
- [Frequencies and comparisons](#frequencies-and-comparisons)
- [Reducing an ensemble](#reducing-an-ensemble)
- [For a methods section](#for-a-methods-section)
- [References](#references)

## Input

An ensemble is a set of models of one protein, with the same heavy atoms in the same order. The programs were designed for AlphaFold 3 [[1](#references)] and tested only on its models. Ligands and ions are ignored: they are not measured, and they do not cover the protein surface.

## Scores of AlphaFold 3

`af3_ensemble_sort.py` uses the scores that AlphaFold 3 [[1](#references)] gives to each model:

| Score | Range | Meaning |
|---|---|---|
| pTM | 0 to 1 | confidence in the overall fold |
| ipTM | 0 to 1 | confidence in how the chains are placed relative to each other. A single chain has none |
| global pLDDT | 0 to 100 | confidence in the local structure, read from the `.cif` file |
| `fraction_disordered` | 0 to 1 | part of the chain that is disordered, judged by its accessible surface |
| `has_clash` | 0 or 1 | 1 when more than 100 atoms of a chain, or more than half of them, clash |

The models are ranked by the `ranking_score` of AlphaFold 3:

```
ranking_score = 0.8 ipTM + 0.2 pTM + 0.5 fraction_disordered - 100 has_clash
```

Without ipTM, the pTM alone replaces the first two terms. A clash makes the score negative, and such a model is always discarded.

**There are no default cutoffs**, because a low score can be that of a rare conformation. The median absolute deviation (MAD) is multiplied by 1.4826, which makes it equal to the SD for a normal distribution.

### Without the ions

AlphaFold 3 treats an ion as a chain, so the ions count in pTM, ipTM and `ranking_score`. `--discard-ions` removes them. What is done depends on the chains that are left:

| Chains left | pTM | ipTM |
|---|---|---|
| 1 | exact: `chain_ptm` of this chain | none |
| 2 | estimated | exact: `chain_pair_iptm` of the two chains |
| 3 or more | estimated | estimated |

*Exact* means that AlphaFold 3 gives the value itself. An *estimated* value is needed because AlphaFold 3 computes these scores from the probabilities of each predicted aligned error (PAE), which it does not save. The program uses the expected PAE instead, with the same formula. It does so with and without the ions, and adds the difference to the score of AlphaFold 3. This cancels most of the error of the estimate. `fraction_disordered` and `has_clash` never include the ions.

The printed summary says which case applies. The example is a single chain, so its scores are exact. The estimates were not checked against AlphaFold 3 itself.

## Hydrogens

AlphaFold 3 gives no hydrogens. `chimerax_addh_hbonds.py` adds them with the `addh` command of UCSF ChimeraX [[2](#references)], which takes the hydrogen bonds into account to orient them. Heavy atoms are not moved. Ions are removed first, because `addh` can leave out hydrogens near a metal. The other settings of `addh` are its defaults, unless you [change them](reference/chimerax_addh_hbonds.md#options-of-the-addh-command).

**The bonds to hydrogen must have their nuclear length**, N–H about 1.01 Å. The limits of Mills & Dean were made for these lengths, and ChimeraX uses them. Reduce [[3](#references)] and Reduce2 use shorter ones by default (N–H 0.86 Å, the centre of the electron cloud), with which hydrogen bonds are missed. The programs do not correct the lengths. If you use Reduce or Reduce2, ask for nuclear lengths, with `-Nuclear` or `use_neutron_distances=True`:

```
mmtbx.reduce2 model.cif use_neutron_distances=True output.filename=model_H.cif
```

Some hydrogens can be placed in more than one way: the hydroxyls of Ser, Thr and Tyr, the thiol of Cys, the ammonium of Lys, and the protonation of His. The program that adds them chooses. The bonds that depend on such a choice are marked in the results (column `donor_class`: `rotatable` or `his`).

## Hydrogen bonds

![Distances and angles of a hydrogen bond](images/method_hbond.png)

*Left: the distances and angles that are measured. Right: hydrogen bonds between backbone N–H and O in the example, with the limits that apply to this kind of donor. The Baker–Hubbard points inside the relaxed limits fail another one, such as the angle at the acceptor.*

A donor N, O or S that carries a hydrogen and an acceptor O or N of another residue form a bond when they meet the limits of the chosen definition:

| `--definition` | Limits |
|---|---|
| `relaxed` (default) | those of Mills & Dean [[4](#references)], widened by 0.4 Å and 20° |
| `strict` | those of Mills & Dean as published |
| `baker-hubbard` | H···acceptor below 2.5 Å and donor–H···acceptor above 120°, for all atoms alike [[5](#references)] |

**Why Mills & Dean?** They derived their limits from small-molecule crystal structures, separately for each kind of donor and acceptor. ChimeraX uses the same ones, so the results can be checked there. Its `hbonds` command relaxes them by 0.4 Å and 20° by default, because the coordinates of a protein are less exact than those of a small molecule. The same tolerance is the default here (`--dist-tol`, `--angle-tol`). The frequencies by all three definitions are always given, so you see how much each bond depends on the choice.

The strict limits on the donor side, for an acceptor C=O or carboxylate:

| Donor | Longest distance | Smallest angle D–H···A |
|---|---|---|
| backbone N–H | H···A 2.23 Å | 146° |
| ring N–H of His, Trp | H···A 2.09 Å | 146° |
| Arg NE | H···A 2.36 Å | 141° |
| Arg NH1, NH2 | D···A 3.17 Å | 140° |
| Lys NZ, first residue N | D···A 3.17 Å | 140° |
| Ser OG, Thr OG1 | D···A 3.17 Å | 130° |
| Tyr OH | D···A 3.03 Å | 145° |
| Asn ND2, Gln NE2 | D···A 3.30 Å | 135° |

A bond must also meet limits on the angle at the donor and on the orientation of the group, and those of the acceptor:

| Acceptor | Longest D···A | Angle at the acceptor | Smallest angle D–H···A |
|---|---|---|---|
| C=O of the backbone, Asn, Gln | 3.30 Å | above 110° | 130°; 135° on the N side |
| carboxylate of Asp, Glu, C-terminus | 3.17 Å | above 110°; 90° between the two O | 145° |
| Ser OG, Thr OG1 | 3.03 Å | 100-161° | 145° |
| Tyr OH | 3.17 Å | 100-153° | 150° |
| ring N of His, without hydrogen | 3.30 Å | above 150° | 135° |

The full set, including the limits for hydroxyl and ring N acceptors, is at the top of [`af3_ensemble_hbonds.py`](../af3_ensemble_hbonds.py).

**Cysteine is an estimate.** Mills & Dean give no limits for S–H. Those of a hydroxyl are used, 0.43 Å longer. These bonds are marked in the results (column `sulphur_estimate`).

**Equivalent atoms** are taken together: OD1 and OD2 of Asp (written `OD*`), OE1 and OE2 of Glu (`OE*`), NH1 and NH2 of Arg (`NH*`), and the two O of the C-terminus (`O*`). Their names are interchangeable, so a bond to OD1 in one model and to OD2 in another is the same bond. `--separate` keeps them apart.

**Check.** On the 1000 models of the example, with the hydrogens and the hydrogen bond lists of ChimeraX, 168,220 of the 168,305 relaxed bonds of ChimeraX were found (99.95%), with 23 others, and 105,078 of 105,193 strict bonds (99.9%), with 31 others. Bonds of Cys S–H are not counted here. `--check` repeats this test on your own models.

## Salt bridges

![Atoms and distances of the contacts](images/method_contacts.png)

A salt bridge is formed when the shortest distance between a side-chain O of Asp or Glu and a side-chain N of Lys (NZ) or Arg (NE, NH1, NH2) is 4.0 Å or less, the criterion of Barlow & Thornton [[6](#references)]. Only heavy atoms are used. The charged ends of the chain are not counted. The frequency at 6.0 Å, the cutoff of the PIC server [[7](#references)], is given beside.

**Histidine.** AlphaFold 3 does not say if a His is charged, so in its models His does not form salt bridges. **When the models have hydrogens, a His that carries one on both ring nitrogens (ND1 and NE2) is charged and is counted**, in each model where this is so. To use this, give `af3_ensemble_contacts.py` models in which you have protonated the His that you want charged. The program prints which ones it found. `--his` counts all His, whatever their hydrogens.

## Hydrophobic interactions

Two residues among Ala, Val, Leu, Ile, Met, Phe, Trp, Pro and Tyr interact when the shortest distance between their side-chain C or S atoms is 5.0 Å or less, as in the PIC server [[7](#references)]. Neighbours in the sequence are left out (`--separation`), as they are always close. The frequency at 4.0 Å, the cutoff of PLIP [[8](#references)], is given beside.

## Solvent accessible surface area

![Raw and relative ASA](images/method_asa.png)

*Left: the surface traced by the centre of a probe that rolls over the atoms. Right: the raw ASA of four residues of the example, as a share of their maximum.*

**Raw ASA** (Å²) is the surface of Lee & Richards [[9](#references)], with a probe of 1.4 Å, 20 slices per atom and the ProtOr radii [[10](#references)]. These radii allow for the hydrogens, so only heavy atoms are used. This is what FreeSASA [[11](#references)] does by default. On 200 models of the example, no residue differs from FreeSASA by more than 0.01 Å².

**Relative ASA** (%) is the raw one divided by the largest that this residue can have, the theoretical values of Tien et al. [[12](#references)]. A residue is called **exposed** above 25% (`--exposed`). These maxima are those of a residue inside a chain, so the first and last residues can exceed 100%; they are marked in the table (`chain_end`). Values from another program can differ if it uses other maxima.

## Backbone angles

![Regions and entropy](images/method_phipsi.png)

*Left: the four regions. Right: the ψ angle of three residues of the example, with their entropy.*

**Means.** Angles go round, so −179° and 179° are 2° apart. The mean is the direction of the summed unit vectors, and the SD is √(−2 ln R), where R is the length of the mean vector. The range is the smallest arc that holds all models.

**Regions** are those of the ABEGO classification [[13](#references)], with the limits used in Rosetta:

| Region | φ | ψ | Mostly |
|---|---|---|---|
| A | below 0° | −75° to 50° | right-handed helix |
| B | below 0° | all others | extended |
| G | 0° or above | −100° to 100° | left-handed helix |
| E | 0° or above | all others | extended, mostly Gly |

The fifth class, O, is a cis peptide bond. It is given apart, as `percent_cis`.

The angles were checked against MDTraj on 200 models of the example.

### Entropy

The entropy measures how widely an angle is spread, whatever the number of conformations. It is the Shannon entropy, −Σ p ln p, of a histogram with bins of 15° (`--entropy-bin`), for φ, for ψ, and for the two together.

| Entropy of one angle | Meaning |
|---|---|
| 0 | all models in the same bin |
| 0.69 (ln 2) | two conformations, equally frequent |
| 3.18 (ln 24) | spread over the full turn |

For φ and ψ together the highest value is 6.36. The entropy has no unit (nats). It describes the models, and is not a thermodynamic entropy.

Two corrections are made. A few models fill fewer bins than many do, which lowers the entropy, so (occupied bins − 1) / 2N is added (Miller-Madow correction, N being the number of models). And a residue on the edge of a bin would seem to have two conformations, so the result is the mean over 5 positions of the bins. Compare only entropies made with the same bin width.

## pLDDT

The pLDDT is the confidence of AlphaFold 3 in the local position of an atom, from 0 to 100. AlphaFold 3 gives one to each atom and writes it in the B-factor column of its models. `af3_ensemble_plddt.py` averages it over three sets of protein atoms:

| Name | Atoms |
|---|---|
| `pLDDT` | all heavy atoms |
| `backbone_pLDDT` | N, CA and C |
| `sidechain_pLDDT` | all heavy atoms except N, CA, C and O. The second O at the end of a chain (OXT) is left out too. Gly has none of these atoms, and so no value |

The backbone O counts only in the first set. Ligands, ions and hydrogens are ignored.

**Each average is made within one model first.** `model_pLDDT` is the average over the atoms of a whole model, in which each atom counts once, and `per_residue_pLDDT` the average over the atoms of one residue in one model. The mean and the median are then taken **over the models**.

**Spread.** The mean is given with the SD (n − 1), and the median with MAD_scaled, the median absolute deviation × 1.4826. This factor makes it equal to the SD when the values are normally distributed. A few unusual models change the mean and the SD, but hardly the median and MAD_scaled.

**Limits.** The dotted lines of the plots, at 90, 70 and 50, are those of the [AlphaFold Protein Structure Database](https://alphafold.ebi.ac.uk): very high confidence above 90, high from 70, low from 50, and very low below 50. Residues whose mean **or** median is below 50 are proposed for `--exclude`, once by the backbone and once by the side chain. In the second proposal, Gly is judged by its backbone, so that it does not leave gaps in a disordered part. For the same reason, a single residue that lies between two proposed ones is proposed too, even if its own pLDDT is 50 or more.

### Best and worst ranked models

The 20% of the models that AlphaFold 3 ranks best are compared with the 20% that it ranks worst (`--top-bottom`), by the RMSF and the mean pLDDT of their backbone (N, CA, C). The rank is the one that `af3_ensemble_sort.py` puts in the names. If the names have none, it comes from the `ranking_score`. Above 50%, some models are in both groups. With 100%, there is one group, of all the models, and no rank is needed.

**The core** is the part of the backbone that hardly moves. It is found with **all** the models, by the same method as `af3_ensemble_dedup.py --suggest rmsf`: the models are superposed on their backbone atoms, the residue with the highest RMSF is dropped, and the rest is superposed again, until every residue left has an RMSF below `--core-cutoff` (0.5 Å). A higher value gives a larger core. In the example, values from 0.5 to 1.5 Å give 104 to 117 residues.

**The RMSF** of a residue is the square root of the mean squared distance of its N, CA and C atoms to their mean positions. Each group is superposed on the core, and compared with **its own** mean structure. So the RMSF tells how much the models of a group differ from each other, not how far one group is from the other.

With several protein chains, each chain has its own core and is superposed by itself. The movement of a chain relative to the others is then not seen.

## Frequencies and comparisons

An interaction counts once per model, however many atoms take part. Its **frequency** is the percentage of models that have it.

When two ensembles share no model, each difference has a **95% interval**. It is computed by resampling whole seeds 1000 times, rather than single models, because the models of one seed may resemble each other. No correction is made for the number of comparisons.

When they share models, as a reduced ensemble does with the full one, no interval is given.

## Reducing an ensemble

![The three steps of the reduction](images/method_reduction.png)

*Left: models of the example superposed on the core. Middle: the selection, shown on invented points; every model lies within `eps` of a kept one. Right: adding back, with an invented example.*

### 1. Compare the models

All models are superposed once on the **core**, the residues that do not move. The RMSD between two models is then taken over the **measured** residues, without superposing them again, so that a loop that moves counts as moving. The backbone atoms N, CA and C are used by default (`--atoms`).

Both sets of residues can be given, or are suggested:

- **`--suggest ca-ca`**, also used when none is given: residues whose distances to the others vary most are dropped, until the spread is at most `--core-cutoff` (0.5 Å) for all. No superposition is needed.
- **`--suggest rmsf`**: the models are superposed, the core residue that moves most is dropped, and this is repeated until all move less than `--core-cutoff`.

The two cutoffs are different quantities, so the same value does not give the same core.

A very flexible loop can have a threshold of its own (`--flex-loops`, `--eps-flex-loop`). Two models are then redundant only if they are close by both measures.

### 2. Keep the fewest models that cover the ensemble

Two models are redundant when their RMSD is at most `--eps` (0.3 Å by default). The program looks for the fewest models such that **every model lies within `eps` of a kept one**, and no two kept ones are within `eps` of each other. The number of models in a cluster plays no part: one odd model weighs as much as a hundred similar ones.

| `--method` | How |
|---|---|
| `cover` (default) | the fewest models, by local search and integer programming; the smallest number possible is also computed |
| `farthest` | adds the model farthest from those already kept, until all are covered; fast, but keeps more |
| `minimax` | cuts a minimax-linkage tree [[14](#references)] at the threshold, with one representative per cluster |

The model with the best `ranking_score` is always kept, and better ranked models are preferred when this costs nothing (`--prefer-rank`).

### 3. Add back what the RMSD does not see

Two models can be within 0.3 Å and still differ by a hydrogen bond. These options find the states that no kept model has, and add back the fewest models that restore them:

- **`--keep-interactions`**: the interactions measured by the other programs. Each must be formed in one kept model, and not formed in another, if the ensemble has both.
- **`--phipsi 90`**: backbone states. Each residue of each model must have a kept model within 90° for φ and for ψ.
- **`--phipsi-joint 30`**: combinations of backbone states. Each model must have one kept model within 30° for φ and for ψ, at all the measured residues at once.
- **`--contacts`**: contacts between side chains (4.5 Å) and hydrogen bonds (3.5 Å, with angles above 90°, without hydrogens). It needs no other program, but its definitions are simpler than those above.

By default even a state seen in a single model is kept, because how often AlphaFold 3 shows a state says little about its importance. `--interaction-min-count` and `--contact-min-count` change this.

With both `--contacts` and an ASA in the folder of `--keep-interactions`, side-chain contacts are ignored when at least one of the two residues is exposed in every model, as such contacts come and go at the surface. `--exposed-contacts` keeps them.

### 4. Score the result

All scores except the phi/psi coverage rest on the similarity of two models, exp(−RMSD / `eps`): 1 when identical, 0.37 at the threshold.

- **Diversity retained:** the effective number of different models that a set can hold, following Leinster & Cobbold [[15](#references)], in the kept set over the full one.
- **Evenness:** how evenly the kept models share the diversity of their set, from 0 to 1.
- **Vendi score** [[16](#references)]: the effective number of different models, from the eigenvalues of the similarity matrix. It runs from 1 (all identical) to the number of models (all different). Every model counts equally, so crowding lowers it.
- **Phi/psi coverage:** at each residue, the distance between two models is the larger of their φ and ψ differences, taken around the circle (0 to 180°). The *maximum distance* is the largest distance from a model of the full ensemble to its nearest kept one. It is the covering radius of the kept models, and also the Hausdorff distance between the two ensembles, as one is part of the other. The *coverage* is the percentage of all models, kept ones included, that have a kept one within 5°, 10° and 20°. `--phipsi` uses the same distance, so its value is an upper limit of the maximum distance at the measured residues.
- **Phi/psi combinations:** the same, when one kept model must represent several residues. The distance between two models is then the largest φ or ψ difference over these residues: two of them for `phipsi_pairs`, all the measured ones for the value that `--phipsi-joint` limits. The *dihedral RMSD* is √(Σ(Δφ² + Δψ²) / 2N) over the N measured residues, each difference being taken around the circle. It is never larger than the largest difference.
- **Phi/psi and contact Vendi scores:** the same on backbone angles, residue by residue, and on the contacts and hydrogen bonds that two models share. They use neither the RMSD nor `eps`.

[Reading the results](results.md#the-scores) says what to look for. The exact formulas are in `python af3_ensemble_dedup.py --help`.

## For a methods section

Adapt this to what you used, and give the version (`git log -1 --format=%h`) and all settings that you changed. They are recorded in `run.log`.

> Ensembles of AlphaFold 3 models [1] were analysed with af3_ensemble_tools (S. Gagné, Université Laval, https://github.com/Labo-Gagne-at-ULaval/af3_ensemble_tools, version ...). Models were ranked by the AlphaFold 3 ranking score, calculated without the ions. Hydrogens were added with UCSF ChimeraX [2]. Hydrogen bonds were identified by the criteria of Mills and Dean [4], relaxed by 0.4 Å and 20°. Salt bridges were defined by a distance of 4.0 Å or less between side-chain oxygen atoms of Asp or Glu and nitrogen atoms of Lys or Arg [6], and hydrophobic interactions by a distance of 5.0 Å or less between side-chain carbon or sulphur atoms of non-polar residues [7]. Solvent accessible surface areas were computed by the method of Lee and Richards [9] with a probe of 1.4 Å and ProtOr radii [10], and divided by the maximum values of Tien et al. [12]; residues above 25% were considered exposed. Backbone conformations were classified by ABEGO regions [13]. Frequencies are percentages of models, not thermodynamic populations. The ensemble was reduced to the fewest models such that each model lay within a backbone RMSD of 0.3 Å of a retained one after superposition on the rigid core; models were then added back so that every measured interaction was represented in both its formed and broken states.

## References

1. Abramson J et al. (2024) *Nature* 630, 493. [doi](https://doi.org/10.1038/s41586-024-07487-w) (AlphaFold 3)
2. Meng EC et al. (2023) *Protein Sci* 32, e4792. [doi](https://doi.org/10.1002/pro.4792) (ChimeraX)
3. Word JM et al. (1999) *J Mol Biol* 285, 1735. [PubMed](https://pubmed.ncbi.nlm.nih.gov/9917408/) (Reduce)
4. Mills JEJ, Dean PM (1996) *J Comput-Aided Mol Des* 10, 607. [doi](https://doi.org/10.1007/BF00134183) (hydrogen bonds)
5. Baker EN, Hubbard RE (1984) *Prog Biophys Mol Biol* 44, 97. [PubMed](https://pubmed.ncbi.nlm.nih.gov/6385134/) (hydrogen bonds)
6. Barlow DJ, Thornton JM (1983) *J Mol Biol* 168, 867. [doi](https://doi.org/10.1016/S0022-2836%2883%2980079-5) (salt bridges)
7. Tina KG, Bhadra R, Srinivasan N (2007) *Nucleic Acids Res* 35, W473. [doi](https://doi.org/10.1093/nar/gkm423) (PIC)
8. Salentin S et al. (2015) *Nucleic Acids Res* 43, W443. [doi](https://doi.org/10.1093/nar/gkv315) (PLIP)
9. Lee B, Richards FM (1971) *J Mol Biol* 55, 379. [PubMed](https://pubmed.ncbi.nlm.nih.gov/5551392/) (accessible surface)
10. Tsai J et al. (1999) *J Mol Biol* 290, 253. [PubMed](https://pubmed.ncbi.nlm.nih.gov/10388571/) (ProtOr radii)
11. Mitternacht S (2016) *F1000Research* 5, 189. [doi](https://doi.org/10.12688/f1000research.7931.1) (FreeSASA)
12. Tien MZ et al. (2013) *PLoS ONE* 8, e80635. [doi](https://doi.org/10.1371/journal.pone.0080635) (maximum ASA)
13. Wintjens RT, Rooman MJ, Wodak SJ (1996) *J Mol Biol* 255, 235. [doi](https://doi.org/10.1006/jmbi.1996.0020) (ABEGO)
14. Bien J, Tibshirani R (2011) *J Am Stat Assoc* 106, 1075. [doi](https://doi.org/10.1198/jasa.2011.tm10183) (minimax linkage)
15. Leinster T, Cobbold CA (2012) *Ecology* 93, 477. [doi](https://doi.org/10.1890/10-2402.1) (diversity)
16. Friedman D, Dieng AB (2023) *Transactions on Machine Learning Research*. [arXiv](https://arxiv.org/abs/2210.02410) (Vendi score)
