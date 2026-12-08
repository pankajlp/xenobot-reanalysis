# Xenobot transcriptomics: reanalysis of GSE275807

Paper: Pai VP, Pio-Lopez L, Sperry MM, Erickson P, Tayyebi P, Levin M. "Basal Xenobot transcriptomics reveals
changes and novel control modality in cells freed from organismal influence." *Communications Biology* 8
(2025). doi:10.1038/s42003-025-08086-9 (PMC12015265).

Data: GEO GSE275807. It holds RSEM gene counts for 3 pools of day-7 Xenobots (50 per pool) and 3 pools of
stage 35/36 embryos (10 per pool), plus the paper's Supplementary Data (gene lists).
Comparator: GEO GSE215373 (Walentek lab). These are ordinary *X. laevis* animal-cap explants, the same
starting tissue as Xenobots, grown as mucociliary organoids without any Xenobot protocol. I used the
uninjected controls only: 2 experiments, sampled at stages 10.5, 16, 25 and 32.

Rerun everything with `./run_all.sh`. It takes about 15 seconds.

## The central design issue
Xenobots are made only from ectoderm (animal-cap cells), and the comparison group is whole embryos.
Any gene of tailbud-stage epidermis will look "up in Xenobots" simply because the embryo also contains
muscle, gut, notochord, brain and other tissues, which dilute it. The authors know this. To correct for it,
they removed every gene expressed by epidermal cell types in a **stage-22** single-cell atlas, and called
the rest "uniquely upregulated in Xenobots". Xenobots and the comparison embryos, however, are at the
equivalent of **stage 35/36**. The test below asks whether that subtraction is enough.

## 1. The differential-expression pipeline mostly reproduces
Script: `reproduce.R`. The lab's stated pipeline is: CPM > 0.6 in ≥ 3 samples, TMM, voom, then limma.
| | Paper | Rerun |
|---|---|---|
| Genes after filter | 28,009 | 26,736 |
| TMM factors | 0.78–1.28 | 0.88–1.22 |
| Up (FDR < 0.05, log2FC > 2) | 1,962 | 1,537 |
| Down (FDR < 0.05, log2FC < −2) | 5,053 | 5,463 |
| Paper's Supp Data 2 genes found in our up set | — | 81% of those present after filtering |

- The sample labels are as GEO describes. "Ctrl" means Xenobot: muscle genes such as *actc1* and *tnni2*
  are about 100× lower in those samples, and the epidermal genes *foxj1* and *itln1* are higher.
- Adding the library pairing or one surrogate variable barely changes the counts. Using the two surrogate
  variables that `num.sv` estimates collapses the result to 521 up and 427 down. With six samples, two
  surrogate variables absorb most of the group difference.
- The gene count and normalization factors do not match exactly. The library numbers run from S01 to S18,
  so the lab probably filtered and normalized a larger joint matrix than the six samples on GEO. The
  direction and scale of the result reproduce.

## 2. "Greater inter-individual variability": mostly a multiplier in the method
Script: `variability.R`. The paper computes per-individual variability as σ = SE × √n, where SE is the
standard deviation across the three pools, n = 50 for Xenobot pools and n = 10 for embryo pools. It then
reports that 96.06% of genes have a higher CV (coefficient of variation) in Xenobots.

| Method | Genes with higher CV in Xenobots | Median CV ratio, Xenobot/embryo |
|---|---|---|
| Paper's method (raw counts, ×√50 vs ×√10) | **96.5%** (reproduces 96.06%) | 5.5 |
| Raw counts, pool-level CV (no √n) | 85.6% | 2.5 |
| TMM-normalized, ×√50 vs ×√10 | 89.4% | 3.2 |
| **TMM-normalized, pool-level CV (no √n)** | **65.5%** | **1.4** |

- **The √n step alone makes Xenobot CVs √(50/10) = 2.24× larger** when the pools vary equally. That holds
  for every gene, before any biology.
- The step also assumes that all variation between pools comes from which individuals ended up in each
  pool. RNA extraction, library preparation and sequencing add variation that does not shrink with pool
  size, so the conversion from pool variability to individual variability is not valid.
- Using raw counts also folds library-size differences into the CVs.
- With normalized data and no multiplier, Xenobot pools are modestly more variable than embryo pools:
  65% of genes, with a median ratio of 1.4. The pools of each kind look equally tight overall: within-group
  sample correlations are 0.969–0.982 for Xenobots and 0.977–0.981 for embryos. Three pools of each cannot
  say whether individual Xenobots vary more.
- My mean CV for Xenobots (2.59) matches the paper's (2.61), but my mean CV for embryos (0.53) does not
  (paper 1.25). I could not find a computation that reproduces 1.25.

## 3. The "uniquely upregulated" genes are normal tailbud-stage epidermis genes
Script: `organoid.R`. For each of the paper's lists, I looked the genes up in ordinary animal-cap organoids
(GSE215373 controls). Matching is by base gene symbol, with the homeolog suffix removed, as in the paper's
lists.

| Gene list | Matched genes | Expressed in st-32 organoids | Rise in organoids after st 16 | Median CPM: Xenobot / st-32 organoid / embryo |
|---|---|---|---|---|
| All Xenobot up-genes (rerun) | 903 | 87% | 37% | 19 / 22 / 3 |
| Supp Data 2 (1,742) | 1,083 | 83% | 35% | 17 / 18 / 3 |
| Supp Data 3 (1,078) | 682 | 91% | 33% | 25 / 29 / 6 |
| **Supp Data 4 (final 537)** | **312** | **86%** | **39%** | **20 / 21 / 6** |
| All genes expressed in Xenobots (baseline) | 12,659 | 86% | 21% | 15 / 17 / 14 |

- **The final "unique" genes are expressed in ordinary animal-cap organoids at the same level as in
  Xenobots.** The median log2 ratio of Xenobot to organoid is −0.04. For all genes it is −0.18, which
  reflects the offset between the two labs. The same genes are about 3.4× higher in Xenobots than in whole
  embryos (median log2 ratio +1.75).
- Only 9.0% of the final set are more than 4-fold higher in Xenobots than in organoids. The background rate
  for all genes is 6.9%.
- **They are late epidermal genes, so a stage-22 atlas misses them.** 39% of the final set rise more than
  2-fold in organoids after stage 16, against 21% of all genes. For example, *msln* goes from 2 CPM at
  stage 16 to 70 at stage 25 and 296 at stage 32. *itln1* rises to about 9,000 CPM by stage 32.
- The caveats are that the organoids come from a different lab, stage 32 is not quite 35/36, and the
  library preps differ. The calibration on all genes shows the cross-lab offset is small.

Conclusion: the 537 genes are mostly what ordinary larval epidermis expresses by tailbud stages. This data
gives no sign that they are specific to the Xenobot shape or behaviour.

## 4. The "sound perception" genes
Script: `sound.R`. The paper lists the gene members of its network clusters only inside figure images. I
therefore took the genes in the final set that carry a GO annotation for sensory perception of sound or of
mechanical stimulus. There are 7: BSND, KCNQ1, MYO15A, SLC26A4, TMC2, TMC7 and TNF. Four can be matched
in both datasets, and **all four are expressed in plain stage-32 organoids at or above the Xenobot level.**
BSND, KCNQ1 and SLC26A4 are ion-transport genes, and the skin's ionocytes use the same kind of machinery.
This does not test the behavioural experiment, Xenobots responding to 300 Hz vibration. It only shows that
the transcriptome gives no specific support for a hearing program.

## 5. Thanatotranscriptome: a modest enrichment of stress genes
Script: `thanato_ages.R`. The paper reports 19 of 537 genes (3.5%) against 1.6% of its control list, with
no statistical test.
| Comparison | Share in set | Background | OR | p |
|---|---|---|---|---|
| Final 537 vs paper's epidermal control | 3.5% | 1.6% | 2.21 | 0.006 |
| Final 537 vs all tested genes | 4.0% | 2.0% | 2.06 | 0.018 |
| All up-genes vs all tested genes | 3.4% | 2.0% | 1.73 | 0.036 |

The enrichment is real but small, about 2× and 14–19 genes. Those genes are mostly immediate-early and
stress-response genes: ATF3, EGR1, FOSB, GADD45A, SOCS3, IL1B and DDIT3. Tissue cut out of an embryo and
cultured for a week would be expected to switch on that kind of program. This data cannot tell a
"thanatotranscriptome" apart from an ordinary wound or stress response.

## 6. Gene ages: depleted of the oldest genes, enriched for young ones
Script: `thanato_ages.R`. The paper used its own phylostratR run on *X. laevis*. That gene-age table is not
public, so I mapped genes to human symbols and used Liebeskind et al. 2016 consensus ages.
| Set | All life + Eukaryota | Opisthokonta + Eumetazoa | Vertebrata + Mammalia |
|---|---|---|---|
| Final 537 | **40.9%** | 37.2% | 22.0% |
| Paper's epidermal control | 51.9% | 32.6% | 15.5% |
| All tested genes | 53.0% | 33.2% | 13.8% |

- Compared with either background, the final set is **depleted** of the oldest genes: OR 0.61–0.64,
  p = 2e-7 to 2e-5. It is enriched for vertebrate- and mammal-specific genes.
- It shows a small excess at the animal-origin strata (37% vs 33%), but this is not significant (p ≈ 0.07).
  This is the stratum where the paper reports its enrichment (Metazoa, Eumetazoa, Bilateria).
- So "particularly evolutionarily ancient" does not hold under this age table. Caveats: this is a
  different age method, and only 354 of the 537 genes could be mapped by name.

## 7. What holds up
- The Xenobot vs embryo differential expression reproduces in scale and direction.
- The thanatotranscriptome gene overlap is statistically higher than chance, though modest and
  non-specific.
- There is some extra pool-to-pool variability in Xenobots (65% of genes, about 1.4×), but far less than
  the paper reports.
- This reanalysis does not touch the behavioural result, the change in motion under vibration.

## Not checked
- The DAVID and network-clustering enrichments themselves. Gene membership is not given in machine-readable
  form.
- The paper's phylostratR assignments, which are not public.
- Raw reads were not re-aligned. GEO's RSEM counts were used as given.
