# Xenobot transcriptome reanalysis

This is an independent rerun of the RNA-seq analysis in:

> Pai VP, Pio-Lopez L, Sperry MM, Erickson P, Tayyebi P, Levin M. *Basal Xenobot transcriptomics reveals
> changes and novel control modality in cells freed from organismal influence.* Communications Biology
> (2025). doi:10.1038/s42003-025-08086-9

It uses the public data on GEO (GSE275807) and the paper's Supplementary Data. For comparison it adds
ordinary animal-cap organoids from GSE215373: the same starting tissue as Xenobots, made without the
Xenobot protocol. **[FINDINGS.md](FINDINGS.md) has the results.**

## Short version
- **The differential expression reproduces in scale.** The rerun finds 1,537 genes up and 5,463 down;
  the paper reports 1,962 and 5,053. 81% of the paper's first gene list falls in the rerun's up set.
- **The "greater variability" result comes mostly from the method.** Multiplying the pool SE by √50 for
  Xenobots and √10 for embryos makes Xenobot CVs 2.24× larger before any biology. With normalized data
  and no multiplier, Xenobot pools vary only modestly more: 65% of genes have a higher CV (not 96%), and
  the median ratio is 1.4×.
- **The 537 "uniquely upregulated" genes are normal tailbud epidermis genes.** Ordinary animal-cap
  organoids express them at the same level as Xenobots. Many switch on after stage 22, so the paper's
  stage-22 atlas subtraction could not remove them.
- **The "sound perception" genes are also expressed in plain organoids,** at or above Xenobot levels.
- **The thanatotranscriptome enrichment is real but small,** about 2× and mostly stress genes.
- **The gene-age claim doesn't hold.** The "unique" genes are depleted of the oldest genes and enriched
  for young, vertebrate-specific ones.

## Layout
| Path | What |
|---|---|
| `data/` | Every input as downloaded, with checksums in `SHA256SUMS`. `get_data.sh` re-downloads everything from source. |
| `reproduce.R` | The lab's pipeline (filter, TMM, voom, limma), with pair and surrogate-variable variants, and the overlap with the paper's list. |
| `variability.R` | The coefficient-of-variation analysis, run with and without the √n multiplier, on raw and normalized counts. |
| `organoid.R` | Each of the paper's gene lists looked up in ordinary animal-cap organoids (GSE215373). |
| `sound.R` | The sound and mechanosensation genes in the final set. |
| `thanato_ages.R` | Thanatotranscriptome enrichment and gene ages, tested against proper backgrounds. |
| `out/` | Every table and log from the committed run, plus `RUN_INFO.txt`, `sessionInfo.txt` and `OUTPUT_SHA256SUMS`. |

## Rerun it
```bash
Rscript install_packages.R   # limma, edgeR, sva, readxl, org.Hs.eg.db into ./Rlib
./run_all.sh                 # checks input checksums, reruns every script, rewrites out/
```
The committed run used R 4.6.1 and Bioconductor 3.24 on macOS arm64, and took about 15 seconds.

## Data sources
- **GSE275807** (Levin lab): RSEM gene counts, 3 Xenobot pools and 3 stage 35/36 embryo pools.
- **GSE277182** (Levin lab): stage 35 embryos raised in 0.1X and 0.75X MMR. Downloaded for reference;
  not used in the analyses.
- **GSE215373** (Walentek lab): animal-cap mucociliary organoids. Uninjected controls only: 2 experiments
  at stages 10.5, 16, 25 and 32.
- **The paper's Supplementary Data 1–10** (CC BY 4.0), via Europe PMC.
- **HGNC complete set** (CC0), and **Liebeskind, McWhite & Marcotte 2016** consensus gene ages.

## Limitations
- The organoids come from another lab, use a different library prep, and reach stage 32 rather than 35/36.
  Comparing all genes shows the cross-lab offset is small (median log2 −0.18).
- Genes are matched across datasets by base gene symbol. LOC genes mostly don't match.
- The gene ages are not the paper's phylostratR assignments, which are not public.
- The rerun's gene filter gives 26,736 genes, not 28,009. The lab probably normalized a larger joint
  matrix.

Corrections are welcome. Please open an issue.
