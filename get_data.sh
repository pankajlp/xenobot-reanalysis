#!/usr/bin/env bash
# Re-download every input from its original source. ./run_all.sh checks them against data/SHA256SUMS.
set -euo pipefail
cd "$(dirname "$0")/data"
G=https://ftp.ncbi.nlm.nih.gov/geo
# Xenobot vs stage 35/36 embryo (Pai et al. 2025)
curl -sSfO $G/series/GSE275nnn/GSE275807/matrix/GSE275807_series_matrix.txt.gz
curl -sSfO $G/series/GSE275nnn/GSE275807/suppl/GSE275807_rsem_gene_counts.tsv.gz
curl -sSfO $G/series/GSE275nnn/GSE275807/suppl/GSE275807_sv_adj_logCPM_for_plotting.tsv.gz
# companion dataset: stage 35 embryos in 0.1X vs 0.75X MMR (not used in the analyses, kept for reference)
mkdir -p gse277182 && (cd gse277182 &&
  curl -sSfO $G/series/GSE277nnn/GSE277182/matrix/GSE277182_series_matrix.txt.gz &&
  curl -sSfO $G/series/GSE277nnn/GSE277182/suppl/GSE277182_rsem_gene_counts.tsv.gz)
# comparator: plain animal-cap mucociliary organoids, uninjected controls (Walentek lab, GSE215373)
mkdir -p gse215373 && cd gse215373
curl -sSfO $G/series/GSE215nnn/GSE215373/matrix/GSE215373_series_matrix.txt.gz
curl -sSfO $G/series/GSE215nnn/GSE215373/suppl/GSE215373_GEO-XenIDSymbol_Walentek_2022.txt.gz
for i in 588:E1S10 589:E1S16 590:E1S25 591:E1S32 608:E2S10 609:E2S16 610:E2S25 611:E2S32; do
  g=GSM6634${i%%:*}; curl -sSfO $G/samples/GSM6634nnn/$g/suppl/${g}_${i##*:}Ctrl_Counts.tabular.txt.gz; done
cd ..
# the paper's Supplementary Data (CC BY 4.0), from Europe PMC
mkdir -p supp && curl -sSfL "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12015265/supplementaryFiles" -o supp/supp.zip
(cd supp && unzip -qo supp.zip '*.xlsx' && rm supp.zip)
# gene symbols (HGNC, CC0) and gene ages (Liebeskind, McWhite & Marcotte 2016)
curl -sSf https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt -o hgnc_complete_set.txt
mkdir -p ages && curl -sSfL https://raw.githubusercontent.com/marcottelab/Gene-Ages/master/Main/main_HUMAN.csv -o ages/main_HUMAN.csv
echo "done"
