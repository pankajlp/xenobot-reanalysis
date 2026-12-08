# Are the paper's "uniquely upregulated in Xenobots" genes just what ordinary animal-cap epidermis
# expresses by tailbud stages? The paper removed epidermal genes using a STAGE-22 single-cell atlas,
# while Xenobots and the comparison embryos are stage 35/36 equivalents.
# Comparator: GSE215373 (Walentek lab), X. laevis animal-cap explants grown as mucociliary organoids,
# uninjected controls, 2 experiments x stages 10.5, 16, 25, 32 (no shaping, no Xenobot protocol).
suppressPackageStartupMessages({ library(edgeR); library(limma) })
base <- function(g) sub("\\.(L|S)$", "", g)
collapse <- function(m, key) { k <- base(key); r <- rowsum(m, k); r }

# ---- Xenobot data at base-symbol level (homeologs summed, as the paper's lists are)
raw <- read.delim(gzfile("data/GSE275807_rsem_gene_counts.tsv.gz"), row.names = 1, check.names = FALSE)
colnames(raw) <- gsub("^rsem/|\\.genes\\.results$", "", colnames(raw))
xc <- collapse(round(as.matrix(raw)), rownames(raw))
isX <- grepl("Ctrl", colnames(xc))
xd <- DGEList(xc); xd <- normLibSizes(xd[rowSums(cpm(xd) > 0.6) >= 3, , keep.lib.sizes = FALSE])
des <- model.matrix(~factor(isX))
tt <- topTable(eBayes(lmFit(voom(xd, des), des)), coef = 2, number = Inf, sort.by = "none")
xcpm <- cpm(xd)
xbotCPM <- rowMeans(xcpm[, isX]); embCPM <- rowMeans(xcpm[, !isX])
upX <- rownames(tt)[tt$adj.P.Val < 0.05 & tt$logFC > 2]
cat("Base-symbol genes tested:", nrow(tt), " up in Xenobots (FDR<.05, lFC>2):", length(upX), "\n")

# ---- organoid (plain animal cap) data
f <- sort(list.files("data/gse215373", "Ctrl_Counts", full.names = TRUE))
idmap <- read.delim(gzfile("data/gse215373/GSE215373_GEO-XenIDSymbol_Walentek_2022.txt.gz"))
oc <- sapply(f, function(p) { d <- read.delim(gzfile(p)); setNames(d[[2]], d[[1]]) })
colnames(oc) <- sub(".*_(E[12]S[0-9]+)Ctrl.*", "\\1", f)
sym <- idmap$GeneSymbol[match(rownames(oc), idmap$GeneID)]
oc <- collapse(oc[!is.na(sym), ], sym[!is.na(sym)])
ocpm <- cpm(normLibSizes(DGEList(oc)))
st <- sub("E[12]S", "", colnames(ocpm))
om <- sapply(c("10", "16", "25", "32"), function(s) rowMeans(ocpm[, st == s, drop = FALSE]))
o32min <- apply(ocpm[, st == "32"], 1, min)
cat("Organoid base symbols:", nrow(ocpm), " shared with Xenobot tested genes:", length(intersect(rownames(ocpm), rownames(tt))), "\n")

# ---- the paper's lists
rd <- function(n) { v <- readxl::read_excel(sprintf("data/supp/42003_2025_8086_MOESM%d_ESM.xlsx", n), col_names = FALSE)[[1]]; unique(v[!is.na(v)]) }
s2 <- rd(4)      # 1,742: up-genes minus stage-22 epidermal progenitor genes
s3 <- rd(5)      # 1,078: annotated, deduplicated
s4 <- rd(6)      # 537: after also removing stage-22 MCC/ionocyte/goblet genes, human orthologs
lower_hit <- function(v) { u <- rownames(tt); u[match(tolower(v), tolower(u))] }
sets <- list(
  "All up-genes in Xenobots (our rerun)" = upX,
  "Supp Data 2 (1,742)" = intersect(s2, rownames(tt)),
  "Supp Data 3 (1,078)" = na.omit(lower_hit(s3)),
  "Supp Data 4 (537, final 'unique' set)" = na.omit(lower_hit(s4)),
  "All genes expressed in Xenobots (CPM>1), baseline" = names(xbotCPM)[xbotCPM > 1])

shared <- intersect(rownames(tt), rownames(ocpm))
summ <- do.call(rbind, lapply(names(sets), function(k) {
  g <- intersect(sets[[k]], shared)
  data.frame(set = k, n_in_list = length(sets[[k]]), n_matched_to_organoid = length(g),
    pct_expressed_st32_organoid = round(100 * mean(o32min[g] > 1), 1),
    pct_expressed_st16_organoid = round(100 * mean(om[g, "16"] > 1), 1),
    pct_rising_after_st16 = round(100 * mean(log2((om[g, "32"] + 1) / (om[g, "16"] + 1)) > 1), 1),
    pct_rising_st25_to_32 = round(100 * mean(log2((om[g, "32"] + 1) / (om[g, "25"] + 1)) > 1), 1),
    median_CPM_xenobot = round(median(xbotCPM[g]), 1), median_CPM_st32_organoid = round(median(om[g, "32"]), 1),
    median_CPM_embryo = round(median(embCPM[g]), 1))
}))
cat("\nHow much of each gene list is already expressed by ordinary animal-cap organoids?\n")
print(summ, row.names = FALSE)
write.csv(summ, "out/organoid_overlap.csv", row.names = FALSE)

# Expression-level agreement: Xenobot vs st-32 organoid (different labs and library preps, so levels
# are rough), compared with Xenobot vs embryo, for the final 537-derived set
g <- intersect(sets[[4]], shared)
lx <- log2(xbotCPM[g] + 1); lo <- log2(om[g, "32"] + 1); le <- log2(embCPM[g] + 1)
cat(sprintf("\nFinal set (n=%d): log2CPM correlation Xenobot~organoid32 r = %.2f; Xenobot~embryo r = %.2f\n",
            length(g), cor(lx, lo), cor(lx, le)))
cat(sprintf("Median log2 ratio Xenobot/organoid32 = %.2f; Xenobot/embryo = %.2f\n", median(lx - lo), median(lx - le)))
cat(sprintf("Share > 4-fold above st-32 organoid: %.1f%%; > 4-fold above embryo: %.1f%%\n",
            100 * mean(lx - lo > 2), 100 * mean(lx - le > 2)))
# same numbers for all tested genes, to calibrate the cross-lab offset
ga <- intersect(names(xbotCPM)[xbotCPM > 1], shared)
cat(sprintf("Calibration, all genes expressed in Xenobots (n=%d): median log2 Xenobot/organoid32 = %.2f; >4-fold above organoid: %.1f%%\n",
            length(ga), median(log2(xbotCPM[ga] + 1) - log2(om[ga, "32"] + 1)), 100 * mean(log2(xbotCPM[ga] + 1) - log2(om[ga, "32"] + 1) > 2)))

# Genes the paper highlights
hl <- c("foxj1", "dnah9", "hydin", "otop1", "itln1", "msln", "spint2", "znf750", "tmc1", "otof", "strc",
        "atf3", "ddit3", "egr1", "fos", "jun", "ocm", "ocm4", "ocm2", "clic4", "sstr4", "tnmd", "ntm")
hl <- hl[hl %in% shared]
ht <- data.frame(gene = hl, in_final_set = hl %in% g, logFC_xenobot_vs_embryo = round(tt[hl, "logFC"], 2),
  CPM_xenobot = round(xbotCPM[hl], 1), CPM_embryo = round(embCPM[hl], 1),
  CPM_org16 = round(om[hl, "16"], 1), CPM_org25 = round(om[hl, "25"], 1), CPM_org32 = round(om[hl, "32"], 1))
cat("\nHighlighted genes:\n"); print(ht, row.names = FALSE)
write.csv(ht, "out/organoid_highlighted_genes.csv", row.names = FALSE)
