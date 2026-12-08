# Reproduce the GSE275807 (basal Xenobot vs stage 35/36 embryo) differential expression
# described in Pai et al., Commun Biol 2025 (doi 10.1038/s42003-025-08086-9) and on GEO:
# edgeR filter CPM > 0.6 in >= 3 samples (-> 28,009 genes), TMM (factors 0.78-1.28), voom, limma.
# The paper also mentions surrogate variable analysis and batch correction; tried here as variants.
suppressPackageStartupMessages({ library(limma); library(edgeR); library(sva) })
dir.create("out", showWarnings = FALSE)

raw <- read.delim(gzfile("data/GSE275807_rsem_gene_counts.tsv.gz"), row.names = 1, check.names = FALSE)
colnames(raw) <- gsub("^rsem/|\\.genes\\.results$", "", colnames(raw))
counts <- round(as.matrix(raw))
# GEO lists samples 1-3 as Xenobots and 4-6 as embryos; the column order of the lab's plotting file
# (S01/S07/S13 "Ctrl", then S06/S12/S18 "Emb") matches that, so "Ctrl" = Xenobot.
grp <- factor(ifelse(grepl("Ctrl", colnames(counts)), "Xenobot", "Embryo"), levels = c("Embryo", "Xenobot"))
# Library numbers come in pairs (S01/S06, S07/S12, S13/S18): one Xenobot and one embryo per run of six.
pair <- factor(c(S01_Ctrl = 1, S06_Emb = 1, S07_Ctrl = 2, S12_Emb = 2, S13_Ctrl = 3, S18_Emb = 3)[colnames(counts)])
print(data.frame(sample = colnames(counts), group = grp, pair = pair, Mreads = round(colSums(counts) / 1e6, 2)))

# sanity check on identity: muscle/notochord/gut markers should be embryo-only
mk <- c("actc1.S", "myh3.L", "tnni2.L", "shh.L", "nkx2-5.L", "xk81a1.L", "foxj1.L", "itln1.L")
mk <- mk[mk %in% rownames(counts)]
cat("\nMarker CPM (identity check):\n"); print(round(cpm(counts)[mk, ], 1))

x <- DGEList(counts)
keep <- rowSums(cpm(x) > 0.6) >= 3
x <- normLibSizes(x[keep, , keep.lib.sizes = FALSE])
cat(sprintf("\nGenes after filter: %d (paper 28,009); TMM factors %.2f-%.2f (paper 0.78-1.28)\n",
            nrow(x), min(x$samples$norm.factors), max(x$samples$norm.factors)))
saveRDS(x, "out/dgelist.rds")

fitde <- function(des, label, coef = "grpXenobot") {
  y <- voom(x, des); f <- eBayes(lmFit(y, des)); tt <- topTable(f, coef = coef, number = Inf, sort.by = "none")
  r <- data.frame(model = label, up_FDR05_lFC2 = sum(tt$adj.P.Val < 0.05 & tt$logFC > 2),
                  down_FDR05_lFC2 = sum(tt$adj.P.Val < 0.05 & tt$logFC < -2),
                  up_FDR05_lFC1 = sum(tt$adj.P.Val < 0.05 & tt$logFC > 1),
                  down_FDR05_lFC1 = sum(tt$adj.P.Val < 0.05 & tt$logFC < -1))
  list(tt = tt, row = r)
}
d0 <- model.matrix(~grp)
m <- list(fitde(d0, "group only"), fitde(model.matrix(~grp + pair), "group + pair"))
# SVA on voom logCPM, as in the lab's other reports (num.sv estimated, then forced to 1)
lc <- voom(x, d0)$E
nsv <- num.sv(lc, d0); cat("num.sv estimate:", nsv, "\n")
for (k in unique(c(max(nsv, 1), 1))) {
  sv <- sva(lc, d0, model.matrix(~1, data.frame(g = grp)), n.sv = k)$sv
  m[[length(m) + 1]] <- fitde(cbind(d0, sv), sprintf("group + %d SV", k))
}
tab <- do.call(rbind, lapply(m, `[[`, "row"))
cat("\nPaper: 1,962 up and 5,053 down (FDR < 0.05, |logFC| > 2)\n"); print(tab, row.names = FALSE)
write.csv(tab, "out/deg_counts.csv", row.names = FALSE)
main <- m[[1]]$tt; main$gene <- rownames(main)
write.csv(main, "out/limma_xenobot_vs_embryo.csv", row.names = FALSE)

# overlap of our up-genes with the paper's first list (Supplementary Data 2, 1,742 genes after
# subtracting stage-22 epidermal-progenitor genes; it is a subset of their 1,962)
s2 <- readxl::read_excel("data/supp/42003_2025_8086_MOESM4_ESM.xlsx", col_names = FALSE)[[1]]
s2 <- unique(s2[!is.na(s2)])
# Supp Data 2 uses base symbols (homeolog suffix .L/.S removed), so compare at that level
base <- function(g) sub("\\.(L|S)$", "", g)
for (i in seq_along(m)) {
  up <- unique(base(rownames(m[[i]]$tt)[m[[i]]$tt$adj.P.Val < 0.05 & m[[i]]$tt$logFC > 2]))
  inD <- s2 %in% base(rownames(x))
  cat(sprintf("%-14s up base-symbols %5d; Supp Data 2 (n=%d, %d present in filtered data): %d in our up set (%.1f%% of present)\n",
              m[[i]]$row$model, length(up), length(s2), sum(inD), sum(s2 %in% up), 100 * sum(s2 %in% up) / sum(inD)))
}
