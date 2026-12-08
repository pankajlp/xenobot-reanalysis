# Check the "Xenobots have greater inter-individual variability" claim (paper Fig 2).
# Paper method: on raw counts of the 28,009 filtered genes, drop genes with a 0 in any pool (-> 25,276),
# SE = SD across the 3 pools; sigma = SE * sqrt(n) with n = 50 Xenobots / 10 embryos per pool;
# CV = sigma / mean. Reported: 96.06% of genes have CV_X > CV_E; mean CV_X 2.61, CV_E 1.25.
suppressPackageStartupMessages({ library(edgeR) })
x <- readRDS("out/dgelist.rds")
cnt <- x$counts; isX <- grepl("Ctrl", colnames(cnt))
cnt <- cnt[rowSums(cnt == 0) == 0, ]
cat("Genes with no zero count:", nrow(cnt), "(paper 25,276)\n")

cvs <- function(m, nX, nE) {
  cvX <- apply(m[, isX], 1, sd) * sqrt(nX) / rowMeans(m[, isX])
  cvE <- apply(m[, !isX], 1, sd) * sqrt(nE) / rowMeans(m[, !isX])
  c(frac_CVX_gt_CVE = mean(cvX > cvE), mean_CVX = mean(cvX), mean_CVE = mean(cvE),
    median_ratio = median(cvX / cvE))
}
cpmm <- cpm(x)[rownames(cnt), ]   # TMM-normalized CPM
res <- rbind(
  "paper method: raw counts, x sqrt(50) / x sqrt(10)" = cvs(cnt, 50, 10),
  "raw counts, pool-level CV (no sqrt(n))"            = cvs(cnt, 1, 1),
  "TMM CPM, x sqrt(50) / x sqrt(10)"                  = cvs(cpmm, 50, 10),
  "TMM CPM, pool-level CV (no sqrt(n))"               = cvs(cpmm, 1, 1))
print(round(res, 4))
cat(sprintf("\nsqrt(50/10) = %.3f: the multiplier alone makes CV_X %.2fx CV_E when pools vary equally.\n", sqrt(5), sqrt(5)))

# Library sizes: raw-count CVs include depth differences between pools
cat("\nLibrary sizes (M):\n"); print(round(colSums(x$counts) / 1e6, 2))
cat("TMM norm factors:\n"); print(round(x$samples$norm.factors, 3))

# What CV_X/CV_E ratio is needed to cross the 0.5 line once the multiplier is removed?
r_pool <- (apply(cpmm[, isX], 1, sd) / rowMeans(cpmm[, isX])) / (apply(cpmm[, !isX], 1, sd) / rowMeans(cpmm[, !isX]))
cat(sprintf("\nPool-level CV ratio X/E (TMM CPM): median %.2f, IQR %.2f-%.2f\n", median(r_pool),
            quantile(r_pool, .25), quantile(r_pool, .75)))

# Does pool-level variability track the pair structure (same run of six libraries)?
lc <- cpm(x, log = TRUE, prior.count = 2)
cat("\nSample correlation (logCPM, all filtered genes):\n"); print(round(cor(lc), 3))
write.csv(round(res, 4), "out/variability.csv")
