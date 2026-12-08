# Thanatotranscriptome and gene-age claims, tested against proper backgrounds.
# Paper: 19 of 537 "unique" Xenobot genes (3.5%) are thanatotranscriptome genes vs 1.6% of a control
#        list (2,635 genes expressed in stage-22 epidermal cell types). No test is reported.
# Paper: unique Xenobot genes are enriched in old strata (Metazoa/Eumetazoa/Bilateria) vs the same
#        epidermal control list (chi-square p < 0.001), using a phylostratR run on X. laevis.
# Here the Xenopus genes are mapped to human symbols by name (upper-case base symbol, as for most
# X. laevis genes); gene ages are Liebeskind et al. 2016 consensus ages for human genes.
suppressPackageStartupMessages({ library(edgeR); library(limma) })
rd <- function(n) { v <- readxl::read_excel(sprintf("data/supp/42003_2025_8086_MOESM%d_ESM.xlsx", n), col_names = FALSE)[[1]]; unique(toupper(v[!is.na(v)])) }
uniq <- rd(6); ctrl <- rd(10); than <- rd(11); than_in <- rd(12)
cat(sprintf("Lists: unique %d, control %d, thanato %d, thanato-in-unique (paper) %d\n",
            length(uniq), length(ctrl), length(than), length(than_in)))

# background: every base-symbol gene tested in GSE275807 that maps to an HGNC symbol
hg <- read.delim("data/hgnc_complete_set.txt", quote = "", stringsAsFactors = FALSE)
raw <- read.delim(gzfile("data/GSE275807_rsem_gene_counts.tsv.gz"), row.names = 1, check.names = FALSE)
bs <- rowsum(round(as.matrix(raw)), sub("\\.(L|S)$", "", rownames(raw)))
d <- DGEList(bs); d <- normLibSizes(d[rowSums(cpm(d) > 0.6) >= 3, , keep.lib.sizes = FALSE])
isX <- grepl("Ctrl", colnames(d)); des <- model.matrix(~isX)
tt <- topTable(eBayes(lmFit(voom(d, des), des)), coef = 2, number = Inf, sort.by = "none")
tested <- intersect(toupper(rownames(tt)), hg$symbol)
upall <- intersect(toupper(rownames(tt)[tt$adj.P.Val < 0.05 & tt$logFC > 2]), hg$symbol)
downall <- intersect(toupper(rownames(tt)[tt$adj.P.Val < 0.05 & tt$logFC < -2]), hg$symbol)
cat(sprintf("Tested genes mapping to human symbols: %d; all up: %d; all down: %d\n", length(tested), length(upall), length(downall)))

# ---------------- thanatotranscriptome
fis <- function(set, bg, label) {
  set <- intersect(set, bg); a <- sum(set %in% than); b <- length(set)
  A <- sum(bg %in% than); B <- length(bg); bgo <- setdiff(bg, set)
  ft <- fisher.test(matrix(c(a, b - a, sum(bgo %in% than), length(bgo) - sum(bgo %in% than)), 2))
  data.frame(comparison = label, set_n = b, thanato_in_set = a, pct_set = round(100 * a / b, 2),
             pct_background = round(100 * A / B, 2), odds_ratio = round(ft$estimate, 2), p = signif(ft$p.value, 2))
}
th <- rbind(
  { u <- uniq; c0 <- ctrl; a <- sum(u %in% than); c1 <- sum(c0 %in% than)
    ft <- fisher.test(matrix(c(a, length(u) - a, c1, length(c0) - c1), 2))
    data.frame(comparison = "paper: unique (537) vs epidermal control (2,635)", set_n = length(u), thanato_in_set = a,
               pct_set = round(100 * a / length(u), 2), pct_background = round(100 * c1 / length(c0), 2),
               odds_ratio = round(ft$estimate, 2), p = signif(ft$p.value, 2)) },
  fis(uniq, tested, "unique (537) vs all tested genes"),
  fis(upall, tested, "all up-genes vs all tested genes"),
  fis(downall, tested, "all DOWN-genes vs all tested genes"),
  fis(ctrl, tested, "epidermal control list vs all tested genes"))
cat("\nThanatotranscriptome genes:\n"); print(th, row.names = FALSE)
cat("Thanato genes in the unique set:", paste(sort(intersect(uniq, than)), collapse = ", "), "\n")
write.csv(th, "out/thanato.csv", row.names = FALSE)

# ---------------- gene ages
ages <- read.csv("data/ages/main_HUMAN.csv", stringsAsFactors = FALSE); names(ages)[1] <- "uniprot"
hp <- hg[hg$uniprot_ids != "", ]
up_ <- strsplit(hp$uniprot_ids, "\\|")
map <- merge(data.frame(symbol = rep(hp$symbol, lengths(up_)), uniprot = unlist(up_)), ages[, c("uniprot", "modeAge")])
map <- map[!duplicated(map$symbol), ]
age <- setNames(map$modeAge, map$symbol)
lev <- c("Cellular_organisms", "Euk_Archaea", "Euk+Bac", "Eukaryota", "Opisthokonta", "Eumetazoa", "Vertebrata", "Mammalia")
grpAge <- function(a) { a <- as.character(a)
  a[a %in% lev[1:3]] <- "All life"; factor(a, levels = c("All life", lev[4:8])) }
tab <- function(set) { a <- grpAge(age[intersect(set, names(age))]); round(100 * prop.table(table(a)), 1) }
at <- rbind(`unique (537)` = tab(uniq), `epidermal control (2,635)` = tab(ctrl),
            `all up-genes` = tab(upall), `all tested genes` = tab(tested), `all down-genes` = tab(downall))
cat("\nGene-age distribution (% of genes with an age; Liebeskind 2016 human consensus):\n"); print(at)
anim <- function(set) { a <- grpAge(age[intersect(set, names(age))]); c(n = length(a), animal = sum(a %in% c("Opisthokonta", "Eumetazoa")), old = sum(a %in% c("All life", "Eukaryota"))) }
cmp <- function(s1, s0, l) { x1 <- anim(s1); x0 <- anim(setdiff(s0, s1))
  do.call(rbind, lapply(c("animal", "old"), function(k) { ft <- fisher.test(matrix(c(x1[k], x1["n"] - x1[k], x0[k], x0["n"] - x0[k]), 2))
    data.frame(comparison = l, strata = ifelse(k == "animal", "Opisthokonta+Eumetazoa", "All life+Eukaryota"),
               pct_set = round(100 * x1[k] / x1["n"], 1), pct_ref = round(100 * x0[k] / x0["n"], 1),
               odds_ratio = round(ft$estimate, 2), p = signif(ft$p.value, 2)) })) }
ag <- rbind(cmp(uniq, ctrl, "unique vs epidermal control (paper's comparison)"),
            cmp(uniq, tested, "unique vs all tested genes"),
            cmp(upall, tested, "all up vs all tested genes"),
            cmp(ctrl, tested, "epidermal control vs all tested genes"))
print(ag, row.names = FALSE)
write.csv(at, "out/ages_distribution.csv"); write.csv(ag, "out/ages_tests.csv", row.names = FALSE)
