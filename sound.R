# The "sensory perception of sound and mechanical stimuli" genes in the paper's final 537-gene set:
# are they specific to Xenobots, or expressed just as much by ordinary animal-cap organoids (GSE215373)?
# Gene membership of the paper's network cluster is shown only as an image, so the set here is the
# 537 genes annotated to GO:0007605 (sensory perception of sound) or GO:0050954 (sensory perception
# of mechanical stimulus), including descendant terms, in org.Hs.eg.db.
suppressPackageStartupMessages({ library(edgeR); library(AnnotationDbi); library(org.Hs.eg.db) })
base <- function(g) sub("\\.(L|S)$", "", g)
s4 <- readxl::read_excel("data/supp/42003_2025_8086_MOESM6_ESM.xlsx", col_names = FALSE)[[1]]
s4 <- unique(toupper(s4[!is.na(s4)]))
go <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = c("GO:0007605", "GO:0050954"),
                                             keytype = "GOALL", columns = "SYMBOL"))
snd <- sort(intersect(s4, unique(go$SYMBOL)))
cat(sprintf("Genes in the final 537 set with a sound/mechanosensation GO annotation: %d\n%s\n\n", length(snd), paste(snd, collapse = ", ")))

raw <- read.delim(gzfile("data/GSE275807_rsem_gene_counts.tsv.gz"), row.names = 1, check.names = FALSE)
colnames(raw) <- gsub("^rsem/|\\.genes\\.results$", "", colnames(raw))
xc <- rowsum(round(as.matrix(raw)), base(rownames(raw)))
xcpm <- cpm(normLibSizes(DGEList(xc))); isX <- grepl("Ctrl", colnames(xc))
f <- sort(list.files("data/gse215373", "Ctrl_Counts", full.names = TRUE))
idmap <- read.delim(gzfile("data/gse215373/GSE215373_GEO-XenIDSymbol_Walentek_2022.txt.gz"))
oc <- sapply(f, function(p) { d <- read.delim(gzfile(p)); setNames(d[[2]], d[[1]]) })
sym <- idmap$GeneSymbol[match(rownames(oc), idmap$GeneID)]
oc <- rowsum(oc[!is.na(sym), ], base(sym[!is.na(sym)]))
st <- sub(".*_E[12]S([0-9]+)Ctrl.*", "\\1", f)
ocpm <- cpm(normLibSizes(DGEList(oc)))
up <- function(v) { r <- rownames(xcpm)[match(tolower(v), tolower(rownames(xcpm)))]; r }
g <- up(snd); ok <- !is.na(g) & g %in% rownames(ocpm)
tab <- data.frame(gene = snd[ok], CPM_xenobot = round(rowMeans(xcpm[g[ok], isX, drop = FALSE]), 1),
  CPM_embryo = round(rowMeans(xcpm[g[ok], !isX, drop = FALSE]), 1),
  CPM_org_st25 = round(rowMeans(ocpm[g[ok], st == "25", drop = FALSE]), 1),
  CPM_org_st32 = round(rowMeans(ocpm[g[ok], st == "32", drop = FALSE]), 1))
tab$org32_ge_half_xenobot <- tab$CPM_org_st32 >= tab$CPM_xenobot / 2
print(tab, row.names = FALSE)
cat(sprintf("\nMatched to both datasets: %d of %d. In st-32 organoids at >= half the Xenobot level: %d; median CPM Xenobot %.1f, organoid %.1f, embryo %.1f\n",
            sum(ok), length(snd), sum(tab$org32_ge_half_xenobot), median(tab$CPM_xenobot), median(tab$CPM_org_st32), median(tab$CPM_embryo)))
write.csv(tab, "out/sound_genes.csv", row.names = FALSE)
