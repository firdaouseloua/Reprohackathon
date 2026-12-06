library(DESeq2) ###### Ajouter la version 1.16
library(tximport)
library(VennDiagram)

options(bitmapType = "cairo")  

files <- list.files("quantification", pattern = "_quant\\.sf$", full.names = TRUE)
names(files) <- substr(basename(files), 1, regexpr("_post", basename(files)) - 1)

#tx2gene <- read.delim("reference_files/tx2gene.tsv", header = TRUE, stringsAsFactors = FALSE)
txi <- tximport(files, type = "salmon", txOut = TRUE)

samples <- data.frame(
  sample    = names(files),
  infection = ifelse(grepl("^control", names(files)), "WT", "In"),
  day       = ifelse(grepl("11_day$", names(files)), "d11", "d33"),
  stringsAsFactors = FALSE
)

group <- factor(paste(samples$infection, samples$day, sep = "_"),
                levels = c("WT_d11", "In_d11", "WT_d33", "In_d33"))
coldata <- data.frame(group, row.names = samples$sample)
stopifnot(identical(rownames(coldata), colnames(txi$counts)))
print(table(group))   # attendu : 3 par groupe

dds0 <- DESeqDataSetFromTximport(txi, coldata, design = ~ group)

#Modèle GLOBAL (un seul DESeq sur les 12 échantillons) 
dds <- DESeq(dds0)

res_d11 <- results(dds, contrast = c("group", "In_d11", "WT_d11"))
res_d33 <- results(dds, contrast = c("group", "In_d33", "WT_d33"))


# DETs
deg <- function(infected, control) {
  r <- as.data.frame(results(dds, contrast = c("group", infected, control)))
  r$transcript <- rownames(r)
  r[!is.na(r$padj) & r$padj < 0.05 & abs(r$log2FoldChange) >= 1.5, ]
}

## article : pval < 0.05 et |log2FC| >= 1.5


d11 <- deg("In_d11", "WT_d11")
d33 <- deg("In_d33", "WT_d33")
write.table(d11, file.path("DET_d11.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(d33, file.path("DET_d33.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 3. Venn (Fig. 2B)
sets <- list(
  Acute_upregulated     = d11$transcript[d11$log2FoldChange > 0], 
  Chronic_downregulated = d33$transcript[d33$log2FoldChange < 0], 
  Acute_downregulated   = d11$transcript[d11$log2FoldChange < 0], 
  Chronic_upregulated   = d33$transcript[d33$log2FoldChange > 0])
print(sapply(sets, length))

### valeurs à checker, comparer avec les valeurs de l'article : 789, 147, 1908, 173
### avoir similaire évidemment, pas besoin de exact


# Modèle séparé par le temps (6 échantillons chacun)
deg_sep <- function(infected, control) {
  d <- dds0[, dds0$group %in% c(infected, control)]
  d$group <- droplevels(d$group)
  d <- DESeq(d)
  r <- as.data.frame(results(d, contrast = c("group", infected, control)))
  r$transcript <- rownames(r)
  r[!is.na(r$padj) & r$padj < 0.05 & abs(r$log2FoldChange) >= 1.5, ]
}

d11_sep <- deg_sep("In_d11", "WT_d11")
d33_sep <- deg_sep("In_d33", "WT_d33")

sets_sep <- list(
  Acute_upregulated     = d11_sep$transcript[d11_sep$log2FoldChange > 0],
  Chronic_downregulated = d33_sep$transcript[d33_sep$log2FoldChange < 0],
  Acute_downregulated   = d11_sep$transcript[d11_sep$log2FoldChange < 0],
  Chronic_upregulated   = d33_sep$transcript[d33_sep$log2FoldChange > 0])
print(sapply(sets_sep, length))


# comparaison au papier
paper <- c(Acute_upregulated = 789, Chronic_downregulated = 173,
           Acute_downregulated = 147, Chronic_upregulated = 1908)
cmp <- data.frame(
  paper  = paper,
  global = sapply(sets, length)[names(paper)],
  separe = sapply(sets_sep, length)[names(paper)]
)
cmp$err_global_pct <- round(100 * (cmp$global - cmp$paper) / cmp$paper, 1)
cmp$err_separe_pct <- round(100 * (cmp$separe - cmp$paper) / cmp$paper, 1)
print(cmp)
cat("Erreur absolue moyenne (%) - global :", round(mean(abs(cmp$err_global_pct)), 1),
    "| séparé :", round(mean(abs(cmp$err_separe_pct)), 1), "\n")

ov <- function(s) c(shared_up   = length(intersect(s$Acute_upregulated,   s$Chronic_upregulated)),
                    shared_down = length(intersect(s$Acute_downregulated, s$Chronic_downregulated)))
print(rbind(papier = c(shared_up = 618, shared_down = 6), global = ov(sets), separe = ov(sets_sep)))


futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")

venn_fig <- function(x, filename) {
  grob <- venn.diagram(
    x = x,
    filename = NULL,             # on récupère le dessin au lieu d'écrire un PNG
    category.names = names(x),
    col = rep("#000000", 4),
    fill = c("#b3e2ff", "#b1ffc5", "#f4ffb1", "#ffb2b2"),
    alpha = 0.7,
    print.mode = "raw",
    cex = 2,
    fontfamily = "sans",
    cat.cex = 1.5,
    cat.fontfamily = "sans"
  )
  pdf(filename, width = 14, height = 10)
  grid::grid.draw(grob)
  invisible(dev.off())
}

venn_fig(sets,     "Venn_Fig2B_global.pdf")
venn_fig(sets_sep, "Venn_Fig2B_separe.pdf")