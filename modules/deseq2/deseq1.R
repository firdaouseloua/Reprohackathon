library(DESeq2) ###### Ajouter la version 1.16
library(rtracklayer)
library(rjson)
library(ggplot2)

genome_annot <- import("reference_files/aureus.gff")
genes <- genome_annot[genome_annot$type=="gene"]
kegg_orthology <- fromJSON(file="reference_files/kegg_orthology.json")

count_files <- list.files("featurecount", full.names = T)
count_files <- count_files[grep("*.txt$", count_files)]

# 1. Lecture des comptages featureCounts
countMatrix <- do.call(cbind, lapply(count_files, function(f) {
  df <- read.table(f, header = TRUE, row.names = 1, stringsAsFactors = FALSE)
  df[, ncol(df), drop = FALSE]
}))
colnames(countMatrix) <- sub("replicate", "R", sub("\\..*", "", colnames(countMatrix)))

# 2. Conditions : ordre des colonnes de counts.txt
condition <- factor(c("control", "control", "control",
                      "persister", "persister", "persister"),
                    levels = c("control", "persister"))

coldata <- data.frame(condition, row.names = colnames(countMatrix))

# 3. DESeq2 (paramètres par défaut) : persister vs control
dds <- DESeqDataSetFromMatrix(countMatrix, coldata, design = ~ condition)
dds <- DESeq(dds)
res <- as.data.frame(results(dds))
res$significant <- !is.na(res$padj) & res$padj < 0.05

write.table(res, file.path("results.tsv"), sep = "\t", quote = FALSE)
cat("DEG (padj < 0.05) :", sum(res$significant),
    "(up :", sum(res$significant & res$log2FoldChange > 0),
    ", down :", sum(res$significant & res$log2FoldChange < 0), ")\n")

# 4. Fonction pour trouver un noeud
find_node <- function(node, prefix) {
  if (startsWith(node$name, prefix)) {
    return(node)
  }
  for (child in node$children) {
    result <- find_node(child, prefix)
    if (!is.null(result)) {
      return(result)
    }
  }
  return(NULL)
}

# 5. Fonction de collection des feuilles d'un noeud
collect_leaves <- function(node) {
  if (is.null(node$children)){
    return(node$name)
  }
  unlist(lapply(node$children, collect_leaves))
}

# 6. Fonction pour récupérer les ids des feuilles d'un noeud KEGG
get_ids <- function(prefix) unique(sub(" .*", "", collect_leaves(find_node(kegg_orthology, prefix))))

genes_translation <- find_node(kegg_orthology, "09122")
genes_translation_ids <- union(get_ids("09122"), get_ids("03012"))

aars_node <- find_node(kegg_orthology, "00970")
aars_leaves <- collect_leaves(aars_node)
aars_ids <- unique(sub(" .*", "", aars_leaves[grepl("tRNA synthetase", aars_leaves)]))

rownames(res) <- sub("^gene-", "", rownames(res))
translation_genes <- res[rownames(res) %in% genes_translation_ids, ]
translation_genes <- translation_genes[!is.na(translation_genes$log2FoldChange), ]

# Fig. 3c : gènes de traduction

plot1 <- translation_genes[, c("baseMean", "log2FoldChange", "significant")]
plot1$is_aars <- rownames(plot1) %in% aars_ids

labeled <- c(SAOUHSC_02489 = "infA", SAOUHSC_01246 = "infB", SAOUHSC_01786 = "infC",
             SAOUHSC_01234 = "tsf",  SAOUHSC_01236 = "frr",  SAOUHSC_00475 = "pth")
lab <- data.frame(
  id   = names(labeled), gene = unname(labeled),
  xt = c(12.7, 18.5, 18.1, 18.8, 10.0,  5.2),
  yt = c( 3.2,  0.6,  1.2,  2.9,  3.0, -2.0),
  xs = c(13.0, 16.7, 16.4, 17.6, 10.9,  7.6),
  ys = c( 2.7,  0.9,  1.4,  2.7,  2.4, -1.7))
lab <- lab[lab$id %in% rownames(plot1), ]
lab$x <- log2(plot1[lab$id, "baseMean"])
lab$y <- plot1[lab$id, "log2FoldChange"]

p <- ggplot(plot1, aes(x = log2(baseMean), y = log2FoldChange, color = significant)) +
  geom_point(size = 1, stroke = 0.5) +
  geom_point(data = subset(plot1, is_aars),
             aes(fill = significant), shape = 21,
             color = "black", size = 1, stroke = 0.5) +
  geom_segment(data = lab, aes(x = xs, y = ys, xend = x, yend = y),
               color = "black", linewidth = 1, inherit.aes = FALSE) +
  geom_text(data = lab, aes(x = xt, y = yt, label = gene),
            fontface = "italic", size = 5, inherit.aes = FALSE) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 1) +
  annotate("point", x = 0.7, y = -4.7,  color = "#808080", size = 1) +
  annotate("point", x = 0.7, y = -5.15, color = "red",     size = 1) +
  annotate("point", x = 0.7, y = -5.6,  shape = 21, fill = "white", color = "black", size = 1, stroke = 0.5) +
  annotate("text", x = 1.4, y = -4.7,  label = "Non-significant",     hjust = 0, size = 3) +
  annotate("text", x = 1.4, y = -5.15, label = "Significant",         hjust = 0, size = 3) +
  annotate("text", x = 1.4, y = -5.6,  label = "AA-tRNA synthetases", hjust = 0, size = 3) +
  coord_cartesian(xlim = c(0, 20), ylim = c(-6, 5), expand = FALSE) +
  scale_x_continuous(breaks = seq(0, 20, 2)) +
  scale_y_continuous(breaks = -6:5) +
  scale_color_manual(values = c("FALSE" = "#808080", "TRUE" = "red")) +
  scale_fill_manual(values = c("FALSE" = "#808080", "TRUE" = "red")) +
  labs(
    title = "Translation-related genes",
    x = expression(Log[2]~base~Mean),
    y = expression(Log[2]~Fold~Change)) +
  theme_classic(base_size = 14) +
  theme(
    aspect.ratio = 1,
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.5),
    axis.line = element_blank(),
    legend.position = "none") 

ggsave(
  filename = "MAplot_translation.png",
  plot = p,
  width = 8,
  height = 4,
  dpi = 300
)


# Supp. Fig. 3 : tous les gènes

plot2 <- res[!is.na(res$log2FoldChange) & res$baseMean > 0,
             c("baseMean","log2FoldChange","significant")]
plot2$position <- ifelse(plot2$log2FoldChange > 4, "up",
                         ifelse(plot2$log2FoldChange < -4, "down", "in"))
plot2$y <- pmax(pmin(plot2$log2FoldChange, 4.2), -4.2)
plot2
p2 <- ggplot(plot2, aes(x = baseMean, y = y, color = significant,
                        fill = significant, shape = position)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.4) +
  geom_point(alpha = 0.5, size = 1) +
  scale_shape_manual(values = c("in" = 16, "up" = 17, "down" = 25)) +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "red")) +
  scale_fill_manual(values = c("FALSE" = "black", "TRUE" = "red")) +
  scale_x_log10(breaks = 10^c(0, 2, 4),
                labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  scale_y_continuous(breaks = seq(-4, 4, 2)) +
  coord_cartesian(ylim = c(-4.2, 4.2)) +
  labs(
    title = "All genes",
    x = "Mean of normalized counts",
    y = expression(Log[2]~Fold~Change)) +
  theme_grey(base_size = 11) +
  theme(legend.position = "none")

ggsave(
  filename = "MAplot_all.png",
  plot = p2,
  width = 7,
  height = 5,
  dpi = 300
)

# 7. Comparaison avec l'article

paper <- read.delim("GSE139659_IPvsctrl.complete.xls",
                    header = TRUE, sep = "\t",
                    quote = "", comment.char = "", fill = TRUE,
                    stringsAsFactors = FALSE, check.names = FALSE)
colnames(paper)                         # vérifier les colonnes
stopifnot(!any(duplicated(paper$Name)))
rownames(paper) <- paper$Name
rownames(res) <- sub("^gene-", "", rownames(res))


res_paper <- res[rownames(res) %in% rownames(paper), ]
cat("Gènes dans le papier :", nrow(paper), "\n")
cat("Gènes conservés dans res :", nrow(res_paper), "\n")
cat("Gènes du papier absents de res :", sum(!rownames(paper) %in% rownames(res)), "\n")

### Gènes communs (même ordre des deux côtés)
common <- intersect(rownames(res_paper), rownames(paper))
length(common)

### Corrélation des log2FC
cor(res_paper[common, "log2FoldChange"], paper[common, "log2FoldChange"],
    method = "spearman", use = "complete.obs")

### Recouvrement DEG
mine   <- rownames(res_paper)[res_paper$significant]
theirs <- rownames(paper)[!is.na(paper$padj) & paper$padj < 0.05]
cat("Mes DEG :", length(mine), "| DEG papier :", length(theirs), "\n")

### Concordance de direction sur les DEG communs
both <- intersect(mine, theirs)
mean(sign(res_paper[both, "log2FoldChange"]) == sign(paper[both, "log2FoldChange"]))

### Nuage de comparaison
df <- data.frame(mine  = res_paper[common, "log2FoldChange"],
                 paper = paper[common, "log2FoldChange"])
plot3 <- ggplot(df, aes(paper, mine)) +
  geom_point(alpha = .4) +
  geom_abline(linetype = "dashed") +
  labs(x = "log2FC (papier)", y = "log2FC (ma reproduction)") +
  theme_classic()

ggsave(
  filename = "comparison.png",
  plot = p2,
  width = 7,
  height = 5,
  dpi = 300
)