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

# 5. Fonction pour trouver un noeud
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

# 6. Fonction de collection des feuilles d'un noeud
collect_leaves <- function(node) {
  if (is.null(node$children)){
    return(node$name)
  }
  unlist(lapply(node$children, collect_leaves))
}

genes_translation <- find_node(kegg_orthology, "09122")
genes_translation_leaves <- collect_leaves(genes_translation)
genes_translation_leaves <- sub(" .*", "", genes_translation_leaves)
genes_translation_leaves[!grepl("^SAOUHSC_", genes_translation_leaves)] <- paste0("SAOUHSC_", genes_translation_leaves[!grepl("^SAOUHSC_", genes_translation_leaves)])
rownames(res) <- sub("^gene-", "", rownames(res))
translation_genes <- res[genes_translation_leaves,]
translation_genes <- translation_genes[!is.na(translation_genes$log2FoldChange), ]

plot1 <- as.data.frame(translation_genes[,c("baseMean","log2FoldChange","significant")])
plot1
p <- ggplot(plot1, aes(x = log2(baseMean), y = log2FoldChange, color = significant)) +
  geom_point(alpha = 1, size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", size = 1) +
  coord_cartesian(xlim = c(0, 20), ylim = c(-6, 5)) +
  scale_color_manual(
    values = c("FALSE" = "black", "TRUE" = "red")) +
  labs(
    title = "Translation-related genes",
    x = expression(baseMean),
    y = expression(log[2]~fold~change)) +
  theme_classic(base_size = 14)

ggsave(
  filename = "MAplot_translation.png",
  plot = p,
  width = 8,
  height = 4,
  dpi = 300
)
# Fig. 3c : gènes de traduction
#png(file.path("MAplot_translation.png"), width = 1800, height = 1200, res = 300)
#plotMA(plot1, main = "Translation-related genes", ylim = c(-6, 5), xlim = c(0.1, 20))
#dev.off()


plot2 <- res[, c("baseMean", "log2FoldChange", "significant")]
plot2 <- plot2[plot2$baseMean > 0, ]

lim <- 4.17
plot2$shape <- ifelse(plot2$log2FoldChange >  lim, "up",
                      ifelse(plot2$log2FoldChange < -lim, "down", "in"))
plot2$lfc   <- pmax(pmin(plot2$log2FoldChange, lim), -lim)

p2 <- ggplot(plot2, aes(x = log10(baseMean), y = lfc,
                        color = significant, fill = significant, shape = shape)) +
  geom_point(alpha = 0.5, size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "red")) +
  scale_fill_manual(values  = c("FALSE" = "black", "TRUE" = "red")) +
  scale_shape_manual(values = c("in" = 16, "up" = 17, "down" = 25)) +
  scale_x_continuous(breaks = c(0, 2, 4), labels = expression(10^0, 10^2, 10^4)) +
  scale_y_continuous(breaks = seq(-4, 4, 2)) +
  coord_cartesian(xlim = c(-1.26, 5.97), ylim = c(-4.38, 4.38), expand = FALSE) +
  labs(x = "Mean of normalized counts",
       y = expression(log[2]~fold~change)) +
  theme(legend.position = "none")

ggsave("MAplot_all_adapted.png", p2, width = 7, height = 5.6, dpi = 300)


plot2 <- res[,c("baseMean","log2FoldChange","significant")]
plot2

p2 <- ggplot(plot2, aes(x = log10(baseMean), y = log2FoldChange, color = significant)) +
  geom_point(alpha = 0.5, size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", size = 1) +
  scale_color_manual(
    values = c("FALSE" = "black", "TRUE" = "red")) +
  labs(
    title = "All genes",
    x = expression(baseMean),
    y = expression(log[2]~fold~change)) 
ggsave(
  filename = "MAplot_all.png",
  plot = p2,
  width = 8,
  height = 4,
  dpi = 300
)
# Supp. Fig. 3 : tous les gènes
#png(file.path("MAplot_all.png"), width = 1800, height = 1400, res = 250)
#plotMA(res, main = "All genes", ylim = c(-4, 4))
#dev.off()

paper <- read.delim("GSE139659_IPvsctrl.complete.xls",
                    header = TRUE, sep = "\t",
                    quote = "", comment.char = "", fill = TRUE,
                    stringsAsFactors = FALSE, check.names = FALSE)
colnames(paper)                         # vérifier les colonnes
stopifnot(!any(duplicated(paper$Name)))
rownames(paper) <- paper$Name

# --- Identifiants cohérents côté res
rownames(res) <- sub("^gene-", "", rownames(res))

# --- Garder dans res uniquement les gènes du papier
res_paper <- res[rownames(res) %in% rownames(paper), ]
cat("Gènes dans le papier :", nrow(paper), "\n")
cat("Gènes conservés dans res :", nrow(res_paper), "\n")
cat("Gènes du papier absents de res :", sum(!rownames(paper) %in% rownames(res)), "\n")

# --- Gènes communs (même ordre des deux côtés)
common <- intersect(rownames(res_paper), rownames(paper))
length(common)

# --- Corrélation des log2FC
cor(res_paper[common, "log2FoldChange"], paper[common, "log2FoldChange"],
    method = "spearman", use = "complete.obs")

# --- Recouvrement des DEG
mine   <- rownames(res_paper)[res_paper$significant]
theirs <- rownames(paper)[!is.na(paper$padj) & paper$padj < 0.05]
cat("Mes DEG :", length(mine), "| DEG papier :", length(theirs), "\n")

# --- Concordance de direction sur les DEG communs
both <- intersect(mine, theirs)
mean(sign(res_paper[both, "log2FoldChange"]) == sign(paper[both, "log2FoldChange"]))

# --- Nuage de comparaison
df <- data.frame(mine  = res_paper[common, "log2FoldChange"],
                 paper = paper[common, "log2FoldChange"])
ggplot(df, aes(paper, mine)) +
  geom_point(alpha = .4) +
  geom_abline(linetype = "dashed") +
  labs(x = "log2FC (papier)", y = "log2FC (ma reproduction)") +
  theme_classic()
