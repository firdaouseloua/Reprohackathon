library(DESeq2)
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
colnames(paper)
stopifnot(!any(duplicated(paper$Name)))
rownames(paper) <- paper$Name
rownames(res) <- sub("^gene-", "", rownames(res))


res_paper <- res[rownames(res) %in% rownames(paper), ]
cat("Genes in the paper:", nrow(paper), "\n")
cat("Genes kept in res:", nrow(res_paper), "\n")
cat("Genes in paper and not in res:", sum(!rownames(paper) %in% rownames(res)), "\n")

### Gènes communs (même ordre des deux côtés)
common <- intersect(rownames(res_paper), rownames(paper))
length(common)

### Corrélation des log2FC
cor(res_paper[common, "log2FoldChange"], paper[common, "log2FoldChange"],
    method = "spearman", use = "complete.obs")

### Recouvrement DEG
mine   <- rownames(res_paper)[res_paper$significant]
theirs <- rownames(paper)[!is.na(paper$padj) & paper$padj < 0.05]
cat("My DEG :", length(mine), "| DEG paper :", length(theirs), "\n")

### Concordance de direction sur les DEG communs
both <- intersect(mine, theirs)
mean(sign(res_paper[both, "log2FoldChange"]) == sign(paper[both, "log2FoldChange"]))

### Nuage de comparaison
df <- data.frame(mine  = res_paper[common, "log2FoldChange"],
                 paper = paper[common, "log2FoldChange"])
p3 <- ggplot(df, aes(paper, mine)) +
  geom_point(alpha = .4) +
  geom_abline(linetype = "dashed") +
  labs(x = "log2FC (paper)", y = "log2FC (ma reproduction)") +
  theme_classic()

ggsave(
  filename = "comparison.png",
  plot = p3,
  width = 7,
  height = 5,
  dpi = 300
)


col_lfc  <- "log2FoldChange"
col_padj <- "padj"
flip_sign <- FALSE

mine_df <- data.frame(Name = sub("^gene-", "", rownames(res)),
                      lfc_mine = res$log2FoldChange, padj_mine = res$padj,
                      baseMean_mine = res$baseMean)
paper_df <- data.frame(Name = paper$Name,
                       lfc_paper = paper[[col_lfc]] * ifelse(flip_sign, -1, 1),
                       padj_paper = paper[[col_padj]])

df <- merge(mine_df, paper_df, by = "Name")
df <- df[!is.na(df$lfc_mine) & !is.na(df$lfc_paper), ]

cls <- function(lfc, padj) ifelse(!is.na(padj) & padj < 0.05,
                                  ifelse(lfc > 0, "Up", "Down"), "NS")
df$cls_mine  <- factor(cls(df$lfc_mine,  df$padj_mine),  levels = c("Down", "NS", "Up"))
df$cls_paper <- factor(cls(df$lfc_paper, df$padj_paper), levels = c("Down", "NS", "Up"))
df$agreement <- with(df, ifelse(cls_mine != "NS" & cls_paper != "NS", "Significant in both",
                                ifelse(cls_mine != "NS", "Mine only",
                                       ifelse(cls_paper != "NS", "Paper only", "Neither"))))
nrow(df); table(df$agreement)


rho <- cor(df$lfc_mine, df$lfc_paper, method = "spearman")
r   <- cor(df$lfc_mine, df$lfc_paper, method = "pearson")

ggplot(df, aes(lfc_paper, lfc_mine, color = agreement)) +
  geom_point(alpha = .5, size = 1) +
  geom_abline(linetype = "dashed") +
  geom_hline(yintercept = 0, color = "grey70") + geom_vline(xintercept = 0, color = "grey70") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5,
           label = sprintf("Spearman = %.3f\nPearson = %.3f", rho, r)) +
  scale_color_manual(values = c("Significant in both" = "red", "Mine only" = "blue",
                                "Paper only" = "darkgreen", "Neither" = "grey60")) +
  labs(x = "log2FC (paper)", y = "log2FC (reproduction)", color = NULL) +
  theme_classic(base_size = 14)
ggsave(
  "cmp_scatter.png",
  width = 7,
  height = 6,*
  dpi = 300
  )


conf <- as.data.frame(table(Mine = df$cls_mine, Paper = df$cls_paper))
ggplot(conf, aes(Paper, Mine, fill = Freq)) +
  geom_tile(color = "white") + geom_text(aes(label = Freq), size = 5) +
  scale_fill_gradient(low = "white", high = "steelblue") +
  theme_classic(base_size = 14) + labs(fill = "Genes")
ggsave(
  "cmp_confusion.png",
  width = 5,
  height = 4.5,
  dpi = 300
  )


long <- rbind(data.frame(src = "Mine",  lfc = df$lfc_mine),
              data.frame(src = "Paper", lfc = df$lfc_paper))
ggplot(long, aes(src, lfc, fill = src)) +
  geom_boxplot(outlier.size = .5) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = NULL, y = "log2FC") + theme_classic(base_size = 14) + theme(legend.position = "none")
ggsave(
  "cmp_box_lfc.png",
  width = 4,
  height = 5,
  dpi = 300
  )


ggplot(df, aes(cls_paper, lfc_mine, fill = cls_paper)) +
  geom_boxplot(outlier.size = .5) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_fill_manual(values = c(Down = "skyblue", NS = "grey80", Up = "salmon")) +
  labs(x = "Class in paper", y = "log2FC (reproduction)") +
  theme_classic(base_size = 14) + theme(legend.position = "none")
ggsave(
  "cmp_box_by_class.png",
  width = 5,
  height = 5,
  dpi = 300
  )


df$delta <- abs(df$lfc_mine - df$lfc_paper)
ggplot(df, aes(agreement, delta, fill = agreement)) +
  geom_boxplot(outlier.size = .5) +
  labs(x = NULL, y = "|log2FC reproduction − log2FC papier|") +
  theme_classic(base_size = 14) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))
ggsave(
  "cmp_box_delta.png",
  width = 6,
  height = 5,
  dpi = 300
  )

opp <- df[df$cls_mine != "NS" & df$cls_paper != "NS" &
            df$cls_mine != df$cls_paper, ]
stopifnot(nrow(opp) > 0)
nrow(opp)   # 12
paper_cols <- c("ctrl4", "ctrl5", "ctrl6", "IP1", "IP2", "IP3")
ids <- as.character(opp$Name)
cm <- countMatrix
rownames(cm) <- sub("^gene-", "", rownames(cm))

mine_counts <- as.data.frame(cm[ids, , drop = FALSE])
colnames(mine_counts) <- paste0("mine_", colnames(mine_counts))
mine_counts$Name <- rownames(mine_counts)

# Vérification : les noms doivent être identiques à ids, dans le même ordre
stopifnot(identical(mine_counts$Name, ids))

paper_counts <- paper[match(ids, as.character(paper$Name)), c("Name", "product", paper_cols)]
colnames(paper_counts)[-(1:2)] <- paste0("paper_", paper_cols)
paper_counts$Name <- as.character(paper_counts$Name)

opp$Name <- as.character(opp$Name)
tab <- merge(opp[, c("Name", "lfc_mine", "lfc_paper", "padj_mine", "padj_paper",
                     "cls_mine", "cls_paper", "baseMean_mine")],
             paper_counts, by = "Name")
nrow(tab)   # 12
tab <- merge(tab, mine_counts, by = "Name")
nrow(tab)   # 12
tab <- tab[order(-abs(tab$lfc_mine - tab$lfc_paper)), ]

cm <- countMatrix
rownames(cm) <- sub("^gene-", "", rownames(cm))

pairs <- data.frame(
  mine  = colnames(cm),
  paper = paper_cols,
  stringsAsFactors = FALSE)
pairs$label <- paste0(pairs$mine, "\n(", pairs$paper, ")")
pairs

paper_mat <- as.matrix(paper[, pairs$paper])
rownames(paper_mat) <- as.character(paper$Name)

g <- intersect(rownames(cm), rownames(paper_mat))
ids <- as.character(opp$Name)

deltas <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
  m <- cm[g, pairs$mine[i]]
  p <- paper_mat[g, pairs$paper[i]]
  data.frame(Name = g,
             sample = pairs$label[i],
             delta_log2 = log2((m + 1) / (p + 1)),
             delta_raw  = m - p,
             stringsAsFactors = FALSE)
}))
deltas$sample <- factor(deltas$sample, levels = pairs$label)
deltas$is12 <- deltas$Name %in% ids

# Résumé numérique par échantillon
aggregate(delta_log2 ~ sample, deltas, function(x) c(median = median(x), IQR = IQR(x)))

ggplot(deltas, aes(sample, delta_log2)) +
  geom_violin(fill = "grey85", color = "grey30",
              scale = "width", trim = FALSE) +
  geom_boxplot(width = .12, outlier.shape = NA, fill = "white") +
  geom_point(data = subset(deltas, is12), color = "red", size = 2,
             position = position_jitter(width = .08, height = 0)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = NULL, y = "log2((my counts + 1) / (paper counts + 1))",
       title = "Counting discrepancy per replicate (red: the 12 discordant genes)") +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(
  "cmp_counts_delta_violin.png",
  width = 8,
  height = 5,
  dpi = 300
  )


cpm <- function(m) sweep(m, 2, colSums(m), "/") * 1e6
cm_cpm <- cpm(cm[g, pairs$mine])
pp_cpm <- cpm(paper_mat[g, pairs$paper])

deltas_cpm <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i)
  data.frame(Name = g, sample = pairs$label[i],
             delta_log2 = log2((cm_cpm[, i] + 1) / (pp_cpm[, i] + 1)),
             stringsAsFactors = FALSE)))
deltas_cpm$sample <- factor(deltas_cpm$sample, levels = pairs$label)
deltas_cpm$is12 <- deltas_cpm$Name %in% ids

ggplot(deltas_cpm, aes(sample, delta_log2)) +
  geom_boxplot(outlier.size = .3, outlier.alpha = .3, fill = "grey85") +
  geom_point(data = subset(deltas_cpm, is12), color = "red", size = 2,
             position = position_jitter(width = .1, height = 0)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = NULL, y = "CPM log2 ratio (mine / paper)") +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(
  "cmp_counts_delta_cpm.png",
  width = 8,
  height = 5,
  dpi = 300
  )