library(DESeq2) ###### Ajouter la version 1.16
library(tximport)
library(VennDiagram)

files <- list.files("quantification", pattern = "_quant\\.sf$", full.names = TRUE)
names(files) <- substr(basename(files), 1, regexpr("_post", basename(files)) - 1)

#tx2gene <- read.delim("reference_files/tx2gene.tsv", header = TRUE, stringsAsFactors = FALSE)
txi <- tximport(files, type = "salmon", txOut = TRUE, importer = read.delim)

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

dds <- DESeqDataSetFromTximport(txi, coldata, design = ~ group)
dds <- DESeq(dds)

res_d11 <- results(dds, contrast = c("group", "In_d11", "WT_d11"))
res_d33 <- results(dds, contrast = c("group", "In_d33", "WT_d33"))



analyse <- function(r, day) {

  r <- as.data.frame(r)

  for (metric in c("pvalue", "padj")) {
    for (alpha in c(0.01, 0.05, 0.1)) {
      for (fc in c(1, 1.5, 2)) {

        keep <- !is.na(r[[metric]]) &
                !is.na(r$log2FoldChange) &
                r[[metric]] < alpha &
                abs(r$log2FoldChange) > fc

        up <- sum(keep & r$log2FoldChange > 0,
                  na.rm = TRUE)

        down <- sum(keep & r$log2FoldChange < 0,
                    na.rm = TRUE)

        cat(day, metric, alpha, fc,
            up, down, up + down,
            sep = "\t")
        cat("\n")
      }
    }
  }
}

cat("Day\tMetric\tAlpha\tLog2FC\tUP\tDOWN\tTotal\n")

analyse(res_d11, "d11")
analyse(res_d33, "d33")

sessionInfo()
