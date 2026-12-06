library(DESeq2)
library(tximport)

files <- sort(list.files(
  "results/pipeline2_article_baseline/quantification",
  pattern = "_quant\\.sf$",
  full.names = TRUE
))

names(files) <- sub("_post.*$", "", basename(files))
files <- files[grepl("33_day$", names(files))]

stopifnot(length(files) == 6)

infection <- factor(
  ifelse(grepl("^control", names(files)), "WT", "In"),
  levels = c("WT", "In")
)

coldata <- data.frame(
  infection,
  row.names = names(files)
)

stopifnot(all(table(infection) == 3))

txi <- tximport(
  files,
  type = "salmon",
  txOut = TRUE,
  importer = read.delim
)

dds <- DESeqDataSetFromMatrix(
  round(txi$counts),
  coldata,
  design = ~ infection
)

dds <- DESeq(dds)

id <- "ENSMUST00000112233.7"

stopifnot(id %in% rownames(dds))

cat("\n===== Gpm6b counts per sample =====\n")

print(data.frame(
  sample = colnames(dds),
  infection = infection,
  estimated_counts = txi$counts[id, ],
  normalized_counts = counts(dds, normalized=TRUE)[id, ],
  TPM = txi$abundance[id, ],
  cooks = assays(dds)[["cooks"]][id, ]
))

cat("\n===== Cook's distance threshold =====\n")
print(qf(0.99, 2, 4))

standard <- results(
  dds,
  contrast = c("infection", "In", "WT"),
  alpha = 0.05
)

alternative <- results(
  dds,
  contrast = c("infection", "In", "WT"),
  alpha = 0.05,
  cooksCutoff = FALSE
)

cat("\n===== Default result =====\n")
print(standard[id, ])

cat("\n===== Without Cook's filtering =====\n")
print(alternative[id, ])

summarize <- function(r) {
  keep <- is.finite(r$padj) &
    is.finite(r$log2FoldChange) &
    r$padj < 0.05 &
    abs(r$log2FoldChange) > 1.5

  c(
    UP = sum(keep & r$log2FoldChange > 0),
    DOWN = sum(keep & r$log2FoldChange < 0),
    TOTAL = sum(keep)
  )
}

cat("\n===== Overall D33 impact =====\n")

print(rbind(
  default = summarize(standard),
  without_cooks = summarize(alternative)
))
