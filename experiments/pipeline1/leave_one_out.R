library(DESeq2)

base <- "results/pipeline1_team_baseline"

files <- sort(list.files(
  file.path(base, "featurecount"),
  pattern = "_count.txt$",
  full.names = TRUE
))

stopifnot(length(files) == 6)

tables <- lapply(files, function(f) {
  read.delim(f, comment.char = "#",
             check.names = FALSE)
})

stopifnot(all(vapply(tables, function(x) {
  identical(x[[1]], tables[[1]][[1]])
}, logical(1))))

counts <- do.call(cbind, lapply(tables, function(x) {
  x[[ncol(x)]]
}))

rownames(counts) <- tables[[1]][[1]]
colnames(counts) <- sub("_count.txt$", "", basename(files))

condition <- factor(
  ifelse(grepl("^Control", colnames(counts)),
         "control", "persister"),
  levels = c("control", "persister")
)

run_deseq <- function(keep) {
  mat <- counts[, keep, drop = FALSE]

  meta <- data.frame(
    condition = condition[keep],
    row.names = colnames(mat)
  )

  dds <- DESeqDataSetFromMatrix(
    mat, meta, design = ~ condition
  )

  dds <- DESeq(dds, quiet = TRUE)
  as.data.frame(results(dds))
}

get_deg <- function(r) {
  rownames(r)[!is.na(r$padj) & r$padj < 0.05]
}

baseline <- run_deseq(seq_len(ncol(counts)))
base_deg <- get_deg(baseline)

summary <- data.frame(
  experiment = "Baseline",
  DEG = length(base_deg),
  Jaccard = 1,
  Spearman = 1
)

for (i in which(condition == "control")) {

  r <- run_deseq(setdiff(seq_len(ncol(counts)), i))
  deg <- get_deg(r)

  summary <- rbind(summary, data.frame(
    experiment = paste("Without", colnames(counts)[i]),
    DEG = length(deg),
    Jaccard = length(intersect(base_deg, deg)) /
              length(union(base_deg, deg)),
    Spearman = cor(
      baseline$log2FoldChange,
      r$log2FoldChange,
      method = "spearman",
      use = "complete.obs"
    )
  ))
}

print(summary)

write.table(
  summary,
  "experiments/pipeline1/leave_one_out.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)

print(sessionInfo())
