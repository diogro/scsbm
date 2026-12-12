# Runs the code shown in vignettes/onek1k.Rmd and saves what the vignette
# prints from, in vignettes/onek1k.rds. The vignette itself runs no fit: its
# chunks that read the data or fit are marked eval = FALSE, and a hidden
# chunk loads the saved results.
#
# Usage: Rscript tools/vignettes/onek1k-precompute.R <data dir> [out.rds] [--smoke]
# Run from the package directory. <data dir> holds onek1k.h5ad, the OneK1K
# dataset (Yazar et al. 2022) from its CELLxGENE collection,
# https://cellxgene.cziscience.com/collections/dde06e0f-ab3b-46be-96a2-a8082383c4a1
# Needs the installed scsbm, Matrix and rhdf5 (Bioconductor).
#
# Every R chunk a reader sees is run, in order and as written, in <data dir>:
# all chunks except those with echo = FALSE, include = FALSE or
# purl = FALSE. So the shown code is tested each time the results are made.
# The number of cores is the one written in the vignette.
#
# --smoke replaces cluster_cells() by a version with 5 noise replicates and
# 2 starts, to check in minutes that every chunk runs. Its results are not
# for the vignette.

args <- commandArgs(trailingOnly = TRUE)
smoke <- "--smoke" %in% args
args <- setdiff(args, "--smoke")
if (length(args) < 1L) stop("usage: onek1k-precompute.R <data dir> [out.rds] [--smoke]")
rmd <- normalizePath(file.path("vignettes", "onek1k.Rmd"))
out_file <- if (length(args) >= 2L) args[2L] else file.path("vignettes", "onek1k.rds")
out_file <- file.path(normalizePath(dirname(out_file)), basename(out_file))
setwd(args[1L])

# The chunks: label, options and code.
lines <- readLines(rmd)
open <- grep("^```\\{r[ ,}]", lines)
close <- grep("^```\\s*$", lines)
chunks <- lapply(open, function(i) {
  header <- sub("^```\\{r[ ,]*(.*)\\}\\s*$", "\\1", lines[i])
  list(label = trimws(strsplit(header, ",")[[1L]][1L]), header = header,
       code = lines[seq(i + 1L, min(close[close > i]) - 1L)])
})
hidden <- vapply(chunks, function(ch) {
  grepl("(echo|include|purl) *= *FALSE", ch$header)
}, logical(1))
chunks <- chunks[!hidden]

env <- new.env(parent = globalenv())
if (smoke) {
  env$cluster_cells <- function(...) scsbm::cluster_cells(..., null_reps = 5, starts = 2)
}
time <- c()
for (ch in chunks) {
  cat(sprintf("\n### chunk %s\n", ch$label))
  t0 <- proc.time()[["elapsed"]]
  source(textConnection(ch$code), local = env, echo = TRUE, max.deparse.length = Inf)
  time[ch$label] <- proc.time()[["elapsed"]] - t0
  cat(sprintf("### %s: %.1f s\n", ch$label, time[ch$label]))
}

cores <- as.integer(sub(".*cores *= *([0-9]+).*", "\\1",
                        grep("cluster_cells\\(.*cores *=", lines, value = TRUE)[1L]))
res <- with(as.list(env), list(
  fit = fit,
  fit_ref = fit_ref,
  new = new,
  type = type,
  type2 = type2,
  cell_type = cell_type[cells],
  cell_type2 = cell_type[cells2],
  dims = list(donor1 = dim(counts), donor2 = dim(counts2)),
  n_expressed = c(donor1 = sum(Matrix::rowSums(counts) > 0),
                  donor2 = sum(Matrix::rowSums(counts2) > 0)),
  median_umi = c(donor1 = stats::median(Matrix::colSums(counts)),
                 donor2 = stats::median(Matrix::colSums(counts2)))
))
# Only the clusters of the reference fit are shown: drop its gene tables.
res$fit_ref$markers <- res$fit_ref$cluster_markers <- NULL
res$time <- c(full = time[["fit"]], reference = time[["fit-ref"]], assign = time[["assign"]])
res$chunk_time <- time
res$cores <- cores
res$versions <- c(scsbm = as.character(utils::packageVersion("scsbm")),
                  rgraphtool = as.character(utils::packageVersion("rgraphtool")),
                  R = as.character(getRversion()))
res$date <- Sys.Date()
saveRDS(res, out_file, compress = "xz")
cat("\nsaved", out_file, "\n")
print(round(time, 1))
