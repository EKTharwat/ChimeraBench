# mothur-format writers for DADA2 sequence tables (samples x sequences, colnames = sequences).
# count_table uses mothur's sparse ("compressed") format, identical to the original DADA2_2.R output.

COUNT_HEADER <- "#Compressed Format: groupIndex,abundance. For example 1,6 would mean the read has an abundance of 6 for the first group."

write_fasta <- function(mat, ids, out) {
  seqs <- colnames(mat)[colSums(mat) > 0]
  writeLines(as.vector(rbind(paste0(">", unname(ids[seqs])), seqs)), out)
}

write_count_combined <- function(mat, groups, ids, out) {
  con <- file(out, "w"); on.exit(close(con))
  writeLines(c(COUNT_HEADER,
               paste0("#", paste(paste0(seq_along(groups), ",", groups), collapse = " ")),
               paste(c("Representative_Sequence", "total", groups), collapse = "\t")), con)
  for (j in seq_len(ncol(mat))) {
    cj <- mat[, j]; tj <- sum(cj)
    if (tj == 0) next
    nz <- which(cj > 0)
    writeLines(paste(ids[[colnames(mat)[j]]], tj, paste(paste0(nz, ",", cj[nz]), collapse = " "), sep = "\t"), con)
  }
}

write_sample_fasta <- function(row, ids, out) {
  seqs <- names(row)[row > 0]
  writeLines(if (length(seqs)) as.vector(rbind(paste0(">", unname(ids[seqs])), seqs)) else character(0), out)
}

write_sample_count <- function(row, ids, name, out) {
  p <- which(row > 0)
  body <- if (length(p)) paste(unname(ids[names(row)[p]]), row[p], paste0("1,", row[p]), sep = "\t") else character(0)
  writeLines(c(COUNT_HEADER, paste0("#1,", name),
               paste(c("Representative_Sequence", "total", name), collapse = "\t"), body), out)
}
