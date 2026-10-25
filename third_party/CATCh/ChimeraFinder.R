### Replacement for the original (RDP-classifier based) ChimeraFinder.R.
### The bundled RDP10.28_unaligned.sqlite ships empty (0 bytes) in the official
### CATCh distribution, so the RDP-taxonomy step can never work. FindChimeras()
### needs grouped (taxonomy-like) identifiers on both query and reference, which
### we get here via DECIPHER::Clusterize on the gold reference (see
### build_decipher_ref.R) instead of RDP classification, and a vsearch top-hit
### lookup assigning each query to its nearest reference cluster (see
### <mock>_query_groups.tsv, built once per dataset before running CATCh).
suppressMessages(library(DECIPHER))
suppressMessages(library(RSQLite))

Args <- commandArgs()
query_fasta <- Args[5]
dbConn <- Args[7]
result_out <- Args[8]

# set by the pipeline (lib/chimera.sh); defaults = files in the working directory
dbRef <- Sys.getenv("CATCH_DECIPHER_DB", "silva_gold_ref.sqlite")
qmap_file <- Sys.getenv("CATCH_QUERY_GROUPS", "")
if (!nzchar(qmap_file)) stop("CATCH_QUERY_GROUPS is not set (query -> reference group table, build_query_groups.sh)")
maxGroupSize <- as.numeric(Sys.getenv("CATCH_MAX_GROUP_SIZE", "-1"))

seqs <- readDNAStringSet(query_fasta)
qmap <- read.table(qmap_file, sep = "\t", col.names = c("query", "group", "pid"), stringsAsFactors = FALSE)
ids <- qmap$group[match(names(seqs), qmap$query)]
ids[is.na(ids)] <- "unmatched"

Seqs2DB(query_fasta, "FASTA", dbConn, ids)

chimeras <- tryCatch(
  FindChimeras(dbConn, dbFileReference = dbRef, minLength = 40,
               minSuspectFragments = 2, maxGroupSize = maxGroupSize, add2tbl = TRUE, verbose = FALSE),
  error = function(e) { message("FindChimeras error: ", conditionMessage(e)); NULL })

if (is.null(chimeras) || nrow(chimeras) == 0) {
  file.create(result_out)
} else {
  write(row.names(chimeras), file = result_out, append = FALSE, sep = " ")
}
