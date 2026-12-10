#!/usr/bin/env bash
# DECIPHER reference for the paper's DECIPHER / CATCh_ref design (original CATCh/DECIPHER grouping):
# query ASVs -> mothur classify.seqs (Wang, this reference, cutoff 0 = top genus) -> genus group -> FindChimeras.
# Input: mothur-format reference fasta + taxonomy (e.g. RDP trainset 19 for 16S, UNITE for ITS).
# Output dir: rdp.fasta + rdp.tax (classifier reference), rdp_grouped.fasta (header = genus), rdp_grouped.lineage,
# rdp_ref.sqlite (Seqs2DB identifier = genus, origin = lineage, nonstandard base count).
# Usage: build_decipher_db.sh <ref.fasta> <ref.tax> <out_dir>
set -euo pipefail
FA=$1; TX=$2; O=$3; mkdir -p "$O"
awk -F'\t' 'NR==FNR{t[$1]=$2; next}
  /^>/{id=substr($1,2); keep=(id in t); if (keep) print ">" id > o "/rdp.fasta"; next}
  keep{s=toupper($0); gsub(/U/,"T",s); print s > o "/rdp.fasta"}' o="$O" "$TX" "$FA"
awk '/^>/{print substr($1,2)}' "$O/rdp.fasta" | awk -F'\t' 'NR==FNR{k[$1]=1; next} ($1 in k)' - "$TX" > "$O/rdp.tax"
awk -F'\t' 'NR==FNR{t[$1]=$2; next}
  /^>/{id=substr($1,2); n=split(t[id],a,";"); print ">" a[6] > o "/rdp_grouped.fasta"; print t[id] > o "/rdp_grouped.lineage"; next}
  {print > o "/rdp_grouped.fasta"}' o="$O" "$O/rdp.tax" "$O/rdp.fasta"
"${RSCRIPT:-Rscript}" - "$O" <<'R'
suppressMessages({library(DECIPHER); library(RSQLite)})
d <- commandArgs(TRUE)[1]; setwd(d)
seqs <- readDNAStringSet("rdp_grouped.fasta"); ids <- names(seqs)
lin <- read.table("rdp_grouped.lineage", sep = "\t", quote = "", comment.char = "", stringsAsFactors = FALSE)[, 1]
stopifnot(length(lin) == length(seqs))
if (file.exists("rdp_ref.sqlite")) file.remove("rdp_ref.sqlite")
Seqs2DB("rdp_grouped.fasta", "FASTA", "rdp_ref.sqlite", ids, chunkSize = 1e9, verbose = FALSE)
nonstd <- sapply(as.character(seqs), function(s) sum(!strsplit(s, "")[[1]] %in% c("A", "C", "G", "T")))
con <- dbConnect(SQLite(), "rdp_ref.sqlite")
dbExecute(con, "ALTER TABLE Seqs ADD COLUMN origin TEXT"); dbExecute(con, "ALTER TABLE Seqs ADD COLUMN nonstandard INTEGER")
rn <- dbGetQuery(con, "SELECT row_names FROM Seqs"); dbBegin(con)
for (i in seq_len(nrow(rn))) dbExecute(con, "UPDATE Seqs SET origin = ?, nonstandard = ? WHERE row_names = ?",
                                       params = list(lin[i], as.integer(nonstd[i]), rn$row_names[i]))
dbCommit(con); dbDisconnect(con); cat("DECIPHER reference:", length(seqs), "sequences in", d, "\n")
R
