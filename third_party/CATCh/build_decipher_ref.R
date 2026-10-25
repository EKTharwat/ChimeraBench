### Builds silva_gold_ref.sqlite: a DECIPHER reference DB for FindChimeras(),
### with sequences grouped by Clusterize (in place of the missing RDP taxonomy)
### and the "origin"/"nonstandard" columns FindChimeras requires but Seqs2DB
### does not add by default. Run once; reused by every ChimeraFinder.R call.
suppressMessages(library(DECIPHER))
suppressMessages(library(RSQLite))

# Usage: Rscript build_decipher_ref.R [dir]   (dir holds silva.gold.align; output written there; default .)
a <- commandArgs(trailingOnly = TRUE)
if (length(a)) setwd(a[1])

seqs <- readDNAStringSet("silva.gold.align")
seqs <- RemoveGaps(seqs)
clusters <- Clusterize(seqs, cutoff = 0.20, processors = 8)   # ~80% id -> 79 groups
ids <- paste0("grp", clusters$cluster)
names(seqs) <- ids
writeXStringSet(seqs, "silva_gold_degapped_grouped.fasta")

if (file.exists("silva_gold_ref.sqlite")) file.remove("silva_gold_ref.sqlite")
Seqs2DB("silva_gold_degapped_grouped.fasta", "FASTA", "silva_gold_ref.sqlite", ids)

nonstd <- sapply(as.character(seqs), function(s) sum(!strsplit(s, "")[[1]] %in% c("A", "C", "G", "T")))
con <- dbConnect(SQLite(), "silva_gold_ref.sqlite")
dbExecute(con, "ALTER TABLE Seqs ADD COLUMN origin TEXT")
dbExecute(con, "UPDATE Seqs SET origin = identifier")
dbExecute(con, "ALTER TABLE Seqs ADD COLUMN nonstandard INTEGER")
rn <- dbGetQuery(con, "SELECT row_names FROM Seqs")
for (i in seq_len(nrow(rn)))
  dbExecute(con, "UPDATE Seqs SET nonstandard = ? WHERE row_names = ?",
            params = list(as.integer(nonstd[i]), rn$row_names[i]))
dbDisconnect(con)

cat("done:", length(seqs), "sequences,", length(unique(ids)), "groups\n")
