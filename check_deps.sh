#!/usr/bin/env bash
# Verify every dependency of ChimeraBench and print versions. Exit 1 if anything is missing.
#   bash check_deps.sh [--usearch EXE] [--mothur EXE] [--core]
#   --core: chimera-layer parts (install.sh --no-chimera-refs) are optional: reported, but not an error
USEARCH="usearch"; MOTHUR="mothur"; CORE=0
while [[ $# -gt 0 ]]; do case "$1" in --usearch) USEARCH="$2"; shift 2;; --mothur) MOTHUR="$2"; shift 2;;
  --core) CORE=1; shift;; *) shift;; esac; done
ok=1
report() { printf '  %-12s %s\n' "$1" "$2"; }
missing() { printf '  %-12s MISSING - %s\n' "$1" "$2"; ok=0; }
optional() { if [[ $CORE == 1 ]]; then printf '  %-12s not installed (optional) - %s\n' "$1" "$2"; else missing "$1" "$2"; fi; }

echo "ChimeraBench dependency check"
if (( BASH_VERSINFO[0] > 4 || (BASH_VERSINFO[0] == 4 && BASH_VERSINFO[1] >= 4) )); then report bash "$BASH_VERSION"
else missing bash "need >= 4.4, found $BASH_VERSION"; fi

if command -v Rscript >/dev/null; then
  report R "$(Rscript -e 'cat(as.character(getRversion()))' 2>/dev/null)"
  for p in dada2 ShortRead Biostrings; do
    v=$(Rscript -e "cat(tryCatch(as.character(packageVersion('$p')), error=function(e) ''))" 2>/dev/null)
    if [[ -n "$v" ]]; then report "$p" "$v"; else missing "$p" "R package not installed"; fi
  done
else missing R "Rscript not on PATH"; fi

for t in cutadapt pigz; do
  if command -v $t >/dev/null; then report $t "$($t --version 2>&1 | head -1)"; else missing $t "not on PATH"; fi
done
for t in awk paste rev column; do command -v $t >/dev/null || missing $t "standard unix tool not on PATH"; done

if "$USEARCH" --version >/dev/null 2>&1; then
  report usearch "$("$USEARCH" --version 2>&1 | head -1)"
  tmp=$(mktemp -d)
  printf '@r1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n' > "$tmp/in.fastq"
  "$USEARCH" -fastx_truncate "$tmp/in.fastq" -stripleft 4 -fastqout "$tmp/out.fastq" -quiet >/dev/null 2>&1
  if [[ "$(sed -n 2p "$tmp/out.fastq" 2>/dev/null)" == "ACGTACGT" ]]; then report "" "fastx_truncate -stripleft: OK"
  else missing "usearch" "fastx_truncate -stripleft smoke test failed"; fi
  rm -rf "$tmp"
else missing usearch "'$USEARCH' not runnable (run ./install.sh or pass --usearch)"; fi

if "$MOTHUR" --version >/dev/null 2>&1; then
  report mothur "$("$MOTHUR" --version 2>&1 | grep -m1 -i 'version' | sed 's/.*=//')  (truth layer)"
else missing mothur "'$MOTHUR' not runnable; needed only for the truth layer (truth_ref / --truth-ref)"; fi

# chimera layer (--chimera)
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if command -v vsearch >/dev/null; then report vsearch "$(vsearch --version 2>&1 | head -1 | cut -d, -f1)"; else optional vsearch "not on PATH (chimera layer)"; fi
v=$(Rscript -e "cat(tryCatch(as.character(packageVersion('DECIPHER')), error=function(e) ''))" 2>/dev/null)
if [[ -n "$v" ]]; then report DECIPHER "$v"; else optional DECIPHER "R package not installed (chimera layer)"; fi
v=$(Rscript -e "cat(tryCatch(as.character(packageVersion('RSQLite')), error=function(e) ''))" 2>/dev/null)
if [[ -n "$v" ]]; then report RSQLite "$v"; else optional RSQLite "R package not installed (DECIPHER reference DB)"; fi
v=$(python3 -c 'import numpy, pandas, Bio, openpyxl; print(f"pandas {pandas.__version__}, biopython {Bio.__version__}")' 2>/dev/null)
if [[ -n "$v" ]]; then report python "$v (metrics layer)"; else optional python "numpy/pandas/biopython/openpyxl not importable (metrics layer)"; fi
for t in java perl cdbfasta; do command -v $t >/dev/null || optional $t "not on PATH (chimera layer)"; done
BL="${BLAST_LEGACY_DIR:-${CONDA_PREFIX:-}/opt/blast-2.9.0/legacy}"
if [[ -x "$BL/megablast" ]]; then report BLAST+ "$("$BL/../bin/blastn" -version 2>/dev/null | head -1 | sed 's/blastn: //') legacy wrappers (original ChimeraSlayer)"
else optional BLAST+ "2.9.0 legacy wrappers not in $BL (run install.sh)"; fi
v=$(python3 -c 'import scipy; print(scipy.__version__)' 2>/dev/null)
if [[ -n "$v" ]]; then report scipy "$v (diversity layer)"; else optional scipy "not importable (diversity layer)"; fi
v=$(Rscript -e "cat(tryCatch(as.character(packageVersion('vegan')), error=function(e) ''))" 2>/dev/null)
if [[ -n "$v" ]]; then report vegan "$v (diversity layer)"; else optional vegan "R package not installed (diversity layer)"; fi
command -v java >/dev/null && report java "$(java -version 2>&1 | head -1)"
for f in refs/silva.gold.align refs/silva.gold.degapped.fasta third_party/microbiomeutil-r20110519/ChimeraSlayer/ChimeraSlayer.pl \
         third_party/CATCh/CATCh.pl third_party/CATCh/CATCh_denovo.pl third_party/CATCh/silva_gold_ref.sqlite; do
  [[ -s "$HERE/$f" ]] || optional "$(basename "$f")" "$HERE/$f not found (run ./install.sh; chimera layer)"
done
for db in prok euk; do [[ -s "$HERE/refs/silva_138.2_$db.nsq" || -s "$HERE/refs/silva_138.2_$db.00.nsq" ]] && \
  report "SILVA 138.2 $db" "contaminant database (diversity layer, refs/)"; done
[[ -s "$HERE/refs/silva.gold.align" ]] && report "SILVA gold" "$(grep -c '^>' "$HERE/refs/silva.gold.degapped.fasta" 2>/dev/null) sequences (refs/)"

if [[ $ok == 1 ]]; then echo "All dependencies OK"; else echo "Some dependencies are missing"; exit 1; fi
