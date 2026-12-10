#!/bin/bash
# Generic ORIGINAL ChimeraSlayer runner (microbiomeutil r20110519).
# Consumes mothur_slayer's aligned .align queries, compresses each to the query-occupied
# columns (keeps NAST <7682 cols so the parent-selector E.coli coord map does not overflow),
# slices the gold reference to the same columns, runs ChimeraSlayer.pl, parses CPC (final verdict) -> accnos; CPS_to_CPC.pl patched for negative ECO coords.
set -uo pipefail
CS_DIR=""; GOLD=""; SLAYER_RUN=""; OUT=""
while [[ $# -gt 0 ]]; do case "$1" in
  --cs-dir) CS_DIR="$2"; shift 2;;      --gold) GOLD="$2"; shift 2;;
  --slayer-run) SLAYER_RUN="$2"; shift 2;; --out) OUT="$2"; shift 2;;
  *) echo "Unknown: $1" >&2; exit 1;; esac; done
[[ -z "$CS_DIR" || -z "$GOLD" || -z "$SLAYER_RUN" || -z "$OUT" ]] && {
  echo "Usage: $0 --cs-dir <microbiomeutil> --gold <aligned gold> --slayer-run <mothur_slayer dir> --out <dir>" >&2; exit 1; }

CS="$CS_DIR/ChimeraSlayer/ChimeraSlayer.pl"
# ChimeraBench: no forced /usr/bin. formatdb/megablast = BLAST+ 2.9.0 legacy wrappers (as the benchmark's
# Ubuntu ncbi-blast+-legacy; conda's blast-legacy 2.2.26 gives different calls), installed by install.sh
BLAST_LEGACY_DIR="${BLAST_LEGACY_DIR:-${CONDA_PREFIX:-}/opt/blast-2.9.0/legacy}"
export PATH="$BLAST_LEGACY_DIR:$CS_DIR/../csenv/bin:$PATH"
command -v cdbfasta >/dev/null 2>&1 || echo "  WARN: cdbfasta not on PATH" >&2
[[ -x "$BLAST_LEGACY_DIR/megablast" ]] || echo "  WARN: BLAST+ 2.9.0 legacy wrappers not found in $BLAST_LEGACY_DIR (run install.sh)" >&2
mkdir -p "$OUT"

while IFS= read -r -d '' align <&3; do
  sample=$(basename "$align" .align)
  rel=${align#"$SLAYER_RUN"/}; subdir=$(dirname "$rel"); [[ "$subdir" == "." ]] && subdir="$sample"
  W="$OUT/$subdir"; rm -rf "$W"; mkdir -p "$W"; cd "$W" || continue
  python3 - "$align" "$GOLD" <<'PY'
import sys
qf, gf = sys.argv[1], sys.argv[2]
def seqs(p):
    n=None; buf=[]
    for ln in open(p):
        ln=ln.rstrip('\n')
        if ln.startswith('>'):
            if n is not None: yield n, ''.join(buf)
            n=ln[1:].split()[0]; buf=[]
        else: buf.append(ln)
    if n is not None: yield n, ''.join(buf)
NG=set('ACGTUacgtu'); norm=lambda x: x.replace('.','-')
Q=list(seqs(qf)); occ=set()
for _,s in Q:
    for i,c in enumerate(s):
        if c in NG: occ.add(i)
occ=sorted(occ)
open('cols.txt','w').write(str(len(occ))+"\n")
open('q.NAST','w').writelines('>'+n+'\n'+norm(''.join(s[i] for i in occ))+'\n' for n,s in Q)
with open('gold_trim.NAST.fasta','w') as o, open('gold_trim.fasta','w') as d:
    for n,s in seqs(gf):
        seg=norm(''.join(s[i] for i in occ)); o.write('>'+n+'\n'+seg+'\n'); deg=seg.replace('-','')
        if deg: d.write('>'+n+'\n'+deg+'\n')
PY
  formatdb -p F -i gold_trim.fasta >/dev/null 2>&1
  cdbfasta gold_trim.NAST.fasta >/dev/null 2>&1
  perl "$CS" --query_NAST q.NAST --db_NAST "$W/gold_trim.NAST.fasta" \
       --db_FASTA "$W/gold_trim.fasta" --exec_dir "$W" > cs.log 2>&1
  # final ChimeraSlayer verdict = CPC column 11 (YES); CPS YES is only the parent-selector candidate stage
  awk -F'\t' '$11=="YES"{print $2}' q.NAST.CPS.CPC 2>/dev/null > "$sample.chimeraslayer.accnos"
  echo "$subdir: cols=$(cat cols.txt) chimeras=$(wc -l < "$sample.chimeraslayer.accnos" 2>/dev/null)"
done 3< <(find "$SLAYER_RUN" -name '*.align' -print0)
echo "ChimeraSlayer_orig DONE -> $OUT"
