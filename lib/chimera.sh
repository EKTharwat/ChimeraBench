#!/usr/bin/env bash
# Chimera layer: every de novo and reference-based chimera detection tool of the benchmark, run on each
# sample's pre-chimera ASVs. Sourced by dada2_preprocess.sh (needs pget from lib/demux.sh).
#
#   chimera_study <study> <out_study_dir> <params_file> <threads> <out_root>
#
# Input   <out_study_dir>/<sample>/<sample>_prechim.{fasta,count_table}   (DADA2 output)
#         <out_study_dir>/asv_chimera_mapping.csv                         (DADA2's own chimera calls)
# Writes  <out_root>/Denovo_Tools_Run/<Tool>/<study>/<sample>/            native tool output, <sample>.accnos, log
#         <out_root>/Reference_Tools_Run/<Tool>/<study>/<sample>/
#         <out_root>/Chimera_Alignment/<study>/<sample>/<sample>_prechim.align   (shared by the align-based tools)
#         <out_study_dir>/chimera_summary.tsv        tool, approach, sample, n_asv, n_chimera, status, seconds
#         <out_study_dir>/chimera_calls/<sample>_calls.tsv   ASV x tool (1 chimera, 0 not, NA tool failed)
#
# Commands = the benchmark paper's (Technichal/Scripts DeNovo_Pipeline.sh, ChimeraRef_Ref.sh,
# run_chimeraslayer_generic.sh, CATCh ChimeraFinder.R). <sample>.accnos lists the ASVs each tool calls chimeric.

# v2 tool set (paper revision): Bellerophon removed; reference ChimeraSlayer = original implementation (ChimeraSlayer_orig).
# mothur's reference chimera.slayer runs only inside CATCh_ref (its ChimeraSlayer feature) and is not reported.
CHIM_DENOVO=(DADA2 VSEARCH UCHIME UCHIME3 ChimeraSlayer Perseus CATCh)
CHIM_REF=(UCHIME_ref ChimeraSlayer_orig VSEARCH_ref
          UCHIME2_balanced UCHIME2_high_confidence UCHIME2_specific UCHIME2_sensitive UCHIME2_denoised
          CATCh_ref DECIPHER)
CHIM_ALL=("${CHIM_DENOVO[@]}" "${CHIM_REF[@]}")

chim_is_denovo() { local t; for t in "${CHIM_DENOVO[@]}"; do [[ "$t" == "$1" ]] && return 0; done; return 1; }

# "all" | "denovo" | "reference" | comma list  ->  one tool per line (validated)
chim_tool_list() { local spec="$1" t ok x
  case "$spec" in
    all) printf '%s\n' "${CHIM_ALL[@]}" ;;
    denovo) printf '%s\n' "${CHIM_DENOVO[@]}" ;;
    reference) printf '%s\n' "${CHIM_REF[@]}" ;;
    *) IFS=',' read -ra x <<< "$spec"
       for t in "${x[@]}"; do ok=0; for a in "${CHIM_ALL[@]}"; do [[ "$a" == "$t" ]] && ok=1; done
         [[ $ok == 1 ]] || { echo "unknown chimera tool '$t'; valid: all, denovo, reference, ${CHIM_ALL[*]}" >&2; return 1; }
         echo "$t"; done ;;
  esac; }

# accnos from mothur *.accnos / fasta headers (strip ;size=... and /ab=...)
chim_fasta_ids() { [[ -s "$1" ]] && grep '^>' "$1" | sed 's/^>//; s/[;[:space:]/].*//' || true; }

# shared alignment (mothur align.seqs against the aligned reference), once per sample
chim_align() { local sn="$1" fa="$2" d="$CHIM_ROOT/Chimera_Alignment/$CHIM_STUDY/$1"
  if [[ ! -s "$d/${sn}_prechim.align" ]]; then
    rm -rf "$d"; mkdir -p "$d"; cp "$fa" "$d/${sn}_prechim.fasta"
    mothur_q "#set.logfile(name=$d/${sn}.align.log);set.dir(output=$d);align.seqs(fasta=$d/${sn}_prechim.fasta, reference=$CHIM_ALIGNED, processors=$CHIM_THREADS)" > /dev/null 2>&1
    rm -f "$d/${sn}_prechim.fasta"
  fi
  [[ -s "$d/${sn}_prechim.align" ]] && echo "$d/${sn}_prechim.align"; }

# mothur 1.48.0 segfaults while exiting, after writing its output: run it in a subshell so bash's "Segmentation
# fault" notice stays out of the logs. Success is judged by each tool's output files, not by mothur's exit status.
# runs from its set.dir(output=...) folder, so mothur's own logfiles and kmer files (left/right.7mer) stay with the results
mothur_q() { local w m; w=$(printf '%s' "$1" | sed -n 's/.*set\.dir(output=\([^)]*\)).*/\1/p'); m=$(command -v "$MOTHUR" || echo "$MOTHUR")
  [[ "$m" == /* ]] || m="$PWD/$m"
  ( [[ -n "$w" && -d "$w" ]] && cd "$w"; "$m" "$@" ) >/dev/null 2>&1; }

# DECIPHER as in the paper (16S: RDP trainset 19; ITS: UNITE): query ASVs -> mothur classify.seqs (Wang, cutoff 0 =
# top genus) -> genus group -> FindChimeras against the grouped reference (CHIM_DECIPHER_DB, lib/build_decipher_db.sh).
# Writes <b>.decipher.result (1-based positions of flagged sequences in <b>.fasta).
chim_decipher_wang() { local b="$1" D="$2" P="$3" tx
  mothur_q "#set.dir(output=$D);classify.seqs(fasta=$b.fasta, reference=$CHIM_DECIPHER_DB/rdp.fasta, taxonomy=$CHIM_DECIPHER_DB/rdp.tax, cutoff=0, processors=$P)" > "$D/classify.log" 2>&1
  tx=$(ls "$D"/*.wang.taxonomy 2>/dev/null | head -1); [[ -s "$tx" ]] || return 1
  awk -F'\t' '{n=split($2,a,";"); g=a[6]; sub(/\(.*/,"",g); print $1"\t"g"\t100"}' "$tx" > "$b.query_groups.tsv"
  ( cd "$D" && CATCH_DECIPHER_DB="$CHIM_DECIPHER_DB/rdp_ref.sqlite" CATCH_QUERY_GROUPS="$b.query_groups.tsv" CATCH_MAX_GROUP_SIZE=-1 \
      R --slave --args NA "$b.fasta" NA "$b.decipher.sqlite" "$b.decipher.result" < "$PIPE_DIR/third_party/CATCh/ChimeraFinder.R" ) >> "$D/classify.log" 2>&1
  rm -f "$b.decipher.sqlite" "$D"/*.wang.tax.summary "$D"/mothur.*.logfile
  [[ -f "$b.decipher.result" ]]; }

# run one tool on one sample in its own folder D; writes D/<sample>.accnos; returns non-zero on failure
chim_run_tool() {
  local tool="$1" sn="$2" fa="$3" ct="$4" D="$5" P="$CHIM_THREADS" b="$5/${2}_prechim" al log="$5/${2}.${1}.log"
  cp "$fa" "$b.fasta"; cp "$ct" "$b.count_table"
  case "$tool" in
    DADA2)   # truth-only input: removeBimeraDenovo (consensus) rerun on it (paper revision; minFoldParentOverAbundance 1.5 short read, 3.5 long read)
      if [[ ${CHIM_TRUTH_ONLY:-0} == 1 ]]; then
        local mfp=1.5; [[ "$CHIM_PLATFORM" == pacbio || "$CHIM_PLATFORM" == nanopore ]] && mfp=3.5   # short read 1.5 (DADA2 default), long read 3.5
        Rscript -e "suppressPackageStartupMessages(library(dada2)); fa <- Biostrings::readDNAStringSet('$b.fasta'); ct <- read.delim('$b.count_table');
          st <- matrix(ct[[2]][match(names(fa), ct[[1]])], nrow = 1, dimnames = list('s', as.character(fa)));
          nc <- removeBimeraDenovo(st, method = 'consensus', minFoldParentOverAbundance = $mfp, multithread = $P);
          writeLines(names(fa)[!(as.character(fa) %in% colnames(nc))], '$D/$sn.accnos')" > "$log" 2>&1
      else   # DADA2's own calls from the DADA2 step (asv_chimera_mapping.csv), restricted to this sample's ASVs
      awk -F, 'NR==FNR{if (FNR>1 && $6 ~ /Removed/) { gsub(/"/,"",$1); c[$1]=1 } next}
               /^>/{id=substr($1,2); if (id in c) print id}' "$CHIM_SOUT/asv_chimera_mapping.csv" "$b.fasta" > "$D/$sn.accnos"
      echo "DADA2 removeBimeraDenovo (from the DADA2 step): $(wc -l < "$D/$sn.accnos") chimeras" > "$log"
      fi ;;
    VSEARCH)
      mothur_q "#set.logfile(name=$log);set.dir(output=$D);chimera.vsearch(fasta=$b.fasta, count=$b.count_table, dereplicate=f, processors=$P, vsearch=$VSEARCH)" >/dev/null 2>&1
      cp "$b.denovo.vsearch.accnos" "$D/$sn.accnos" ;;
    UCHIME)  # dereplicate=t for Illumina, f for PacBio (paper)
      local der=t; [[ "$CHIM_PLATFORM" == pacbio ]] && der=f
      # mothur's uchime refuses file paths longer than 257 characters: run it in a short temporary folder
      local u; u=$(mktemp -d "${TMPDIR:-/tmp}/cbu.XXXXXX"); cp "$b.fasta" "$b.count_table" "$u/"
      mothur_q "#set.logfile(name=$log);set.dir(output=$u);chimera.uchime(fasta=$u/${sn}_prechim.fasta, count=$u/${sn}_prechim.count_table, dereplicate=$der, processors=$P)" >/dev/null 2>&1
      rm -f "$u/${sn}_prechim.fasta" "$u/${sn}_prechim.count_table"; cp "$u"/* "$D/" 2>/dev/null; rm -rf "$u"
      [[ -s "$b.denovo.uchime.chimeras" ]] || return 1
      cp "$b.denovo.uchime.accnos" "$D/$sn.accnos" ;;
    UCHIME3) # size-annotated, abundance-sorted input
      awk -F'\t' 'NR==FNR{if ($1 !~ /^(#|Representative_Sequence)/) ab[$1]=$2; next}
                  /^>/{id=substr($1,2); print ">" id ";size=" ab[id] ";"; next} {print}' "$b.count_table" "$b.fasta" \
        | awk '/^>/{if (h) print h "\t" s; h=$0; s=""; next}{s=s $0} END{if (h) print h "\t" s}' \
        | awk -F'\t' '{split($1,a,"size="); print a[2]+0 "\t" $0}' | sort -k1,1nr -s | cut -f2- | tr '\t' '\n' > "$b.size.fasta"
      "$USEARCH" -uchime3_denovo "$b.size.fasta" -uchimeout "${b}_uchime3_uchimeout.txt" \
        -chimeras "$b.chimeras.fasta" -nonchimeras "$b.nonchimeras.fasta" > "$log" 2>&1
      chim_fasta_ids "$b.chimeras.fasta" > "$D/$sn.accnos" ;;
    Perseus)
      mothur_q "#set.logfile(name=$log);set.dir(output=$D);chimera.perseus(fasta=$b.fasta, count=$b.count_table, processors=$P, removechimeras=f)" >/dev/null 2>&1
      cp "$b.perseus.accnos" "$D/$sn.accnos" ;;
    ChimeraSlayer)  # de novo: reference=self
      al=$(chim_align "$sn" "$fa") || return 1; cp "$al" "$b.align"
      mothur_q "#set.logfile(name=$log);set.dir(output=$D);chimera.slayer(fasta=$b.align, count=$b.count_table, reference=self, numwanted=${CHIM_SLAYER_NUMWANTED:-15}, processors=$P)" >/dev/null 2>&1
      cp "$b.slayer.accnos" "$D/$sn.accnos" ;;
    UCHIME_ref)
      local u; u=$(mktemp -d "${TMPDIR:-/tmp}/cbu.XXXXXX"); cp "$b.fasta" "$u/"; ln -s "$CHIM_FASTA" "$u/ref.fasta"   # uchime path limit (257)
      mothur_q "#set.logfile(name=$log);set.dir(output=$u);chimera.uchime(fasta=$u/${sn}_prechim.fasta, reference=$u/ref.fasta, processors=$P)" >/dev/null 2>&1
      rm -f "$u/${sn}_prechim.fasta" "$u/ref.fasta"; cp "$u"/* "$D/" 2>/dev/null; rm -rf "$u"
      [[ -s "$b.ref.uchime.chimeras" ]] || return 1
      cp "$b.ref.uchime.accnos" "$D/$sn.accnos" ;;
    CATCh)   # benchmark de novo CATCh: CATCh_denovo.pl _m d on this layer's UCHIME + ChimeraSlayer + Perseus output, WEKA denovo.model
      local C="$PIPE_DIR/third_party/CATCh" R="$D/run_cwd" dn="$CHIM_ROOT/Denovo_Tools_Run" f
      local xu="$dn/UCHIME/$CHIM_STUDY/$sn/${sn}_prechim.denovo.uchime.chimeras"
      local ys="$dn/ChimeraSlayer/$CHIM_STUDY/$sn/${sn}_prechim.slayer.chimeras"
      local zp="$dn/Perseus/$CHIM_STUDY/$sn/${sn}_prechim.perseus.chimeras"
      for f in "$xu" "$ys" "$zp"; do [[ -s "$f" ]] || { echo "CATCh needs $f (UCHIME, ChimeraSlayer, Perseus)" > "$log"; return 1; }; done
      mkdir -p "$R"
      ln -sf "$C/CATCh_denovo.pl" "$R/CATCh.pl"; ln -sf "$C/denovo.model" "$R/denovo.model"
      ln -sf "$C/weka.jar" "$R/weka_.jar"; ln -sf "$C/mothur" "$R/mothur"; ln -sf "$C/uchime" "$R/uchime"
      mothur_q "#set.logfile(name=$log);set.dir(output=$D);unique.seqs(fasta=$b.fasta, count=$b.count_table, format=name)" >/dev/null 2>&1
      [[ -s "$b.unique.names" ]] || return 1
      ( cd "$R" && TERM="${TERM:-xterm}" perl CATCh.pl _f "$b.unique.fasta" _n "$b.unique.names" _h "$D" _i "$sn" \
          _m d _p "$P" _y "$ys" _z "$zp" _x "$xu" ) >> "$log" 2>&1
      f="$D/$sn/Tools_Results/CATCH_Result.arff.Final_Result"
      [[ $(awk 'NR>1' "$f" 2>/dev/null | wc -l) -gt 0 ]] || return 1
      awk -F'\t' 'NR>1 && $2=="Chimeric"{print $1}' "$f" > "$D/$sn.accnos"
      rm -rf "$R" "$b.unique.fasta" ;;
    ChimeraSlayer_orig)   # original Perl ChimeraSlayer on the mothur alignment
      al=$(chim_align "$sn" "$fa") || return 1
      mkdir -p "$D/_align"; cp "$al" "$D/_align/${sn}_prechim.align"
      bash "$PIPE_DIR/lib/chimera/run_chimeraslayer_generic.sh" --cs-dir "$CS_DIR" --gold "$CHIM_ALIGNED" \
        --slayer-run "$D/_align" --out "$D/_cs" > "$log" 2>&1
      [[ -f "$D/_cs/${sn}_prechim/${sn}_prechim.chimeraslayer.accnos" ]] || return 1
      mv "$D/_cs/${sn}_prechim/"* "$D/" && rm -rf "$D/_cs" "$D/_align"
      cp "$D/${sn}_prechim.chimeraslayer.accnos" "$D/$sn.accnos" ;;
    VSEARCH_ref)
      "$VSEARCH" --uchime_ref "$b.fasta" --db "$CHIM_FASTA" --uchimeout "$b.uchime.tsv" \
        --chimeras "$b.chimeras.fasta" --nonchimeras "$b.nonchimeras.fasta" > "$log" 2>&1 || return 1
      chim_fasta_ids "$b.chimeras.fasta" > "$D/$sn.accnos" ;;
    UCHIME2_*)
      "$USEARCH" -uchime2_ref "$b.fasta" -db "$CHIM_FASTA" -mode "${tool#UCHIME2_}" -strand plus \
        -uchimeout "$b.uchime2.tsv" -chimeras "$b.chimeras.fasta" -notmatched "$b.notmatched.fasta" > "$log" 2>&1 || return 1
      chim_fasta_ids "$b.chimeras.fasta" > "$D/$sn.accnos" ;;
    CATCh_ref)  # final configuration: CATCh.pl UCHIME + DECIPHER, mothur slayer as CS feature, no Pintail, WEKA
      if [[ "$CHIM_DECIPHER_DB" != grouped ]]; then   # paper: CATCh.pl UCHIME step only; DECIPHER feature = Wang-grouped DECIPHER
        local C="$PIPE_DIR/third_party/CATCh" R="$D/run_cwd" f sl
        mkdir -p "$R"; for f in CATCh.pl mothur uchime weka.jar Reference.model gold.fa; do ln -sf "$C/$f" "$R/$f"; done
        awk '/^>/{id=substr($1,2); print id "\t" id}' "$b.fasta" > "$b.names"
        ( cd "$R" && TERM="${TERM:-xterm}" perl CATCh.pl _f "$b.fasta" _m r _n "$b.names" _h "$D" _o u _p 1 _u "$R/gold.fa" _i "$sn" ) > "$log" 2>&1
        [[ -s "$D/$sn/Tools_Results/Uchime_Result" ]] || return 1
        chim_decipher_wang "$b" "$D" "$P" || return 1
        awk 'FILENAME==ARGV[1]{for (i=1;i<=NF;i++) f[$i]=1; next} /^>/{n++; print ((n in f) ? 1 : 0)}' "$b.decipher.result" "$b.fasta" > "$D/$sn/Tools_Results/Decipher_Result"
        al=$(chim_align "$sn" "$fa") || return 1; cp "$al" "$b.align"
        mothur_q "#set.dir(output=$D);chimera.slayer(fasta=$b.align, reference=$CHIM_ALIGNED, processors=$P)" >> "$log" 2>&1
        python3 "$PIPE_DIR/lib/chimera/catch_ref.py" "$b.names" "$D/$sn/Tools_Results/Uchime_Result" \
          "$D/$sn/Tools_Results/Decipher_Result" "$b.slayer.chimeras" "$C" "$b.CATCh_ref" >> "$log" 2>&1 || return 1
        rm -rf "$R"; cp "$b.CATCh_ref.accnos" "$D/$sn.accnos"; rm -f "$b.fasta" "$b.count_table" "$b.align" "$D"/mothur.*.logfile; return 0
      fi
      local C="$PIPE_DIR/third_party/CATCh" R="$D/run_cwd" f sl
      mkdir -p "$R"
      for f in CATCh.pl mothur uchime weka.jar Reference.model gold.fa ChimeraFinder.R silva_gold_ref.sqlite \
               silva_gold_degapped_grouped.fasta build_query_groups.sh; do ln -sf "$C/$f" "$R/$f"; done
      awk '/^>/{id=substr($1,2); print id "\t" id}' "$b.fasta" > "$b.names"
      bash "$C/build_query_groups.sh" "$b.fasta" "$b.query_groups.tsv" "$C/silva_gold_degapped_grouped.fasta" > "$log" 2>&1 || return 1
      ( cd "$R" && CATCH_DECIPHER_DB="$R/silva_gold_ref.sqlite" CATCH_QUERY_GROUPS="$b.query_groups.tsv" \
          CATCH_MAX_GROUP_SIZE="$CHIM_DECIPHER_GROUP" TERM="${TERM:-xterm}" \
          perl CATCh.pl _f "$b.fasta" _m r _n "$b.names" _h "$D" _w "$R/silva_gold_ref.sqlite" _o ud _p "$P" \
            _r "$CHIM_ALIGNED" _u "$R/gold.fa" _l "$CHIM_ALIGNED" _i "$sn" ) >> "$log" 2>&1
      [[ -s "$D/$sn/Tools_Results/Uchime_Result" && -s "$D/$sn/Tools_Results/Decipher_Result" ]] || return 1
      # ChimeraSlayer feature = mothur chimera.slayer (reference), run here only (not a reported tool)
      al=$(chim_align "$sn" "$fa") || return 1; cp "$al" "$b.align"
      mothur_q "#set.dir(output=$D);chimera.slayer(fasta=$b.align, reference=$CHIM_ALIGNED, processors=$P)" >> "$log" 2>&1
      sl="$b.slayer.chimeras"
      python3 "$PIPE_DIR/lib/chimera/catch_ref.py" "$b.names" "$D/$sn/Tools_Results/Uchime_Result" \
        "$D/$sn/Tools_Results/Decipher_Result" "$sl" "$C" "$b.CATCh_ref" >> "$log" 2>&1 || return 1
      rm -rf "$R"; cp "$b.CATCh_ref.accnos" "$D/$sn.accnos" ;;
    DECIPHER)   # paper: Wang genus groups + FindChimeras (CHIM_DECIPHER_DB); decipher_db=grouped: CATCh's SILVA gold groups
      if [[ "$CHIM_DECIPHER_DB" != grouped ]]; then
        chim_decipher_wang "$b" "$D" "$P" || return 1
        awk 'NR==FNR{for (i=1;i<=NF;i++) f[$i]=1; next} /^>/{n++; if (n in f) print substr($1,2)}' "$b.decipher.result" "$b.fasta" > "$D/$sn.accnos"
        rm -f "$b.fasta" "$b.count_table" "$D"/mothur.*.logfile; return 0
      fi
      local C="$PIPE_DIR/third_party/CATCh"
      bash "$C/build_query_groups.sh" "$b.fasta" "$b.query_groups.tsv" "$C/silva_gold_degapped_grouped.fasta" > "$log" 2>&1 || return 1
      ( cd "$D" && CATCH_DECIPHER_DB="$C/silva_gold_ref.sqlite" CATCH_QUERY_GROUPS="$b.query_groups.tsv" \
          CATCH_MAX_GROUP_SIZE="$CHIM_DECIPHER_GROUP" \
          R --slave --args NA "$b.fasta" NA "$b.decipher.sqlite" "$b.decipher.result" < "$C/ChimeraFinder.R" ) >> "$log" 2>&1
      [[ -f "$b.decipher.result" ]] || return 1
      # result = 1-based positions in the fasta of the flagged sequences
      awk 'NR==FNR{for (i=1;i<=NF;i++) f[$i]=1; next} /^>/{n++; if (n in f) print substr($1,2)}' \
        "$b.decipher.result" "$b.fasta" > "$D/$sn.accnos"
      rm -f "$b.decipher.sqlite" ;;
    *) echo "chim_run_tool: unknown tool $tool" >&2; return 1 ;;
  esac
  local rc=$?
  rm -f "$b.fasta" "$b.count_table" "$b.align" "$D"/mothur.*.logfile
  [[ $rc -eq 0 && -f "$D/$sn.accnos" ]]
}

chimera_study() {
  local s="$1" sout="$2" params="$3" threads="$4" root="$5"
  local tools sdir sn fa ct tool D t0 st n_asv n_chim summary
  mapfile -t tools < <(chim_tool_list "$(pget "$params" chimera_tools)") || return 1
  # CATCh (de novo) is an ensemble of UCHIME + ChimeraSlayer + Perseus: run those first
  if printf '%s\n' "${tools[@]}" | grep -qx CATCh; then
    local dep rest=()
    for t in "${tools[@]}"; do [[ "$t" == CATCh ]] || rest+=("$t"); done
    for dep in UCHIME ChimeraSlayer Perseus; do printf '%s\n' "${rest[@]}" | grep -qx "$dep" || rest+=("$dep"); done
    tools=("${rest[@]}" CATCh)
  fi
  # ITS: no alignment database (ITS cannot be aligned across fungi) -> ChimeraSlayer and CATCh (de novo and reference) are not run (paper)
  if [[ $(pget "$params" metrics_marker) == ITS ]]; then
    local keep=() skip=()
    for t in "${tools[@]}"; do case "$t" in ChimeraSlayer|CATCh|ChimeraSlayer_orig|CATCh_ref) skip+=("$t") ;; *) keep+=("$t") ;; esac; done
    (( ${#skip[@]} )) && echo "  ITS: not run (no alignment database): ${skip[*]}"
    tools=("${keep[@]}")
  fi
  CHIM_STUDY="$s"; CHIM_SOUT="$sout"; CHIM_ROOT="$root"; CHIM_THREADS="$threads"
  CHIM_PLATFORM=$(pget "$params" platform)
  CHIM_ALIGNED=$(pget "$params" chimera_ref_aligned)
  if [[ "$CHIM_ALIGNED" == NA ]]; then CHIM_ALIGNED="$PIPE_DIR/refs/silva.gold.align"; else CHIM_ALIGNED=$(study_path "$CHIM_ALIGNED" "$s"); fi
  CHIM_FASTA=$(pget "$params" chimera_ref_fasta)
  if [[ "$CHIM_FASTA" == NA ]]; then CHIM_FASTA="$PIPE_DIR/refs/silva.gold.degapped.fasta"; else CHIM_FASTA=$(study_path "$CHIM_FASTA" "$s"); fi
  CHIM_DECIPHER_GROUP=$(pget "$params" decipher_max_group_size)
  CHIM_DECIPHER_DB=$(pget "$params" decipher_db)   # rdp (default, 16S) | grouped (CATCh SILVA gold groups) | folder from lib/build_decipher_db.sh
  case "$CHIM_DECIPHER_DB" in rdp|NA|"") CHIM_DECIPHER_DB="$PIPE_DIR/refs/decipher_rdp" ;; grouped) ;; *) CHIM_DECIPHER_DB=$(study_path "$CHIM_DECIPHER_DB" "$s") ;; esac
  if [[ "$CHIM_DECIPHER_DB" != grouped ]] && printf '%s\n' "${tools[@]}" | grep -qxE 'DECIPHER|CATCh_ref'; then
    [[ -s "$CHIM_DECIPHER_DB/rdp_ref.sqlite" ]] || { echo "chimera layer: DECIPHER reference not found: $CHIM_DECIPHER_DB (run ./install.sh, or lib/build_decipher_db.sh)" >&2; return 1; }
  fi
  for f in "$CHIM_ALIGNED" "$CHIM_FASTA"; do
    [[ -s "$f" ]] || { echo "chimera layer: reference not found: $f (run ./install.sh or set chimera_ref_*)" >&2; return 1; }
  done
  summary="$sout/chimera_summary.tsv"; mkdir -p "$sout/chimera_calls"
  printf 'tool\tapproach\tsample\tn_asv\tn_chimera\tstatus\tseconds\n' > "$summary"
  echo "-- chimera layer: ${#tools[@]} tool(s): ${tools[*]}"
  echo "     references: aligned=$CHIM_ALIGNED  unaligned=$CHIM_FASTA"
  chim_sample() {   # all tools on one sample; summary rows -> $sout/chimera_calls/.<sample>.summary
    local sdir="$1" sn fa ct n_asv tool D t0 st n_chim sm
    sn=$(basename "$sdir"); fa="$sdir/${sn}_prechim.fasta"; ct="$sdir/${sn}_prechim.count_table"
    [[ -f "$fa" && -f "$ct" ]] || return 0
    # truth-only input when the truth-correction layer ran (every tool sees chimera + non-chimera ASVs only)
    if [[ -s "$sout/Truth_Corrected/$sn/${sn}_truth.fasta" ]]; then
      fa="$sout/Truth_Corrected/$sn/${sn}_truth.fasta"; ct="$sout/Truth_Corrected/$sn/${sn}_truth.count_table"; CHIM_TRUTH_ONLY=1
    fi
    sm="$sout/chimera_calls/.$sn.summary"; : > "$sm"
    n_asv=$(grep -c '^>' "$fa")
    for tool in "${tools[@]}"; do
      local appr=reference dirn=Reference_Tools_Run
      chim_is_denovo "$tool" && { appr=denovo; dirn=Denovo_Tools_Run; }
      D="$root/$dirn/$tool/$s/$sn"; rm -rf "$D"; mkdir -p "$D"
      t0=$SECONDS
      if chim_run_tool "$tool" "$sn" "$fa" "$ct" "$D"; then st=OK; n_chim=$(grep -c . "$D/$sn.accnos")
      else st=FAILED; n_chim=NA; echo "WARNING: [chimera $tool $sn] failed - see $D/$sn.$tool.log" >&2; fi
      printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$tool" "$appr" "$sn" "$n_asv" "$n_chim" "$st" "$((SECONDS - t0))" >> "$sm"
    done
    # ASV x tool call matrix for this sample
    awk -F'\t' -v root="$root" -v s="$s" -v sn="$sn" -v tools="${tools[*]}" '
      BEGIN { n = split(tools, T, " ") }
      /^>/ { ids[++m] = substr($1, 2) }
      END {
        for (i = 1; i <= n; i++) {
          dirn = (T[i] ~ /^(DADA2|VSEARCH|UCHIME|UCHIME3|ChimeraSlayer|Perseus|CATCh)$/) ? "Denovo_Tools_Run" : "Reference_Tools_Run"
          f = root "/" dirn "/" T[i] "/" s "/" sn "/" sn ".accnos"
          ok[i] = ((getline line < f) >= 0); close(f)
          if (ok[i]) while ((getline line < f) > 0) c[i, line] = 1
          close(f)
        }
        printf "ASV"; for (i = 1; i <= n; i++) printf "\t%s", T[i]; print ""
        for (k = 1; k <= m; k++) { printf "%s", ids[k]
          for (i = 1; i <= n; i++) printf "\t%s", (ok[i] ? ((i, ids[k]) in c ? 1 : 0) : "NA"); print "" }
      }' "$fa" > "$sout/chimera_calls/${sn}_calls.tsv"
    echo "     $sn: $n_asv ASVs, $(awk -F'\t' '$6=="OK"' "$sm" | wc -l)/${#tools[@]} tools OK"
  }
  # wait on the sample jobs only: a bare `wait` also waits for the caller's log process substitution and never returns
  local jobs="${CHIM_JOBS:-1}" pids=()
  for sdir in "$sout"/*/; do
    case "$(basename "$sdir")" in Truth|Truth_Corrected|chimera_calls|Metrics|Diversity|_work|demultiplexed) continue ;; esac
    chim_sample "$sdir" & pids+=($!)
    (( ${#pids[@]} >= jobs )) && { wait "${pids[@]}"; pids=(); }
  done
  (( ${#pids[@]} )) && wait "${pids[@]}"
  cat "$sout"/chimera_calls/.*.summary >> "$summary" 2>/dev/null; rm -f "$sout"/chimera_calls/.*.summary
  local n_fail; n_fail=$(awk -F'\t' 'NR>1 && $6=="FAILED"' "$summary" | wc -l)
  echo "-- chimera layer: $n_fail failed tool run(s) -> $summary"
  [[ $n_fail -eq 0 ]]
}
