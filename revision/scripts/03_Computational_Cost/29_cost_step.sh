#!/usr/bin/env bash
# One timed step of the computational-cost run (called by 29_computational_cost.sh under /usr/bin/time -v).
# Same commands / references as the final benchmark (ChimeraBench lib/chimera.sh chim_run_tool, 24_run_decipher_rdp.sh,
# 25b_run_catchref_rdp_reuse.sh), 8 processors. Usage: 29_cost_step.sh <step> <run_study> <run_sample> <platform> <root>
set -uo pipefail
STEP=$1; st=$2; sn=$3; pl=$4; ROOT=$5
FT=/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth/raw_data
FCB=/media/bioinformatics/HDD/Benchmark_Paper/Final_Confirmed_Benchmark
IN=$FT/tool_runs
export PIPE_DIR=$FCB/Software/ChimeraBench
export MOTHUR=$HOME/miniconda3/envs/dada2_preprocess/bin/mothur USEARCH=$FCB/Software/bin/usearch11.0.667_i86linux32 VSEARCH=$FCB/Software/bin/vsearch
export CS_DIR=$PIPE_DIR/third_party/microbiomeutil-r20110519 BLAST_LEGACY_DIR=/usr/bin
export PATH=$HOME/miniconda3/pkgs/cdbtools-0.99-h077b44d_12/bin:$PATH
REFS=$FCB/Reference_Databases/ChimeraBench_refs; DR=$FT/decipher_rdp/full; C=$PIPE_DIR/third_party/CATCh
CF=$C/ChimeraFinder.R; THR=8
source "$PIPE_DIR/lib/chimera.sh"
CHIM_STUDY=$st; CHIM_ROOT=$ROOT; CHIM_THREADS=$THR; CHIM_SOUT=$IN/inputs/$st; CHIM_DECIPHER_GROUP=-1
case $pl in PacBio|Nanopore) CHIM_PLATFORM=pacbio ;; *) CHIM_PLATFORM=illumina ;; esac
CHIM_ALIGNED=$REFS/silva.gold.align; CHIM_FASTA=$REFS/silva.gold.degapped.fasta
fa=$IN/inputs/$st/$sn/${sn}_prechim.fasta; ct=$IN/inputs/$st/$sn/${sn}_prechim.count_table
denovo=" VSEARCH UCHIME UCHIME3 ChimeraSlayer Perseus Bellerophon CATCh "
if [[ $denovo == *" $STEP "* ]]; then D=$ROOT/Denovo_Tools_Run/$STEP/$st/$sn; else D=$ROOT/Reference_Tools_Run/$STEP/$st/$sn; fi
mkdir -p "$D"; b=$D/${sn}_prechim
case $STEP in
  Align) chim_align "$sn" "$fa" > /dev/null ;;
  DADA2)   # removeBimeraDenovo (consensus) on this replicate's pre-chimera ASV table; PacBio minFoldParentOverAbundance = 3.5
    mfp=2; [[ $CHIM_PLATFORM == pacbio ]] && mfp=3.5
    Rscript -e "suppressPackageStartupMessages(library(dada2)); fa <- Biostrings::readDNAStringSet('$fa'); ct <- read.delim('$ct');
      st <- matrix(ct[[2]][match(names(fa), ct[[1]])], nrow = 1, dimnames = list('s', as.character(fa)));
      nc <- removeBimeraDenovo(st, method = 'consensus', minFoldParentOverAbundance = $mfp, multithread = $THR);
      writeLines(names(fa)[!(as.character(fa) %in% colnames(nc))], '$D/$sn.accnos')" > "$D/$sn.DADA2.log" 2>&1 ;;
  DECIPHER_RDP)   # mothur classify.seqs (Wang, RDP trainset 19, cutoff 0) -> genus groups -> FindChimeras (ChimeraFinder.R)
    cp "$fa" "$b.fasta"
    ( "$MOTHUR" "#set.dir(output=$D);classify.seqs(fasta=$b.fasta, reference=$DR/rdp.fasta, taxonomy=$DR/rdp.tax, cutoff=0, processors=$THR)" ) > "$D/classify.log" 2>&1
    tx=$(ls "$D"/*.wang.taxonomy | head -1)
    awk -F'\t' '{n=split($2,a,";"); g=a[6]; sub(/\(.*/,"",g); print $1"\t"g"\t100"}' "$tx" > "$b.query_groups.tsv"
    ( cd "$D" && CATCH_DECIPHER_DB="$DR/rdp_ref.sqlite" CATCH_QUERY_GROUPS="$b.query_groups.tsv" CATCH_MAX_GROUP_SIZE=-1 \
        R --slave --args NA "$b.fasta" NA "$b.decipher.sqlite" "$b.decipher.result" < "$CF" ) > "$D/$sn.DECIPHER_RDP.log" 2>&1
    awk 'NR==FNR{for (i=1;i<=NF;i++) f[$i]=1; next} /^>/{n++; if (n in f) print substr($1,2)}' "$b.decipher.result" "$b.fasta" > "$D/$sn.accnos"
    rm -f "$b.decipher.sqlite" ;;
  ChimeraSlayer_ref)   # CATCh_ref feature only: mothur chimera.slayer reference mode (SILVA gold), on the Align step output
    cp "$ROOT/Chimera_Alignment/$st/$sn/${sn}_prechim.align" "$b.align" || exit 1
    "$MOTHUR" "#set.dir(output=$D);chimera.slayer(fasta=$b.align, reference=$CHIM_ALIGNED, processors=$THR)" > "$D/$sn.ChimeraSlayer_ref.log" 2>&1
    [[ -f $b.slayer.chimeras ]] && cp "$b.slayer.accnos" "$D/$sn.accnos" ;;
  CATCh_ref_U)   # CATCh_ref: CATCh.pl UCHIME step (_o u, gold.fa)
    D=$ROOT/Reference_Tools_Run/CATCh_ref_RDP/$st/$sn; b=$D/${sn}_prechim; R=$D/run_cwd; mkdir -p "$R"
    for f in CATCh.pl mothur uchime weka.jar Reference.model gold.fa; do ln -sf "$C/$f" "$R/$f"; done
    cp "$fa" "$b.fasta"; awk '/^>/{id=substr($1,2); print id "\t" id}' "$b.fasta" > "$b.names"
    ( cd "$R" && TERM="${TERM:-xterm}" perl CATCh.pl _f "$b.fasta" _m r _n "$b.names" _h "$D" _o u _p 1 _u "$R/gold.fa" _i "$sn" ) > "$D/$sn.CATCh_ref_RDP.log" 2>&1 ;;
  CATCh_ref_WEKA)   # CATCh_ref: features UCHIME + DECIPHER_RDP + ChimeraSlayer_ref (mothur), no Pintail; WEKA SMOreg Reference.model, cutoff 0.62
    D=$ROOT/Reference_Tools_Run/CATCh_ref_RDP/$st/$sn; b=$D/${sn}_prechim
    dres=$ROOT/Reference_Tools_Run/DECIPHER_RDP/$st/$sn/${sn}_prechim.decipher.result
    sl=$ROOT/Reference_Tools_Run/ChimeraSlayer_ref/$st/$sn/${sn}_prechim.slayer.chimeras
    awk 'FILENAME==ARGV[1]{for (i=1;i<=NF;i++) f[$i]=1; next} /^>/{n++; print ((n in f) ? 1 : 0)}' "$dres" "$b.fasta" > "$D/$sn/Tools_Results/Decipher_Result"
    python3 "$PIPE_DIR/lib/chimera/catch_ref.py" "$b.names" "$D/$sn/Tools_Results/Uchime_Result" "$D/$sn/Tools_Results/Decipher_Result" \
      "$sl" "$C" "$b.CATCh_ref" >> "$D/$sn.CATCh_ref_RDP.log" 2>&1 && cp "$b.CATCh_ref.accnos" "$D/$sn.accnos" ;;
  *) chim_run_tool "$STEP" "$sn" "$fa" "$ct" "$D" ;;
esac
case $STEP in
  Align) [[ -s $ROOT/Chimera_Alignment/$st/$sn/${sn}_prechim.align ]] || exit 1 ;;
  CATCh_ref_U) [[ -s $D/$sn/Tools_Results/Uchime_Result ]] || exit 1 ;;
  *) [[ -f $D/$sn.accnos ]] || exit 1 ;;
esac
