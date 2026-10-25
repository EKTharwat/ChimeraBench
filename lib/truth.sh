#!/usr/bin/env bash
# Truth layer: mothur seq.error on each sample's pre-chimera ASVs against the mock reference.
# Sourced by dada2_preprocess.sh (needs pget from lib/demux.sh).
#
#   truth_study <out_study_dir> <params_file> <reference_fasta> <mothur_exe> <threads>
#
# Input   <out_study_dir>/<sample>/<sample>_prechim.{fasta,count_table}   (DADA2 output)
# Writes  <out_study_dir>/Truth/<sample>/<sample>_prechim.error.{summary,seq,chimera,seq.forward,
#                                         seq.reverse,count,matrix,ref}   (the 8 seq.error files)
#         <out_study_dir>/Truth/<sample>/<sample>_prechim.seq.error.log    (mothur log of that sample)
#         <out_study_dir>/Truth/truth_summary.tsv
#           sample, status, overall_error_rate, n_asv, n_chimera (numparents > 1), log
# seq.error(..., aligned=<truth_aligned>, ignorechimeras=<truth_ignore_chimeras>)   (seq.error has no processors option)

SEQERR_FILES=(summary seq chimera seq.forward seq.reverse count matrix ref)

truth_study() {
  local sout="$1" params="$2" ref="$3" mothur="$4" threads="$5"
  local ign aln tdir summary sdir sn fa ct dir log rate n_asv n_chim st n_ok=0 n_fail=0 missing f
  ign=$(pget "$params" truth_ignore_chimeras | tr 'A-Z' 'a-z')
  aln=$(pget "$params" truth_aligned | tr 'A-Z' 'a-z')
  tdir="$sout/Truth"; mkdir -p "$tdir"
  summary="$tdir/truth_summary.tsv"
  printf 'sample\tstatus\toverall_error_rate\tn_asv\tn_chimera\tlog\n' > "$summary"
  echo "-- truth: mothur seq.error  reference=$ref  ignorechimeras=$ign  aligned=$aln"
  for sdir in "$sout"/*/; do
    sn=$(basename "$sdir")
    fa="$sdir/${sn}_prechim.fasta"; ct="$sdir/${sn}_prechim.count_table"
    [[ -f "$fa" && -f "$ct" ]] || continue
    dir="$tdir/$sn"; rm -rf "$dir"; mkdir -p "$dir"
    log="$dir/${sn}_prechim.seq.error.log"
    # mothur names outputs after the fasta, so link the inputs into the sample folder first
    ln -s "$(realpath "$fa")" "$dir/${sn}_prechim.fasta"
    ln -s "$(realpath "$ct")" "$dir/${sn}_prechim.count_table"
    ( "$mothur" "#set.logfile(name=$log);set.dir(output=$dir);seq.error(fasta=$dir/${sn}_prechim.fasta, count=$dir/${sn}_prechim.count_table, reference=$ref, aligned=$aln, ignorechimeras=$ign)" \
      > /dev/null 2>> "$log" ) 2> /dev/null   # subshell: hide bash's notice of mothur's segfault at exit
    rm -f "$dir/${sn}_prechim.fasta" "$dir/${sn}_prechim.count_table"
    missing=""; for f in "${SEQERR_FILES[@]}"; do [[ -s "$dir/${sn}_prechim.error.$f" ]] || missing+=" error.$f"; done
    rate=$(awk -F'\t' '/Overall error rate:/{print $2; exit}' "$log")
    if [[ -z "$missing" && -n "$rate" ]]; then
      st=OK; n_ok=$((n_ok + 1))
      read -r n_asv n_chim < <(awk -F'\t' 'NR==1{for (i=1;i<=NF;i++) if ($i=="numparents") c=i; next}
                                       {n++; if ($c > 1) k++} END{print n+0, k+0}' "$dir/${sn}_prechim.error.summary")
    else
      st="FAILED${missing:+ (missing:$missing)}"; n_fail=$((n_fail + 1)); rate=NA; n_asv=NA; n_chim=NA
      echo "WARNING: [truth $sn] seq.error failed - see $log" >&2
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$sn" "$st" "$rate" "$n_asv" "$n_chim" "$log" >> "$summary"
  done
  [[ $((n_ok + n_fail)) -gt 0 ]] || { echo "truth: no <sample>/<sample>_prechim.fasta found in $sout" >&2; return 1; }
  echo "-- truth: $n_ok sample(s) OK, $n_fail failed -> $summary"
  column -t -s $'\t' "$summary" | cut -c1-110 | sed 's/^/     /'
  [[ $n_fail -eq 0 ]]
}
