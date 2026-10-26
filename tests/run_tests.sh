#!/usr/bin/env bash
# Full test suite: R unit tests + end-to-end runs on the small fixtures in tests/data.
#   tests/run_tests.sh [--usearch EXE] [--mothur EXE] [--keep]
# Output goes to a temporary directory (printed; removed on success unless --keep).
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; cd "$ROOT" || exit 1
USEARCH="${USEARCH:-usearch}"; MOTHUR="${MOTHUR:-mothur}"; KEEP=0
while [[ $# -gt 0 ]]; do case "$1" in --usearch) USEARCH="$2"; shift 2;; --mothur) MOTHUR="$2"; shift 2;;
  --keep) KEEP=1; shift;; *) echo "unknown: $1"; exit 2;; esac; done
T="$(mktemp -d "${TMPDIR:-/tmp}/dada2pp_test.XXXXXX")"; D="$ROOT/tests/data"
pass=0; fail=0
ok()  { echo "  PASS  $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL  $1"; fail=$((fail + 1)); }
run() { local name="$1"; shift; if "$@" > "$T/$name.out" 2>&1; then ok "$name"; else bad "$name (see $T/$name.out)"; fi; }

echo "== unit tests"
for t in tests/test_*.R; do run "$(basename "$t" .R)" Rscript "$t"; done

echo "== illumina (paired, -stripleft 20/20, primers absent -> warning expected)"
printf 'study\tplatform\tprimer_fwd\tprimer_rev\tstrip_fwd\tstrip_rev\ttruncF\ttruncR\n' > "$T/ill.tsv"
printf 'mockA\tillumina\tGTGCCAGCMGCCGCGGTAA\tGGACTACHVGGGTWTCTAAT\t20\t20\t0\t120\n' >> "$T/ill.tsv"
run illumina_run ./dada2_preprocess.sh --input "$D/illumina" --config "$T/ill.tsv" --out "$T/out_ill" --usearch "$USEARCH" --threads 4
run illumina_outputs Rscript tests/check_outputs.R "$T/out_ill/mockA" 5
run illumina_primer_warning grep -q "WARNING: \[HMPMockV1.1.Even1_1_L001 R1\]" "$T/out_ill/mockA/dada2.log"
run illumina_reads_trimmed_to_131 bash -c "awk -F, 'NR>1 && \$3!=\$2{bad=1} END{exit bad}' '$T/out_ill/mockA/read_tracking.csv'"
run illumina_skip_existing bash -c "./dada2_preprocess.sh --input '$D/illumina' --config '$T/ill.tsv' --out '$T/out_ill' --usearch '$USEARCH' | grep -q 'output exists, skipping'"

echo "== illumina demultiplex (index read, QIIME mapping file, auto orientation)"
printf 'study\tplatform\tprimer_fwd\tprimer_rev\tstrip_fwd\tstrip_rev\ttruncF\ttruncR\tdemultiplex\tbarcode_file\n' > "$T/dmx.tsv"
printf 'mockD\tillumina\tGTGCCAGCMGCCGCGGTAA\tGGACTACHVGGGTWTCTAAT\t0\t0\t0\t140\tyes\tsample-metadata.tsv\n' >> "$T/dmx.tsv"
run demux_run ./dada2_preprocess.sh --input "$D/illumina_demux" --config "$T/dmx.tsv" --out "$T/out_dmx" --threads 4
run demux_total_equals_input bash -c "[[ \$(awk -F'\t' '\$1==\"TOTAL\"{print \$2}' '$T/out_dmx/mockD/demux_summary.tsv') == 30000 ]]"
run demux_r1_unchanged bash -c "[[ \$(zcat '$T/out_dmx/mockD/demultiplexed/HMPMockV1.1.Even1/HMPMockV1.1.Even1_R1.fastq.gz' | awk 'NR==2{print length}') == 151 ]]"
run demux_outputs Rscript tests/check_outputs.R "$T/out_dmx/mockD" 5

echo "== pacbio (synthetic HiFi, removePrimers orient)"
printf 'study\tplatform\tprimer_fwd\tprimer_rev\tmin_len\tmax_len\n' > "$T/pb.tsv"
printf 'pbS\tpacbio\tAGRGTTYGATYMTGGCTCAG\tRGYTACCTTGTTACGACTT\t1300\t1600\n' >> "$T/pb.tsv"
run pacbio_run ./dada2_preprocess.sh --input "$D/pacbio" --config "$T/pb.tsv" --out "$T/out_pb" --threads 4
run pacbio_outputs Rscript tests/check_outputs.R "$T/out_pb/pbS" 4

echo "== truth layer (mothur seq.error on existing output; reference = the run's own nochim ASVs)"
if "$MOTHUR" --version >/dev/null 2>&1; then
  cp "$T/out_pb/pbS/pbS_nochim_combined.fasta" "$T/pb_ref.fasta"
  run truth_run_on_existing bash -c "./dada2_preprocess.sh --input '$D/pacbio' --config '$T/pb.tsv' --out '$T/out_pb' \
      --threads 4 --mothur '$MOTHUR' --truth-ref '$T/pb_ref.fasta' | grep -q 'skipped+truth'"
  run truth_8_files_and_log_per_sample bash -c "for d in sampleA sampleB; do
      for x in summary seq chimera seq.forward seq.reverse count matrix ref; do
        [[ -s '$T/out_pb/pbS/Truth/'\$d/\${d}_prechim.error.\$x ]] || exit 1; done
      grep -q 'Overall error rate' '$T/out_pb/pbS/Truth/'\$d/\${d}_prechim.seq.error.log || exit 1; done"
  run truth_summary_ok bash -c "[[ \$(awk -F'\t' 'NR>1 && \$2==\"OK\"' '$T/out_pb/pbS/Truth/truth_summary.tsv' | wc -l) == 2 ]]"
  run truth_ignorechimeras_default bash -c "grep -q 'ignorechimeras=true' '$T/out_pb/pbS/Truth/sampleA/sampleA_prechim.seq.error.log'"
  rel=$(realpath --relative-to "$D/pacbio/pbS" "$T/pb_ref.fasta")   # config path with "..": mothur cannot open those
  run truth_relative_dotdot_ref bash -c "./chimerabench --input '$D/pacbio' --config '$T/pb.tsv' --out '$T/out_pb_rel' --threads 4 \
      --mothur '$MOTHUR' --set 'truth_ref=$rel' >/dev/null 2>&1; [[ \$(awk -F'\t' 'NR>1 && \$2==\"OK\"' '$T/out_pb_rel/pbS/Truth/truth_summary.tsv' | wc -l) == 2 ]]"
  run truth_missing_ref_rejected bash -c "! ./dada2_preprocess.sh --input '$D/pacbio' --config '$T/pb.tsv' --out '$T/out_pb' --set truth_ref=/no/such.fasta >/dev/null 2>&1"
else
  echo "  SKIP  truth layer tests (mothur not runnable: $MOTHUR)"
fi

echo "== chimera + metrics layers (all 19 tools on the PacBio fixture; it has no true chimeras: edge case)"
if [[ -f refs/silva.gold.align && -d third_party/microbiomeutil-r20110519/ChimeraSlayer ]] && command -v vsearch >/dev/null \
   && "$MOTHUR" --version >/dev/null 2>&1; then
  run chimera_metrics_run bash -c "./chimerabench --input '$D/pacbio' --config '$T/pb.tsv' --out '$T/out_pb' --threads 4 \
      --mothur '$MOTHUR' --truth-ref '$T/pb_ref.fasta' --chimera | grep -q 'skipped+chimera+metrics'"
  run chimera_all_tools_ok bash -c "[[ \$(awk -F'\t' 'NR>1 && \$6==\"OK\"' '$T/out_pb/pbS/chimera_summary.tsv' | wc -l) == 38 ]]"
  run metrics_tables bash -c "for f in summary per_replicate study_average bin_sensitivity ztest_bins ztest_tools; do
      [[ -f '$T/out_pb/pbS/Metrics/'\$f.tsv ]] || exit 1; done; [[ -s '$T/out_pb/pbS/Metrics/metrics.xlsx' ]]"
  # diversity layer on the existing output, with a small contaminant database (the fixture reference, SILVA-style)
  BLASTBIN="${CONDA_PREFIX:-}/opt/blast-2.9.0/bin"
  if [[ -x "$BLASTBIN/makeblastdb" ]]; then
    awk '/^>/{n++; print ">X" n; next} {print}' "$T/pb_ref.fasta" > "$T/tinydb.fasta"
    grep '^>' "$T/tinydb.fasta" | sed 's/^>//' | awk '{print $1 "\tBacteria;Phylum;Class;Order;Family;Genus" NR ";"}' > "$T/tinydb.tax.tsv"
    "$BLASTBIN/makeblastdb" -in "$T/tinydb.fasta" -dbtype nucl -out "$T/tinydb" >/dev/null
    run diversity_run bash -c "rm -rf '$T/out_pb/pbS/Diversity' && ./chimerabench --input '$D/pacbio' --config '$T/pb.tsv' --out '$T/out_pb' --threads 4 \
        --mothur '$MOTHUR' --truth-ref '$T/pb_ref.fasta' --chimera --set 'diversity_db=$T/tinydb' | grep -q '+diversity'"
    run diversity_tables bash -c "for f in abundance_master asv_classification da_paired_wilcoxon alpha_diversity; do
        [[ -s '$T/out_pb/pbS/Diversity/'\$f.tsv ]] || exit 1; done; head -1 '$T/out_pb/pbS/Diversity/abundance_master.tsv' | grep -q 'Truth|pbS__sampleA'"
  else
    echo "  SKIP  diversity layer test (BLAST+ from ./install.sh not found)"
  fi
else
  echo "  SKIP  chimera + metrics tests (run ./install.sh: needs refs/, original ChimeraSlayer, vsearch, mothur)"
fi
run space_in_path_rejected bash -c "mkdir -p '$T/a b' && ./chimerabench --input '$D/pacbio' --config '$T/pb.tsv' --out '$T/a b/out' 2>&1 | grep -q 'must not contain spaces'"

echo "== config errors are caught before running"
printf 'study\tplatform\tprimer_fwd\tprimer_rev\tdemultiplex\n' > "$T/badpb.tsv"
printf 'pbS\tpacbio\tAGRGTTYGATYMTGGCTCAG\tRGYTACCTTGTTACGACTT\tyes\n' >> "$T/badpb.tsv"
run pacbio_demux_rejected bash -c "! ./dada2_preprocess.sh --input '$D/pacbio' --config '$T/badpb.tsv' --out '$T/out_bad' 2>&1 | grep -q lima && exit 1 || ! ./dada2_preprocess.sh --input '$D/pacbio' --config '$T/badpb.tsv' --out '$T/out_bad' >/dev/null 2>&1"
printf 'study\tplatform\tprimer_fwd\tprimer_rev\n' > "$T/okpb.tsv"
printf 'pbS\tpacbio\tAGRGTTYGATYMTGGCTCAG\tRGYTACCTTGTTACGACTT\n' >> "$T/okpb.tsv"
printf 'study\tplatform\tprimer_fwd\tprimer_rev\n' > "$T/two.tsv"
printf 'pbS\tpacbio\tAGRGTTYGATYMTGGCTCAG\tRGYTACCTTGTTACGACTT\nnot_downloaded\tpacbio\tAGRGTTYGATYMTGGCTCAG\tRGYTACCTTGTTACGACTT\n' >> "$T/two.tsv"
run studies_subset_validated_only ./chimerabench --input "$D/pacbio" --config "$T/two.tsv" --out "$T/out_two" --studies pbS --check-only
run missing_study_still_rejected bash -c "! ./chimerabench --input '$D/pacbio' --config '$T/two.tsv' --out '$T/out_two' --check-only >/dev/null 2>&1"
run metrics_bins_rejected bash -c "Rscript R/config.R validate --config '$T/okpb.tsv' --input '$D/pacbio' --set metrics_bins=divergence=x 2>&1 | grep -q metrics_bins"
run metrics_yes_needs_layers bash -c "Rscript R/config.R validate --config '$T/okpb.tsv' --input '$D/pacbio' --set metrics=yes 2>&1 | grep -q 'needs truth_ref and chimera_tools'"
run metrics_bins_accepted Rscript R/config.R validate --config "$T/okpb.tsv" --input "$D/pacbio" --set metrics_bins=divergence=4,error_rate=m
run diversity_value_rejected bash -c "Rscript R/config.R validate --config '$T/okpb.tsv' --input '$D/pacbio' --set diversity=x 2>&1 | grep -q 'diversity must be'"
run diversity_percent_rejected bash -c "Rscript R/config.R validate --config '$T/okpb.tsv' --input '$D/pacbio' --set diversity_species_id=120 2>&1 | grep -q diversity_species_id"
run diversity_yes_needs_layers bash -c "Rscript R/config.R validate --config '$T/okpb.tsv' --input '$D/pacbio' --set diversity=yes 2>&1 | grep -q 'diversity=yes needs'"

echo "== metrics statistics"
run metrics_stats_unit "${PY:-python3}" tests/test_metrics_stats.py
run diversity_unit "${PY:-python3}" tests/test_diversity.py
run metrics_bin_rule_rejected bash -c "Rscript R/config.R validate --config '$T/okpb.tsv' --input '$D/pacbio' --set metrics_bin_rule=x 2>&1 | grep -q metrics_bin_rule"
run metrics_drop_asvs_rejected bash -c "Rscript R/config.R validate --config '$T/okpb.tsv' --input '$D/pacbio' --set metrics_drop_asvs=a:b 2>&1 | grep -q metrics_drop_asvs"

echo; echo "passed: $pass  failed: $fail"
if [[ $fail -eq 0 && $KEEP -eq 0 ]]; then rm -rf "$T"; else echo "test output kept in: $T"; fi
exit $(( fail > 0 ))
