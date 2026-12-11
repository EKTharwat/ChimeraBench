#!/usr/bin/env bash
# Rewrite the authors' absolute paths in revision/scripts so the scripts run on another machine.
# Usage: revision/relocate.sh <paper_root> <benchmark_root> [scripts_dir]
#   paper_root     = folder holding 02_Technical_Run/04_Evaluation_Output (authors: .../BMC_Benchmark_Final)
#   benchmark_root = folder holding raw_data/ (tool runs, cost run) (authors: .../Final_Corrected_truth)
#   scripts_dir    = the scripts folder to rewrite in place (default: revision/scripts next to this file)
set -euo pipefail
P=${1:?paper_root}; F=${2:?benchmark_root}; S=${3:-$(cd "$(dirname "$0")" && pwd)/scripts}
A=/media/bioinformatics/HDD/Benchmark_Paper
grep -rlZ "$A" "$S" | xargs -0 -r sed -i \
  -e "s#$A/BMC_Benchmark_Final/03_Scripts#$S#g" \
  -e "s#$A/BMC_Benchmark_Final#$P#g" \
  -e "s#$A/Final_Corrected_truth/scripts/29#$S/03_Computational_Cost/29#g" \
  -e "s#$A/Final_Corrected_truth#$F#g"
echo "relocated: $S"
