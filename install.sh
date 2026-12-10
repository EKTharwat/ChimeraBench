#!/usr/bin/env bash
# Install everything ChimeraBench needs into a conda environment (no root needed).
#
#   ./install.sh                     # env "chimerabench"
#   ./install.sh --name myenv        # other env name
#   ./install.sh --prefix /path/env  # env at a path
#   ./install.sh --usearch /path/to/usearch   # use an existing usearch instead of downloading
#
#   ./install.sh --no-chimera-refs  # skip the chimera-layer downloads (SILVA gold, original ChimeraSlayer)
#   ./install.sh --no-diversity-db  # skip the diversity-layer contaminant databases (SILVA 138.2 NR99, ~200 MB)
#   ./install.sh --no-truth-db      # skip the truth-layer databases (SILVA, RDP, GG2, UNITE, RefSeq; ~1.8 GB)
#   ./install.sh --locked           # exact package versions of the tested environment (environment.lock.yml)
#
# Steps: conda/mamba env from environment.yml -> usearch binary into <env>/bin -> mothur 1.48.0 into <env>/opt
#        -> chimera layer: SILVA gold (mothur) into refs/, microbiomeutil (original ChimeraSlayer) into third_party/
#        -> diversity layer: SILVA 138.2 NR99 BLAST databases (prokaryotes, eukaryotes) into refs/
#        -> truth layer: public databases of the contaminant check into refs/truth_db (lib/download_truth_db.sh)
#        -> check_deps.sh
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NAME="chimerabench"; PREFIX=""; USEARCH_SRC=""; CHIM_REFS=1; DIV_DB=1; TRUTH_DB=1; ENVFILE="environment.yml"
while [[ $# -gt 0 ]]; do case "$1" in
  --name) NAME="$2"; shift 2;; --prefix) PREFIX="$2"; shift 2;; --usearch) USEARCH_SRC="$2"; shift 2;;
  --no-chimera-refs) CHIM_REFS=0; shift;;
  --no-diversity-db) DIV_DB=0; shift;;
  --no-truth-db) TRUTH_DB=0; shift;;
  --locked) ENVFILE="environment.lock.yml"; shift;;
  -h|--help) sed -n '2,12p' "$0" | sed 's/^# \{0,1\}//'; exit 0;;
  *) echo "unknown option: $1" >&2; exit 2;; esac; done

# ---- 1. package manager (first one that actually runs) ----
CONDA=""
for c in micromamba mamba conda "$HOME/miniforge3/bin/conda" "$HOME/miniconda3/bin/conda" "$HOME/anaconda3/bin/conda"; do
  if command -v "$c" >/dev/null 2>&1 && "$c" --version >/dev/null 2>&1; then CONDA="$c"; break; fi
done
if [[ -z "$CONDA" ]]; then
  cat >&2 <<EOF
ERROR: no working conda / mamba / micromamba found.
Install Miniforge (recommended) and re-run this script:
  curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-\$(uname)-\$(uname -m).sh
  bash Miniforge3-\$(uname)-\$(uname -m).sh
EOF
  exit 1
fi
echo "[1/3] using $CONDA ($("$CONDA" --version 2>&1 | head -1))"
# conda's classic solver can take hours on this environment: use libmamba when it is installed
if [[ "$(basename "$CONDA")" == conda && -z "${CONDA_SOLVER:-}" ]] && "$CONDA" list -n base conda-libmamba-solver 2>/dev/null | grep -q '^conda-libmamba-solver'; then
  export CONDA_SOLVER=libmamba; echo "      solver: libmamba"
fi

if [[ -n "$PREFIX" ]]; then TARGET=(-p "$PREFIX"); else TARGET=(-n "$NAME"); fi
if "$CONDA" run "${TARGET[@]}" true >/dev/null 2>&1; then
  echo "      environment exists, updating"
  "$CONDA" env update "${TARGET[@]}" -f "$HERE/$ENVFILE" --prune
else
  "$CONDA" env create "${TARGET[@]}" -f "$HERE/$ENVFILE"
fi
ENV_PREFIX="$("$CONDA" run "${TARGET[@]}" bash -c 'echo $CONDA_PREFIX')"
[[ -d "$ENV_PREFIX/bin" ]] || { echo "ERROR: could not locate the environment prefix" >&2; exit 1; }
echo "      environment: $ENV_PREFIX"

# ---- 2. usearch ----
DEST="$ENV_PREFIX/bin/usearch"
if [[ -n "$USEARCH_SRC" ]]; then
  echo "[2/3] linking existing usearch: $USEARCH_SRC"
  ln -sf "$(cd "$(dirname "$USEARCH_SRC")" && pwd)/$(basename "$USEARCH_SRC")" "$DEST"
else
  OS="$(uname -s)"; ARCH="$(uname -m)"
  OLD="https://raw.githubusercontent.com/rcedgar/usearch_old_binaries/main/bin"
  NEW="https://github.com/rcedgar/usearch12/releases/download/v12.0-beta1"
  case "$OS/$ARCH" in
    Linux/x86_64)              URL="$OLD/usearch11.0.667_i86linux64" ;;
    Darwin/x86_64)             URL="$OLD/usearch11.0.667_i86osx64" ;;
    Darwin/arm64)              URL="$NEW/usearch_osx_m_12.0-beta" ;;
    Linux/aarch64|Linux/arm64) URL="$NEW/usearch_linux_arch64_12.0-beta" ;;
    *) echo "ERROR: no usearch build known for $OS/$ARCH; download one from https://drive5.com/usearch/download.html and re-run with --usearch <path>" >&2; exit 1 ;;
  esac
  echo "[2/3] downloading usearch (public domain) for $OS/$ARCH"
  echo "      $URL"
  curl -fL --retry 3 -o "$DEST.tmp" "$URL"; mv "$DEST.tmp" "$DEST"; chmod +x "$DEST"
fi
"$DEST" --version >/dev/null 2>&1 || { echo "ERROR: usearch does not run: $DEST" >&2; exit 1; }
echo "      $("$DEST" --version 2>&1 | head -1)"

# ---- 2a. mothur 1.48.0 (paper version) ----
# Official release, not conda: bioconda's mothur 1.48.0 pins vsearch 2.15.2, and mothur 1.48.5 breaks
# chimera.uchime with reference=. Unpacked in <env>/opt so its bundled vsearch does not shadow conda's vsearch.
MOPT="$ENV_PREFIX/opt/mothur-1.48.0"
if [[ ! -x "$MOPT/mothur" ]]; then
  REL="https://github.com/mothur/mothur/releases/download/v1.48.0"
  case "$(uname -s)/$(uname -m)" in
    Linux/x86_64)  BUILDS=(Ubuntu_20 linux_8_noReadline) ;;   # Ubuntu_20 = the paper's binary; fallback has no readline dependency
    Darwin/x86_64) BUILDS=(OSX-10.14) ;;
    *) echo "ERROR: no mothur 1.48.0 build for $(uname -s)/$(uname -m); install mothur yourself and pass --mothur to dada2_preprocess.sh" >&2; exit 1 ;;
  esac
  for b in "${BUILDS[@]}"; do
    echo "[2a] downloading mothur 1.48.0 ($b)"
    rm -rf "$MOPT.tmp"; mkdir -p "$MOPT.tmp"
    curl -fL --retry 3 -o "$MOPT.tmp/m.zip" "$REL/Mothur.$b.zip" && unzip -q "$MOPT.tmp/m.zip" -d "$MOPT.tmp" || continue
    if "$MOPT.tmp/mothur/mothur" --version >/dev/null 2>&1; then rm -rf "$MOPT"; mv "$MOPT.tmp/mothur" "$MOPT"; rm -rf "$MOPT.tmp"; break; fi
    echo "      $b build does not run here, trying next"
  done
  [[ -x "$MOPT/mothur" ]] || { echo "ERROR: mothur 1.48.0 could not be installed" >&2; exit 1; }
fi
ln -sf "$MOPT/mothur" "$ENV_PREFIX/bin/mothur"; ln -sf "$MOPT/uchime" "$ENV_PREFIX/bin/uchime"   # mothur finds uchime on PATH
# the benchmark's binary = official Mothur.Ubuntu_20.zip of v1.48.0 (md5 below); other builds are the same release
MOTHUR_BENCH_MD5=045ac0d74b09c84b17bfb4dc67f55428
if command -v md5sum >/dev/null && [[ "$(md5sum < "$MOPT/mothur" | cut -c1-32)" == "$MOTHUR_BENCH_MD5" ]]; then
  echo "      mothur 1.48.0: identical to the benchmark's binary (md5 $MOTHUR_BENCH_MD5)"
else
  echo "      NOTE: mothur 1.48.0 installed from another official build (the benchmark's Ubuntu_20 build does not run here)"
fi
echo "      $("$ENV_PREFIX/bin/mothur" --version 2>&1 | grep -m1 -i 'version')"

# ---- 2a'. vsearch 2.17.1: the benchmark's binary (third_party/vsearch-2.17.1); public builds call slightly more
# VSEARCH_ref chimeras. Replaces conda's vsearch in the environment; other systems keep conda's vsearch.
VB="$HERE/third_party/vsearch-2.17.1/vsearch"
if [[ "$(uname -s)/$(uname -m)" == Linux/x86_64 ]] && "$VB" --version >/dev/null 2>&1; then
  ln -sf "$VB" "$ENV_PREFIX/bin/vsearch"
  echo "      $("$ENV_PREFIX/bin/vsearch" --version 2>&1 | head -1 | cut -d, -f1) (the benchmark's binary)"
else
  echo "      NOTE: the benchmark's vsearch 2.17.1 binary does not run here; using conda's $("$ENV_PREFIX/bin/vsearch" --version 2>&1 | head -1 | cut -d_ -f1)."
  echo "            VSEARCH_ref can call a few more chimeras than the paper (README, Known issues)."
fi


# ---- 2b. chimera layer references ----
if [[ $CHIM_REFS == 1 ]]; then
  REFS="$HERE/refs"; mkdir -p "$REFS"
  if [[ ! -s "$REFS/silva.gold.align" ]]; then
    echo "[2b] downloading SILVA gold (mothur silva.gold.bacteria.zip)"
    curl -fL --retry 3 -o "$REFS/silva.gold.bacteria.zip" https://mothur.s3.us-east-2.amazonaws.com/wiki/silva.gold.bacteria.zip
    unzip -o -q "$REFS/silva.gold.bacteria.zip" -d "$REFS" && rm -f "$REFS/silva.gold.bacteria.zip"
  fi
  # unaligned reference = the alignment with gaps (- and .) removed, IUPAC codes kept (same file as the paper)
  [[ -s "$REFS/silva.gold.degapped.fasta" ]] || awk '/^>/{if (s != "") print s; print; s = ""; next}
      {gsub(/[-.]/, ""); s = s $0} END{print s}' "$REFS/silva.gold.align" > "$REFS/silva.gold.degapped.fasta"
  echo "      SILVA gold: $(grep -c '^>' "$REFS/silva.gold.degapped.fasta") sequences in $REFS"
  if [[ ! -s "$REFS/decipher_rdp/rdp_ref.sqlite" ]]; then   # DECIPHER / CATCh_ref reference of the paper (16S): RDP trainset 19
    echo "[2b] downloading RDP trainset 19 (mothur trainset19_072023.rdp.tgz) and building the DECIPHER reference"
    curl -fL --retry 3 -o "$REFS/trainset19.tgz" https://mothur.s3.us-east-2.amazonaws.com/wiki/trainset19_072023.rdp.tgz
    mkdir -p "$REFS/_rdp" && tar -xzf "$REFS/trainset19.tgz" -C "$REFS/_rdp" && rm -f "$REFS/trainset19.tgz"
    RSCRIPT="$ENV_PREFIX/bin/Rscript" bash "$HERE/lib/build_decipher_db.sh" "$(find "$REFS/_rdp" -name '*.rdp.fasta' | head -1)" \
      "$(find "$REFS/_rdp" -name '*.rdp.tax' | head -1)" "$REFS/decipher_rdp" && rm -rf "$REFS/_rdp"
  fi
  # BLAST+ 2.9.0 + legacy_blast.pl wrappers (formatdb/megablast/blastall) for the original ChimeraSlayer: the
  # benchmark ran it with Ubuntu's ncbi-blast+-legacy 2.9.0; conda's blast-legacy 2.2.26 gives different calls and
  # conda's blast=2.9.0 does not solve with the R stack. Only blastn, makeblastdb and legacy_blast.pl are kept.
  BOPT="$ENV_PREFIX/opt/blast-2.9.0"
  if [[ ! -x "$BOPT/bin/blastn" ]]; then
    case "$(uname -s)/$(uname -m)" in
      Linux/x86_64)  BT=x64-linux ;;
      Darwin/x86_64) BT=x64-macosx ;;
      *) BT="" ;;
    esac
    if [[ -n "$BT" ]]; then
      echo "[2b] downloading NCBI BLAST+ 2.9.0 ($BT) for the original ChimeraSlayer"
      rm -rf "$BOPT.tmp"; mkdir -p "$BOPT.tmp" "$BOPT/bin"
      curl -fL --retry 3 -o "$BOPT.tmp/b.tgz" "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.9.0/ncbi-blast-2.9.0+-$BT.tar.gz"
      tar -xzf "$BOPT.tmp/b.tgz" -C "$BOPT.tmp" ncbi-blast-2.9.0+/bin/{blastn,makeblastdb,legacy_blast.pl}
      mv "$BOPT.tmp/ncbi-blast-2.9.0+/bin/"* "$BOPT/bin/"; rm -rf "$BOPT.tmp"
    else
      echo "      WARNING: no BLAST+ 2.9.0 build for $(uname -s)/$(uname -m); ChimeraSlayer_orig will not run" >&2
    fi
  fi
  if [[ -x "$BOPT/bin/blastn" ]]; then
    mkdir -p "$BOPT/legacy"
    for t in formatdb megablast blastall; do
      printf '#!/bin/sh\n# BLAST+ legacy wrapper (as Debian ncbi-blast+-legacy)\nB="%s"\nexec perl "$B/legacy_blast.pl" %s "$@" --path "$B"\n' \
        "$BOPT/bin" "$t" > "$BOPT/legacy/$t"
      chmod +x "$BOPT/legacy/$t"
    done
    echo "      $("$BOPT/bin/blastn" -version | head -1) + legacy wrappers in $BOPT/legacy"
  fi
  MBU="$HERE/third_party/microbiomeutil-r20110519"
  if [[ ! -d "$MBU/ChimeraSlayer" ]]; then
    echo "[2b] downloading microbiomeutil r20110519 (original ChimeraSlayer, SourceForge)"
    curl -fL --retry 3 -o "$HERE/third_party/mbu.tgz" \
      "https://sourceforge.net/projects/microbiomeutil/files/microbiomeutil-r20110519.tgz/download"
    tar -xzf "$HERE/third_party/mbu.tgz" -C "$HERE/third_party" && rm -f "$HERE/third_party/mbu.tgz"
  fi
  # CPS_to_CPC.pl: accept negative ECO coordinates (column-compressed NAST gives ECO:-1); the original regex skipped those
  # parents and ChimeraPhyloChecker then returned NO for nearly every candidate. Idempotent.
  CPC="$MBU/ChimeraSlayer/ChimeraPhyloChecker/CPS_to_CPC.pl"
  [[ -f "$CPC" ]] && sed -i 's/ECO:\\d+-\\d+, RawLen/ECO:-?\\d+--?\\d+, RawLen/' "$CPC"
  chmod +x "$HERE/third_party/CATCh/mothur" "$HERE/third_party/CATCh/uchime" 2>/dev/null || true
fi

# ---- 2c. diversity layer contaminant databases (needs BLAST+ from step 2b) ----
if [[ $DIV_DB == 1 ]]; then
  if [[ -x "${BOPT:-}/bin/makeblastdb" ]]; then
    echo "[2c] diversity layer: SILVA 138.2 NR99 contaminant databases"
    bash "$HERE/lib/build_silva_db.sh" "$HERE/refs" "$BOPT/bin/makeblastdb"
  else
    echo "      NOTE: diversity databases need BLAST+ (installed with the chimera references); skipped"
  fi
fi

# ---- 2d. truth layer databases ----
if [[ $TRUTH_DB == 1 ]]; then
  echo "[2d] truth layer: SILVA 138.2, RDP 19, GreenGenes2 2024.09, UNITE 10.0, NCBI RefSeq Targeted Loci"
  bash "$HERE/lib/download_truth_db.sh" "$HERE/refs/truth_db" "" "${BOPT:-$ENV_PREFIX/opt/blast-2.9.0}/bin/makeblastdb"
fi

# ---- 3. verify ----
echo "[3/3] checking dependencies"
CORE=(); [[ $CHIM_REFS == 0 ]] && CORE=(--core)   # --no-chimera-refs: chimera layer not installed
"$CONDA" run "${TARGET[@]}" bash "$HERE/check_deps.sh" "${CORE[@]}"

ACT="conda activate ${PREFIX:-$NAME}"
cat <<EOF

Installation complete. To use:
  $ACT
  $HERE/chimerabench --help
  $HERE/tests/run_tests.sh        # optional: full test suite on the bundled fixtures
EOF
