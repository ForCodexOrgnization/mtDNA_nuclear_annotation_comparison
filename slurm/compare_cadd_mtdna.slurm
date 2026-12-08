#!/bin/bash
#SBATCH --job-name=cadd_mt_compare
#SBATCH --output=cadd_mt_compare_%j.out
#SBATCH --error=cadd_mt_compare_%j.err
#SBATCH --time=12:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1

set -euo pipefail
REPO="${REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
BASE="${BASE:-$REPO/data}"
cd "$REPO"
# Load the validated Bouchet environment. Set AUTO_LOAD_ENV=0 to use an existing environment.
if [[ "${AUTO_LOAD_ENV:-1}" == 1 ]]; then
  module load miniconda/26.9.4
  # Conda activation scripts may reference unset variables.
  set +u
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate "${CADD_CONDA_ENV:-$HOME/project_pi_njl27/shared/mt_calling_inputs/required_software/hail-conda}"
  set -u
  module load HTSlib/1.21-GCC-13.3.0
fi
CADD="${CADD:-$BASE/whole_genome_SNVs_inclAnno.tsv.gz}"
MT="${MT:-$BASE/mtDNA_snv_annotations.tsv}"
APP="${APP:-$BASE/mtDNA_snv_annotation_applicability.tsv}"
OUT="${OUT:-$REPO/results/${SLURM_JOB_ID:-local}}"
mkdir -p "$OUT"
command -v tabix >/dev/null || { echo 'tabix is not available; activate environment first' >&2; exit 1; }
python -c 'import pandas,numpy,scipy,matplotlib'
[[ -s "$CADD" && -s "$MT" && -s "$APP" ]] || { echo 'Missing input file(s)' >&2; exit 1; }
[[ -s "$CADD.tbi" || -s "$CADD.csi" ]] || { echo 'Missing CADD tabix index' >&2; exit 1; }
echo "Start: $(date) on $(hostname)"
python -u "$REPO/scripts/compare_cadd_mtdna.py" \
  --mt "$MT" \
  --applicability "$APP" \
  --cadd "$CADD" \
  --mode "${MODE:-windows}" \
  --chroms "${CHROMS:-1,3,5}" \
  --windows "${WINDOWS:-2000}" \
  --window-bp "${WINDOW_BP:-1000}" \
  --seed "${SEED:-42}" \
  --outdir "$OUT"
echo "Finished: $(date); results: $OUT"
