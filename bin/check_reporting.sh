#!/usr/bin/env bash
# Lightweight functional check; no sequencing analysis or job submission.
set -euo pipefail
FLOW_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TEST_DIR=$(mktemp -d "${TMPDIR:-/tmp}/amrevo-reporting-check.XXXXXX")
echo "Reporting check output: $TEST_DIR"
command -v Rscript
command -v python3
python3 -c 'import csv, json, pathlib; print("PYTHON_STDLIB_OK")'
Rscript --vanilla "$FLOW_ROOT/bin/plot_cohort.R" \
  --project "$FLOW_ROOT" --status "$FLOW_ROOT/samples/reporting_status.example.tsv" \
  --output-dir "$TEST_DIR/plots" --session-output "$TEST_DIR/r_sessionInfo.txt"
printf '(SYNTHETIC_A:0.01,(SYNTHETIC_B:0.02,SYNTHETIC_C:0.01):0.01);\n' > "$TEST_DIR/tree.nwk"
Rscript --vanilla "$FLOW_ROOT/bin/plot_tree.R" \
  --project "$FLOW_ROOT" --tree "$TEST_DIR/tree.nwk" \
  --title 'Synthetic reporting check' --output "$TEST_DIR/tree.png" \
  --session-output "$TEST_DIR/tree_sessionInfo.txt"

if [[ ${1:-} != --skip-multiqc ]]; then
  command -v apptainer
  MULTIQC_IMAGE=${AMREVO_MULTIQC_IMAGE:-/shares/amr.imm.uzh/bioinfo/singularity/sandbox/multiqc_1.33}
  mkdir -p "$TEST_DIR/fastqc/SYNTHETIC_fastqc"
  printf '##FastQC\t0.11.9\n>>Basic Statistics\tpass\n#Measure\tValue\nFilename\tSYNTHETIC.fastq.gz\nFile type\tConventional base calls\nEncoding\tSanger / Illumina 1.9\nTotal Sequences\t100\nSequences flagged as poor quality\t0\nSequence length\t150\n%%GC\t50\n>>END_MODULE\n' \
    > "$TEST_DIR/fastqc/SYNTHETIC_fastqc/fastqc_data.txt"
  apptainer exec --bind "$TEST_DIR:$TEST_DIR" "$MULTIQC_IMAGE" \
    multiqc "$TEST_DIR/fastqc" --module fastqc --force --outdir "$TEST_DIR/multiqc"
  test -s "$TEST_DIR/multiqc/multiqc_report.html"
  find "$TEST_DIR/multiqc" -mindepth 1 -maxdepth 1 -type d -name '*_data' \
    -print -quit | grep -q .
fi
echo REPORTING_PREFLIGHT_OK
