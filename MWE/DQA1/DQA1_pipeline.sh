#! /bin/bash
# Minimum working example: HLA-DQA1 exon 2, 3 runs of 454 sequencing.
# Run from the root of the repository (the paths of DQA1.ini are relative to it):
#   bash MWE/DQA1/DQA1_pipeline.sh
# Add "-j <n>" to use n parallel jobs.
set -euo pipefail

# Loading (and pre-processing) the 3 runs in the database
for RUN in 1 2 3; do
    madam -v -a load \
        -f "MWE/DQA1/fasta/reads_DQA_run${RUN}.fasta" \
        -m "MWE/DQA1/csv/DQA_run_${RUN}.csv" \
        -r "${RUN}" \
        -c "MWE/DQA1/DQA1.ini" "$@"
done

# Classifying (features, t-SNE, DBSCAN), phasing and exporting the true sequences
madam -v -a classify -c "MWE/DQA1/DQA1.ini" "$@"
