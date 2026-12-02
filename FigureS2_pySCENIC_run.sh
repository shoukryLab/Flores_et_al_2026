#!/usr/bin/env bash
#pySCENIC (v0.12.1): regulon inference on a 25k-cell subsample, AUCell in all cells.
#Run inside the conda environment: conda activate pyscenic

set -euo pipefail

DATA_DIR="$HOME/scenic_data"
TF_LIST="hs_hgnc_tfs.txt"
MOTIF_ANNOT="motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl"
RANKING_DB="hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"
SEED=2026
NUM_WORKERS=4

mkdir -p "$DATA_DIR"
cd "$DATA_DIR"

command -v pyscenic >/dev/null || { echo "pyscenic not found: activate the environment first"; exit 1; }

#1. Reference files (skipped if already downloaded)
[ -f "$TF_LIST" ] || curl -O https://raw.githubusercontent.com/aertslab/pySCENIC/master/resources/hs_hgnc_tfs.txt
[ -f "$MOTIF_ANNOT" ] || curl -O https://resources.aertslab.org/cistarget/motif2tf/$MOTIF_ANNOT
[ -f "$RANKING_DB" ] || curl -O https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/$RANKING_DB

#2. Check the input matrices
ls -lh "$DATA_DIR"
for f in expr_subset25k.csv expr_all.csv; do
  [ -f "$f" ] || { echo "Missing input: $f"; exit 1; }
done
head -c 300 expr_subset25k.csv; echo

#3. Network inference (GRNBoost2)
# DASK_DATAFRAME__QUERY_PLANNING=False works around an arboreto/dask incompatibility
time DASK_DATAFRAME__QUERY_PLANNING=False caffeinate -i pyscenic grn expr_subset25k.csv "$TF_LIST" \
  --method grnboost2 --seed "$SEED" --num_workers "$NUM_WORKERS" -o adj_subset25k.tsv

#4. Candidate regulon generation and regulon prediction
time caffeinate -i pyscenic ctx adj_subset25k.tsv \
  "$RANKING_DB" \
  --annotations_fname "$MOTIF_ANNOT" \
  --expression_mtx_fname expr_subset25k.csv \
  --output reg_subset25k.csv \
  --num_workers "$NUM_WORKERS"

#Regulon activity (AUCell)
time caffeinate -i pyscenic aucell expr_all.csv reg_subset25k.csv \
  --output aucell_all.csv --num_workers "$NUM_WORKERS" --seed "$SEED"
