#!/usr/bin/env bash
set -euo pipefail

# Args from Snakemake
WORKING_DIR="$1"        # e.g. outputs/001/anvio
ANVIO_TREE_DIR="$2"     # e.g. outputs/001/anvio/tree
ALL_GENOMES_DIR="$3"    # e.g. outputs/001/all_genomes
FUN_HOM_INDEX_MAX="$4"  # e.g. 0.95

ANVIO_DB_DIR="${WORKING_DIR}/dbs"
ANVIO_PAN_DIR="${WORKING_DIR}/pangenome"
CLEAN_GENOMES_DIR="${ANVIO_DB_DIR}/genomes"

mkdir -p \
  "${WORKING_DIR}/genomes" \
  "${ANVIO_DB_DIR}" \
  "${ANVIO_PAN_DIR}" \
  "${ANVIO_TREE_DIR}" \
  "${CLEAN_GENOMES_DIR}"


## Have to run this ONCE only as a setup!
#anvi-setup-scg-taxonomy


###############################
# 1) Rename files & list genomes
###############################

shopt -s nullglob

# .fna -> .fasta for consistency
for FILE in "${ALL_GENOMES_DIR}"/*.fna; do
  BASENAME=$(basename "$FILE" .fna)
  mv "$FILE" "${ALL_GENOMES_DIR}/${BASENAME}.fasta"
done

# Make anvi'o-happy filenames (ERR####, GCF_######)
for f in "${ALL_GENOMES_DIR}"/*.fasta; do
  base=$(basename "$f")
  dir=$(dirname "$f")

  new=$(
    echo "$base" | \
      sed -E 's/^(ERR[0-9]+).*/\1.fasta/; s/^(GCF_[0-9]+).*/\1.fasta/'
  )

  if [[ "$base" != "$new" ]]; then
    mv -v "$f" "$dir/$new"
  fi
done

# genomes.txt without extension
ls "${ALL_GENOMES_DIR}"/*.fasta \
  | xargs -n1 basename \
  | sed 's/\.fasta$//' > "${WORKING_DIR}/genomes.txt"

###############################
# 2) Reformat FASTA & build contigs DBs
###############################

while read -r g; do
  echo "Reformatting FASTA for $g ..."
  anvi-script-reformat-fasta \
    "${ALL_GENOMES_DIR}/${g}.fasta" \
    -o "${CLEAN_GENOMES_DIR}/${g}_contigs.fasta" \
    --simplify-names
done < "${WORKING_DIR}/genomes.txt"

# Make contigs databases
for g in $(cat "${WORKING_DIR}/genomes.txt"); do
  echo
  echo "Generating contigs database for $g ..."
  echo
  anvi-gen-contigs-database \
    -f "${CLEAN_GENOMES_DIR}/${g}_contigs.fasta" \
    -o "${ANVIO_DB_DIR}/${g}.db" \
    --num-threads 4 \
    -n "${g}"
done

# Get rid of clean contigs to save space
rm -rf "${CLEAN_GENOMES_DIR}"

###############################
# 3) Annotate DBs (HMMs, tRNAs, SCG taxonomy)
###############################

for g in "${ANVIO_DB_DIR}"/*.db; do
  echo "Annotating ${g} ..."
  anvi-run-hmms -c "${g}" --num-threads 4
  #anvi-run-ncbi-cogs -c "${g}" --num-threads 4
  anvi-scan-trnas -c "${g}" --num-threads 4
  anvi-run-scg-taxonomy -c "${g}" --num-threads 4
  #anvi-run-kegg-kofams -c "${g}" --num-threads 4
done

###############################
# 4) Genomes file + completeness
###############################

anvi-script-gen-genomes-file \
  --input-dir "${ANVIO_DB_DIR}" \
  -o "${WORKING_DIR}/final-genomes.txt"

anvi-estimate-genome-completeness \
  -e "${WORKING_DIR}/final-genomes.txt" \
  > "${WORKING_DIR}/genome_completeness.txt" 2>&1

rm -f "${WORKING_DIR}/genomes.txt"

###############################
# 5) Pangenome
###############################

anvi-gen-genomes-storage \
  -e "${WORKING_DIR}/final-genomes.txt" \
  -o "${ANVIO_PAN_DIR}/GENOMES.db"

anvi-pan-genome \
  -g "${ANVIO_PAN_DIR}/GENOMES.db" \
  --project-name "PANGENOME" \
  --num-threads 4

mv PANGENOME/ "${ANVIO_PAN_DIR}/PANGENOME/"

###############################
# 6) SCG alignment + tree
###############################

N=$(($(wc -l < "${WORKING_DIR}/final-genomes.txt") - 1))
echo "Total number of genomes: ${N}"

FILE_NAME="${ANVIO_TREE_DIR}/SCG"

anvi-get-sequences-for-gene-clusters \
  -g "${ANVIO_PAN_DIR}/GENOMES.db" \
  -p "${ANVIO_PAN_DIR}/PANGENOME/PANGENOME-PAN.db" \
  -o "${FILE_NAME}.fa" \
  --concatenate-gene-clusters \
  --min-num-genomes-gene-cluster-occurs "${N}" \
  --max-num-genes-from-each-genome 1 \
  --max-functional-homogeneity-index "${FUN_HOM_INDEX_MAX}" \
  --align-with mafft

anvi-gen-phylogenomic-tree \
  -f "${FILE_NAME}.fa" \
  -o "${FILE_NAME}.nwk"
