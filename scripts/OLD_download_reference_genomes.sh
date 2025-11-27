#!/usr/bin/env bash
set -euo pipefail

###############################
# Required arguments
###############################

REF_TAX="$1"
REF_ASSEMBLY_LEVEL="$2"
REFERENCE_ONLY="$3"
MIN_REF_GENOMES="$4"
MAX_REF_GENOMES="$5"
DOWNLOAD_REF_GENOMES="$6"

DOWNLOAD_SPECIFIC_REFS="$7"
NUM_REFS="$8"
ACC_REFS_STR="$9"

REF_GENOMES_DIR="${10}"
ALL_GENOMES_DIR="${11}"
LOG_DIR="${12}"

mkdir -p "$REF_GENOMES_DIR" "$LOG_DIR" "$ALL_GENOMES_DIR"

########################################
# 1) Download by taxon (if enabled)
########################################

if [[ "$DOWNLOAD_REF_GENOMES" == "YES" && -n "$REF_TAX" ]]; then

  if [[ "$REFERENCE_ONLY" == "YES" ]]; then
    NUM_REF_GENOMES=$(
      datasets summary genome taxon "$REF_TAX" \
        --assembly-level "$REF_ASSEMBLY_LEVEL" \
        --reference \
        --as-json-lines \
      | jq -r '[.accession, .organism.organismName] | @tsv' \
      | wc -l \
      | xargs
    )
  else
    NUM_REF_GENOMES=$(
      datasets summary genome taxon "$REF_TAX" \
        --assembly-level "$REF_ASSEMBLY_LEVEL" \
        --as-json-lines \
      | jq -r '[.accession, .organism.organismName] | @tsv' \
      | wc -l \
      | xargs
    )
  fi

  echo "Found $NUM_REF_GENOMES genomes for taxon $REF_TAX"

  if (( NUM_REF_GENOMES < MIN_REF_GENOMES || NUM_REF_GENOMES > MAX_REF_GENOMES )); then
    echo "ERROR: Number of genomes ($NUM_REF_GENOMES) is outside allowed range ($MIN_REF_GENOMES to $MAX_REF_GENOMES)." >&2
    exit 1
  fi

  if [[ "$REFERENCE_ONLY" == "YES" ]]; then
    datasets download genome taxon "$REF_TAX" \
      --assembly-level "$REF_ASSEMBLY_LEVEL" \
      --reference \
      --assembly-source refseq \
      --include genome \
      --filename "$REF_GENOMES_DIR/${REF_TAX}_reference_genomes.zip"
  else
    datasets download genome taxon "$REF_TAX" \
      --assembly-level "$REF_ASSEMBLY_LEVEL" \
      --assembly-source refseq \
      --include genome \
      --filename "$REF_GENOMES_DIR/${REF_TAX}_reference_genomes.zip"
  fi

  unzip -o "$REF_GENOMES_DIR/${REF_TAX}_reference_genomes.zip" \
    -d "$REF_GENOMES_DIR/${REF_TAX}_reference_genomes"

  mv "$REF_GENOMES_DIR/${REF_TAX}_reference_genomes/ncbi_dataset/data/"*/*.fna \
     "$REF_GENOMES_DIR/"

  rm "$REF_GENOMES_DIR/${REF_TAX}_reference_genomes.zip"
  rm -r "$REF_GENOMES_DIR/${REF_TAX}_reference_genomes"

fi


########################################
# 2) Download specific reference genomes
########################################

if [[ "$DOWNLOAD_SPECIFIC_REFS" == "YES" ]]; then

  if (( NUM_REFS > 0 )); then
    for item in $ACC_REFS_STR; do
      [[ -z "$item" ]] && continue
      echo "Downloading specific reference genome: $item"

      datasets download genome accession "$item" \
        --include genome \
        --filename "$REF_GENOMES_DIR/$item.zip"

      unzip -o "$REF_GENOMES_DIR/$item.zip" \
        -d "$REF_GENOMES_DIR/${item}_dir"

      mv "$REF_GENOMES_DIR/${item}_dir/ncbi_dataset/data/"*/*.fna \
         "$REF_GENOMES_DIR/$item.fna"

    done
  fi

fi


# Rename all the files because they have big ugly names
for f in "${REF_GENOMES_DIR}"/*.fna; do
  base=$(basename "$f")
  dir=$(dirname "$f")

  new=$(echo "$base" | sed -E '
    s/^(ERR[0-9]+).*/\1.fasta/;
    s/^((GC[AF]_[0-9]+\.[0-9]+)).*/\1.fasta/
  ')

  if [[ "$base" != "$new" ]]; then
    mv -v "$f" "$dir/$new"
  fi
done

# Move all .fna files to ALL_GENOMES_DIR
cp "$REF_GENOMES_DIR"/*.fasta "$ALL_GENOMES_DIR/"/ 2>/dev/null || true

# ########################################
# # 3) Create summary list
# ########################################

OUTFILE="$LOG_DIR/ref_genome_list.txt"
echo "genome_accession description" > "$OUTFILE"

shopt -s nullglob
for f in "$REF_GENOMES_DIR"/*.fasta; do
  [ -f "$f" ] || continue
  genome_acc=$(basename "$f" | cut -d_ -f1,2)
  header=$(grep -m1 '^>' "$f" | sed 's/^>//; s/;.*$//')
  description=$(printf '%s\n' "$header" | cut -d' ' -f2-)
  printf '%s %s\n' "$genome_acc" "$description" >> "$OUTFILE"
done

