#!/usr/bin/env bash
set -euo pipefail

###############################
# Required arguments
###############################
DOWNLOAD_SPECIFIC_REFS="$1"
NUM_REFS="$2"
ACC_REFS_STR="$3"
REF_GENOMES_DIR="${4}"
ALL_GENOMES_DIR="${5}"
LOG_DIR="${6}"

mkdir -p "$REF_GENOMES_DIR"

echo "DOWNLOADING REFERENCE GENOMES SCRIPT RUNNING"

########################################
# Download specific reference genomes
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
         "$REF_GENOMES_DIR/$item.fasta"

      rm -rf "$REF_GENOMES_DIR/$item.zip" "$REF_GENOMES_DIR/${item}_dir"

    done
  fi

fi


# Rename all the files because they have big ugly names
for f in "${REF_GENOMES_DIR}"/*.fasta; do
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
# # 3) Create summary list (no matter what so snakemake stays happy)
# ########################################

OUTFILE="$LOG_DIR/specific_ref_genome_list.txt"
echo "genome_accession description" > "$OUTFILE"

shopt -s nullglob
for f in "$REF_GENOMES_DIR"/*.fasta; do
  [ -f "$f" ] || continue
  genome_acc=$(basename "$f" | cut -d_ -f1,2)
  header=$(grep -m1 '^>' "$f" | sed 's/^>//; s/;.*$//')
  description=$(printf '%s\n' "$header" | cut -d' ' -f2-)
  printf '%s %s\n' "$genome_acc" "$description" >> "$OUTFILE"
done

