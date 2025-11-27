#!/usr/bin/env bash
set -euo pipefail
set -x  # echo commands for debugging

# Positional args from Snakemake
DOWNLOAD_SRA="$1"         
ACC="$2"
GENOME_ASSEMBLY_BASE="$3"
LOG_DIR="$4"
SRA_DIR="$5"
THREADS="$6"
ALL_GENOMES_DIR="$7"
FINAL_ASSEMBLY="$8"

mkdir -p "$SRA_DIR"
mkdir -p "$LOG_DIR"



###############################################################################
# 1) Optional SRA download step
############################################################################---
if [[ "$DOWNLOAD_SRA" == "YES" ]]; then
  echo "[INFO] DOWNLOAD_SRA=YES – will download SRA for $ACC if needed."

  if compgen -G "$SRA_DIR/${ACC}_*.fastq.gz" > /dev/null; then
    echo "[INFO] FASTQs already exist for $ACC – skipping download."
  else
    echo "[INFO] Downloading SRA for $ACC"

    prefetch "$ACC" --output-directory "$SRA_DIR"

    fasterq-dump "$SRA_DIR/$ACC/$ACC.sra" \
      --split-files \
      --outdir "$SRA_DIR"

    gzip -f "$SRA_DIR/${ACC}"_*.fastq
    rm -rf "$SRA_DIR/$ACC"
    rm -f "$SRA_DIR/$ACC.sra"
  fi
else
  echo "[INFO] DOWNLOAD_SRA=NO – assuming FASTQs already exist for $ACC in $SRA_DIR."
fi

###############################################################################
# 2) Assembly pipeline 
###############################################################################

mkdir -p \
  "$GENOME_ASSEMBLY_BASE/qc_raw" \
  "$GENOME_ASSEMBLY_BASE/qc_trimmed" \
  "$GENOME_ASSEMBLY_BASE/trimmed" \
  "$GENOME_ASSEMBLY_BASE/polishing/stats" \
  "$GENOME_ASSEMBLY_BASE/polishing/pilon1" \
  "$GENOME_ASSEMBLY_BASE/logs" \
  "$GENOME_ASSEMBLY_BASE/spades/genomes" \
  "$GENOME_ASSEMBLY_BASE/align"

echo "=============================="
echo "Processing $ACC..."
echo "=============================="

RAW_R1="$SRA_DIR/${ACC}_1.fastq.gz"
RAW_R2="$SRA_DIR/${ACC}_2.fastq.gz"

# Check that FASTQs exist
if [[ ! -f "$RAW_R1" || ! -f "$RAW_R2" ]]; then
  echo "[ERROR] FASTQ files not found: $RAW_R1 or $RAW_R2" >&2
  exit 1
fi

TRIM_R1="$GENOME_ASSEMBLY_BASE/trimmed/${ACC}_R1.trimmed.fastq.gz"
TRIM_R2="$GENOME_ASSEMBLY_BASE/trimmed/${ACC}_R2.trimmed.fastq.gz"

SPADES_DIR="$GENOME_ASSEMBLY_BASE/spades/genomes/$ACC"
SPADES_CONTIGS="$GENOME_ASSEMBLY_BASE/spades/genomes/${ACC}_contigs.fasta"
POLISH_DIR="$GENOME_ASSEMBLY_BASE/polishing"
POLISH_DIR_STATS="$GENOME_ASSEMBLY_BASE/polishing/stats"
PILON_DIR="$POLISH_DIR/pilon1"
BAM="$POLISH_DIR/${ACC}.bam"

# Skip if final assembly already exists (guard for manual runs / re-runs)
if [[ -f "$FINAL_ASSEMBLY" ]]; then
  echo "Final assembly already exists for $ACC: $FINAL_ASSEMBLY"
  exit 0
fi

# --------- QC RAW ---------
fastqc "$RAW_R1" "$RAW_R2" \
  --outdir "$GENOME_ASSEMBLY_BASE/qc_raw" \
  --threads 4

# --------- TRIMMING ---------
fastp \
  -i "$RAW_R1" \
  -I "$RAW_R2" \
  -o "$TRIM_R1" \
  -O "$TRIM_R2" \
  --detect_adapter_for_pe \
  --cut_front \
  --cut_tail \
  --cut_window_size 4 \
  --cut_mean_quality 20 \
  --length_required 50 \
  --thread 8 \
  --html "$GENOME_ASSEMBLY_BASE/qc_trimmed/${ACC}_fastp.html" \
  --json "$GENOME_ASSEMBLY_BASE/qc_trimmed/${ACC}_fastp.json" \
  > "$LOG_DIR/${ACC}_fastp.log" 2>&1

fastqc "$TRIM_R1" "$TRIM_R2" \
  --outdir "$GENOME_ASSEMBLY_BASE/qc_trimmed" \
  --threads 4

# --------- SPADES ASSEMBLY ---------
mkdir -p "$SPADES_DIR"

spades.py \
  -1 "$TRIM_R1" \
  -2 "$TRIM_R2" \
  -o "$SPADES_DIR" \
  -k 21,33,55,77,99,127 \
  --careful \
  -t "$THREADS" \
  -m 24

mv "$SPADES_DIR/contigs.fasta" "$SPADES_CONTIGS"
mv "$SPADES_DIR/spades.log" "$LOG_DIR/${ACC}_spades.log"
rm -rf "$SPADES_DIR"

# --------- READ MAPPING ---------
bwa index "$SPADES_CONTIGS"

bwa mem -t "$THREADS" \
  "$SPADES_CONTIGS" \
  "$TRIM_R1" \
  "$TRIM_R2" \
  | samtools sort -o "$BAM"

samtools index "$BAM"

samtools flagstat "$BAM" > "$POLISH_DIR_STATS/${ACC}_flagstat.txt"

samtools depth "$BAM" \
  | awk '{sum+=$3; n++} END {print "Mean coverage:", sum/n}' \
  > "$POLISH_DIR_STATS/${ACC}_mean_coverage.txt"

samtools depth "$BAM" \
  | awk '{cov[$1]+=$3; len[$1]++} END{for (c in cov) print c, cov[c]/len[c]}' \
  | sort -k2,2n > "$POLISH_DIR_STATS/${ACC}_contig_coverage.txt"

# --------- PILON POLISHING ---------
pilon \
  --genome "$SPADES_CONTIGS" \
  --frags "$BAM" \
  --output "${ACC}_pilon1" \
  --outdir "$PILON_DIR" \
  --threads 8 \
  --fix all

# --------- ASSEMBLY STATS ---------
MASTER="$LOG_DIR/all_samples_spades_pilon_assembly_stats.tsv"

# If the master file doesn't exist yet, write header + rows
if [[ ! -f "$MASTER" ]]; then
  seqkit stats -T --all \
    "$SPADES_CONTIGS" \
    "$PILON_DIR/${ACC}_pilon1.fasta" \
  | awk -v acc="$ACC" '
      BEGIN { OFS = "\t" }
      NR==1 { print "ACC", $0; next }   # header row
      NR>1 { print acc, $0 }            # data rows
    ' > "$MASTER"

# If it does exist, append just the data rows (skip header)
else
  seqkit stats -T --all \
    "$SPADES_CONTIGS" \
    "$PILON_DIR/${ACC}_pilon1.fasta" \
  | awk -v acc="$ACC" '
      NR>1 { print acc, $0 }
    ' >> "$MASTER"
fi

echo "==> Finished $ACC"

# Clean temporary bam + index
rm -f "$POLISH_DIR"/*.bam*
rm -f "$SPADES_CONTIGS".*

# Copy finished genome to final assemblies dir
cp "$PILON_DIR/${ACC}_pilon1.fasta" "$FINAL_ASSEMBLY"