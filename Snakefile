import datetime
import sys
import os
import pandas as pd
import json

#Run: snakemake --use-conda --configfile config/project_001.yaml --cores 10 -j 1
# ---------------------------
# Config + globals
# ---------------------------

# Function for ensuring a variable is a list (gathering from config)
def ensure_list(x):
    if x is None:
        return []
    return x if isinstance(x, list) else [x]

PROJECT_NAME = config["project"]["name"]

# Toggles - these tell you which parts of the workflow to run. 
DOWNLOAD_REF_GENOMES    = config["reference_genomes"]["download_ref_genomes"]
DOWNLOAD_SRA            = config["SRA_download"]["download_sra"]
RUN_ANVIO               = config["anvio_parameters"]["run_anvio"]
RUN_PROKKA_ROARY_RAXML  = config["prokka_roary_raxml_parameters"]["run_prokka_roary_raxml_pipeline"]

# Specific ref genomes
REF_GENOMES = ensure_list(config["reference_genomes"].get("accession_list"))
NUM_REFS       = len(REF_GENOMES)
ACC_REFS_STR  = " ".join(REF_GENOMES)    

# SRA
SRA_SAMPLES = ensure_list(config["SRA_download"].get("accession_list"))
SRA_SAMPLES_STR = " ".join(SRA_SAMPLES)

# Directories and specific files - setting these here so I can reference them multiple times
BASE_DIR             = f"outputs/{PROJECT_NAME}"
REF_GENOMES_DIR      = f"{BASE_DIR}/reference_genomes"
LOG_DIR              = f"{BASE_DIR}/logs"
SRA_DIR              = f"{BASE_DIR}/sra_downloads"
GENOME_ASSEMBLY_BASE = f"{BASE_DIR}/genome_assembly"
ALL_GENOMES_DIR      = f"{BASE_DIR}/all_genomes"
ANVIO_WORKING_DIR    = f"{BASE_DIR}/anvio"
ANVIO_TREE_DIR       = f"{ANVIO_WORKING_DIR}/tree"
PROKKA_DIR     = f"{BASE_DIR}/prokka"
ROARY_PANGENOME_DIR  = f"{BASE_DIR}/roary"
RAXML_TREE_DIR       = f"{BASE_DIR}/raxml_trees"
RAXML_FINAL_TREE     = f"{RAXML_TREE_DIR}/core_genes_raxml.nwk"

os.makedirs(LOG_DIR, exist_ok=True)
os.makedirs(ALL_GENOMES_DIR, exist_ok=True)

# IDs as they appear in filenames (with .1, .2, etc)
ALL_GENOMES = REF_GENOMES + SRA_SAMPLES 
GFF_FILES = expand(f"{PROKKA_DIR}/{{genome}}.gff", genome=ALL_GENOMES) #Need this so that GFF_FILES is defined before use in the roary_pangenome rule rule

print(ALL_GENOMES)

# ---------------------------
# Global targets (rule all)
# ---------------------------
all_inputs = []

if RUN_PROKKA_ROARY_RAXML == "YES":
    print("Adding Prokka/Roary/RAxML targets to rule all")
    all_inputs.extend(
        expand(f"{PROKKA_DIR}/{{genome}}.gff", genome=ALL_GENOMES)
    )
    all_inputs.append(RAXML_FINAL_TREE)
    
# Only require the tree if we are actually running anvio
if RUN_ANVIO == "YES":
    print("Adding Anvio targets to rule all")
    all_inputs.append(ANVIO_FINAL_TREE)

# Only require ref_genome_list if we’re downloading refs
if DOWNLOAD_REF_GENOMES == "YES":
    print("Adding reference genome targets to rule all")
    all_inputs.extend(
        expand(f"{REF_GENOMES_DIR}/{{ref_genome}}.fasta",
               ref_genome=REF_GENOMES)
    )

# Only require sra_genome_list if we’re doing SRA work
if DOWNLOAD_SRA == "YES":
    print("Adding SRA genome targets to rule all")
    all_inputs.extend(
        expand(f"{ALL_GENOMES_DIR}/{{sra_sample}}.fasta",
            sra_sample=SRA_SAMPLES
        )
    )

rule all:
    input:
        all_inputs

# ---------------------------
# Specific reference genomes
# ---------------------------
rule download_reference_genomes:
    """
    Download reference genomes and place them in ALL_GENOMES_DIR.
    """
    output:
        # All ref genomes end up in ALL_GENOMES_DIR
        ref_fastas = expand(
            f"{REF_GENOMES_DIR}/{{ref_genome}}.fasta",
            ref_genome=REF_GENOMES)
    conda:
        "envs/wgs_spades.yaml"
    log:
        f"{LOG_DIR}/download_reference_genomes.log"
    shell:
        r"""
        scripts/download_reference_genomes.sh \
          "{DOWNLOAD_REF_GENOMES}" \
          "{NUM_REFS}" \
          "{ACC_REFS_STR}" \
          "{REF_GENOMES_DIR}" \
          "{ALL_GENOMES_DIR}" \
          "{LOG_DIR}"
        """

# ---------------------------
# SRA download + assembly
# ---------------------------

rule download_sra_sample_assemble:
    output:
        FINAL = ALL_GENOMES_DIR + "/{sra_sample,([ESD]RR[0-9]+)}.fasta"
    params:
        log_dir = GENOME_ASSEMBLY_BASE + "/logs"
    threads:
        10
    conda:
        "envs/wgs_spades.yaml"
    log:
        GENOME_ASSEMBLY_BASE + "/logs/assemble_{sra_sample}.log"
    shell:
        r"""
        set -euo pipefail
        set -x

        scripts/assemble_samples.sh \
          "{DOWNLOAD_SRA}" \
          "{wildcards.sra_sample}" \
          "{GENOME_ASSEMBLY_BASE}" \
          "{params.log_dir}" \
          "{SRA_DIR}" \
          "{threads}" \
          "{ALL_GENOMES_DIR}" \
          "{output.FINAL}" \
          &> "{log}"
        """

# ---------------------------
# Anvio phylogenomics
# ---------------------------

rule anvio_phylogenomics:
    """
    Run anvio pangenome + phylogenomic tree, assuming ALL_GENOMES_DIR
    has all reference + outgroup + assembled genomes.
    """
    input:
        expand(f"{ALL_GENOMES_DIR}/{{genome}}.fasta", genome=ALL_GENOMES)
    output:
        ANVIO_FINAL_TREE = f"{ANVIO_TREE_DIR}/SCG.nwk"
    params:
        fun_hom = config["anvio_parameters"]["functional_homogeneity_index_threshold"]
    log:
        f"{ANVIO_TREE_DIR}/anvio_phylogenomics.log"
    conda:
        "envs/anvio-8.yaml"
    shell:
        r"""
        set -euo pipefail
        set -x

        scripts/anvio_phylogenomics.sh \
          "{ANVIO_WORKING_DIR}" \
          "{ANVIO_TREE_DIR}" \
          "{ALL_GENOMES_DIR}" \
          "{params.fun_hom}" \
          &> "{log}"
        """

rule prokka_annotate:
    """
    Annotate genomes with Prokka to generate GFFs for Roary.
    """
    input:
        fasta = f"{ALL_GENOMES_DIR}/{{genome}}.fasta"
    output:
        gff = f"{PROKKA_DIR}/{{genome}}.gff"
    params:
        outdir = lambda wc: f"{PROKKA_DIR}/{wc.genome}"
    threads:
        4
    conda:
        "envs/prokka.yaml"
    shell:
        r"""
        if [ "{RUN_PROKKA_ROARY_RAXML}" = "YES" ]; then
          # fix headers
          sed -re 's/(_length)[^=]*$/\1/' "{input.fasta}" > "{input.fasta}.edited"

          prokka \
            --outdir "{params.outdir}" \
            --prefix "{wildcards.genome}" \
            --cpus {threads} \
            "{input.fasta}.edited"

          cp "{params.outdir}/{wildcards.genome}.gff" "{output.gff}"

          rm "{input.fasta}.edited"

        fi
        """


rule roary_pangenome:
    """
    Build pangenome and core-gene alignment with Roary.
    """
    input:
        gffs = GFF_FILES
    output:
        genes = f"{ROARY_PANGENOME_DIR}/gene_presence_absence.csv",
        aln   = f"{ROARY_PANGENOME_DIR}/core_gene_alignment.aln"
    threads:
        8
    conda:
        "envs/roary.yaml"
    shell:
        r"""
        if [ "{RUN_PROKKA_ROARY_RAXML}" = "YES" ]; then
          mkdir -p "{ROARY_PANGENOME_DIR}"

          roary \
            -e -n \
            -p {threads} \
            -f "{ROARY_PANGENOME_DIR}" \
            {input.gffs}
        else
          echo "[INFO] RUN_PROKKA_ROARY_RAXML != YES, skipping roary_pangenome"
          mkdir -p "{ROARY_PANGENOME_DIR}"
          : > "{output.aln}"
          : > "{output.genes}"
        fi
        """

rule raxml_tree_from_roary:
    """
    Build ML tree from Roary core gene alignment using RAxML-NG.
    """
    input:
        aln   = f"{ROARY_PANGENOME_DIR}/core_gene_alignment.aln"
    output:
        nwk = RAXML_FINAL_TREE
    params:
        prefix = f"{RAXML_TREE_DIR}/core_genes"
    threads:
        8
    conda:
        "envs/raxml.yaml"
    shell:
        r"""
        if [ "{RUN_PROKKA_ROARY_RAXML}" = "YES" ]; then
          mkdir -p "{RAXML_TREE_DIR}"

          raxml-ng \
            --msa "{input.aln}" \
            --model GTR+G \
            --threads {threads} \
            --prefix "{params.prefix}" \
            --seed 12345

          cp "{params.prefix}.raxml.bestTree" "{output.nwk}"
        else
          echo "[INFO] RUN_PROKKA_ROARY_RAXML != YES, skipping raxml_tree_from_roary"
          mkdir -p "{RAXML_TREE_DIR}"
          : > "{output.nwk}"
        fi
        """