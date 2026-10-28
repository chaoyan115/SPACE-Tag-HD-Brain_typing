# Copy to config/paths.sh and edit. Every step sources this file (CONFIG=/abs/path/config/paths.sh).

# --- where results go -------------------------------------------------------------------------
export OUT=/path/to/output                      # tables/, objects/, fragments/, figures/, inputs/, logs/

# --- environment (built from environment.yml) ------------------------------------------------
export MAMBA=micromamba                          # micromamba (or conda) executable
export ENV_PREFIX=                               # path of the env if created with -p; empty = use ENV_NAME
export ENV_NAME=spacetag_hd_typing

# --- SLURM --------------------------------------------------------------------------------------
export PARTITION=cpu

# --- external references (not shipped; see README "Reference data") ---------------------------
export GTF=/path/to/refdata-gex-mm10-2020-A/genes/genes.gtf        # 10x Genomics mm10-2020-A reference
export ATLAS_DIR=/path/to/allen_mouse_25um_v1.2                   # BrainGlobe Allen mouse atlas, 25 um
export MERFISH_SLIM=$OUT/references/merfish_638850_ccf_slim.csv.gz # made by 00_references/download_merfish.py

# --- shipped references (data/ in this repository) ------------------------------------------
export PT_SIG=$REPO/data/references/pairedtag_signatures_5kb
export ZU_SPEC=$REPO/data/references/zu_ccre_specific
export ABC_GENES=$REPO/data/references/abc_class_genes

# --- sections -----------------------------------------------------------------------------------
# FRAG2   : 2-um fragment file from the SPACE-Tag-HD pipeline
#           (possorted_genome_bam_deduplicated_fragments2.bed.gz: chrom, start, end, 2-um barcode, count)
# SR_OUTS : Space Ranger outs/ of the run with nucleus segmentation (barcode_mappings.parquet,
#           segmented_outputs/, spatial/tissue_hires_image.png)
# ORIENT  : how the ABBA registration image relates to the Space Ranger image (flipud | rot180)
# REG_SCALEF : hires scale factor used when the registration image was made
export SAMPLES="2601 260816"
export FRAG2_2601=/path/to/2601/possorted_genome_bam_deduplicated_fragments2.bed.gz
export SR_OUTS_2601=/path/to/2601/outs
export ORIENT_2601=flipud
export REG_SCALEF_2601=0.2193
export FRAG2_260816=/path/to/260816/possorted_genome_bam_deduplicated_fragments2.bed.gz
export SR_OUTS_260816=/path/to/260816/outs
export ORIENT_260816=rot180
export REG_SCALEF_260816=0.2170139
