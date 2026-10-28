#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --job-name=zu_spec
#SBATCH --cpus-per-task=10
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/commons/home/cyan/data/7_space_tag_hd/1_sequencing_runs/260329_run/trimmed_fastq/27ac/analysis/celltype_integration/logs/zu_spec_%j.log
set -euo pipefail
export MAMBA_ROOT_PREFIX=/gpfs/commons/home/cyan/miniconda3
export KSPEC=2
MAMBA=/gpfs/commons/home/cyan/.local/bin/micromamba
SC=/gpfs/commons/home/cyan/data/7_space_tag_hd/1_sequencing_runs/260329_run/trimmed_fastq/27ac/analysis/celltype_integration/scripts
CNT=/gpfs/commons/home/cyan/data/7_space_tag_hd/1_sequencing_runs/260329_run/trimmed_fastq/27ac/analysis/celltype_integration/zu_ccre_signature/specific
SPEC=/gpfs/commons/home/cyan/data/2_published/Zu_2023/coarse_cCREs_specific
FRAG=/gpfs/commons/home/cyan/data/7_space_tag_hd/1_sequencing_runs/260329_run/trimmed_fastq/27ac/27ac_all_sc_40um_040um/possorted_genome_bam_deduplicated_fragments_040um.bed.gz
BT=/gpfs/commons/home/cyan/miniconda3/envs/SEACR_env/bin/bedtools
SLOP=250
mkdir -p $CNT/tmp

echo "== 1. build specific cCRE sets (K=$KSPEC) =="
$MAMBA run -n sctm python $SC/zu_specific_ccre.py
cp $SPEC/coarse_classes.txt $CNT/coarse_classes.txt

echo "== 2. bedtools count per class (specific sets) =="
count_one(){
  local cl=$1
  awk -v s=$SLOP "BEGIN{OFS=\"\t\"}{a=\$2-s; if(a<0)a=0; print \$1,a,\$3+s}" "$SPEC/${cl}_cCRE.bed" | sort -k1,1 -k2,2n > "$CNT/tmp/${cl}_slop.bed"
  zcat "$FRAG" | $BT intersect -u -a stdin -b "$CNT/tmp/${cl}_slop.bed" | awk "{c[\$4]+=\$5} END{for(b in c) print b\"\t\"c[b]}" > "$CNT/counts_${cl}.tsv"
  echo "  done $cl: $(wc -l < $CNT/counts_${cl}.tsv) bins"
}
while read cl n; do count_one "$cl" & done < "$SPEC/coarse_classes.txt"
wait

echo "== 3. R plot (double-standardization) =="
$MAMBA run -n space_tag_analysis4 Rscript $SC/plot_zu_specific.R
echo "ALL DONE"
