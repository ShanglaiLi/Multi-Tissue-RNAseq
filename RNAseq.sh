#!/bin/bash
#下载文件
#####序列比对#####
cat tissue.txt|while read id;do 
gtf=GCF_016772045.1_ARS-UI_Ramb_v2.0_genomic.gtf
hisat_index=ovis_aries_v2
hisat2 -p 2 -x ${hisat_index}  -1 ./fastq_output/${id}_1.clean.fq.gz -2 ./fastq_output/${id}_2.clean.fq.gz| samtools sort -@ 2 -o ./hista/${id}.bam 
done
wait # 等待所有后台任务完成
##stringtie定量分析
gtf=~/index/ovis_aries/GCF_016772045.1_ARS-UI_Ramb_v2.0_genomic.gff
cat tissue.txt | while read id
do
stringtie -p 6 -e -G $gtf  -o ./stringtie/${id}.gtf  -A ./stringtie/${id}_gene_abundances.tsv  ./hista/${id}.bam
done
wait # 等待所有后台任务完成
