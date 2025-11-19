bsub -P samtool -J samtool -n 8 -R "rusage[mem=64GB]" -eo samtool.err -oo samtool.out bash -c '
for f in *.bam; do
  samtools index "$f"
done
'
# 克隆旧环境为新名称
mamba create --name GSEA --clone gsa

# 删除旧环境
mamba remove --name gsa --all

bsub -P featurecounts -J featurecounts -n 16 -R "rusage[mem=64GB]" -eo featurecounts.err -oo featurecounts.out featureCounts -p -t rRNA -g ID -a /research/groups/ma1grp/home/common/Qiang/HPC/Reference_genome/MGH66/Ma_L5H_1_polished.gff3 -o rRNA.txt 3153370_WT_Untreated_0m_Stationary_B_S2_L001.sorted.bam

zcat 3355274_Nutrition_scRNAseq_20250620_S1_L001_R1_001.fastq.gz | head -n 20
CNTCATCTGCCCAAAGGAATGGCCAAGGCAAAGTTCCCACAATGGANCAGCACACATTTA
ANCGCTGCCGACGAAACACACACCCTGCGAGNAACAATAACTTCGGCGACGATCGTGATAAATGTGTGCT
TNCGCTGCCGACGATCTTGGCACCGACATTCNGAAAAGCATTCTGTCCACCCCGGTACTCCAAGACCACC


wget -O GCF_000013425.1.zip \
"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCF_000013425.1/download?include_annotation_type=GENOME_FASTA&include_annotation_type=GENOME_GFF&include_annotation_type=RNA_FASTA&include_annotation_type=CDS_FASTA&include_annotation_type=PROT_FASTA&include_annotation_type=SEQUENCE_REPORT&hydrated=FULLY_HYDRATED"

unzip GCF_000013425.1.zip -d GCF_000013425.1
cd GCF_000013425.1


###Acinetobacter_baumannii_ATCC_19606
wget -O GCF_000006765.1.zip \
"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCF_000006765.1/download?include_annotation_type=GENOME_FASTA&include_annotation_type=GENOME_GFF&include_annotation_type=RNA_FASTA&include_annotation_type=CDS_FASTA&include_annotation_type=PROT_FASTA&include_annotation_type=SEQUENCE_REPORT&hydrated=FULLY_HYDRATED"


#newman
wget -O GCF_905331265.2.zip \
"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCF_905331265.2/download?include_annotation_type=GENOME_FASTA&include_annotation_type=GENOME_GFF&include_annotation_type=RNA_FASTA&include_annotation_type=CDS_FASTA&include_annotation_type=PROT_FASTA&include_annotation_type=SEQUENCE_REPORT&hydrated=FULLY_HYDRATED"
unzip GCF_905331265.2.zip -d GCF_905331265.2
cd GCF_905331265.2

# 生成索引
bowtie2-build GCF_905331265.2_AI2999v1_cpp_genomic.fna GCF_905331265.2_index



module load bcl2fastq/2.20.0.422
 
bcl2fastq -R /research/groups/ma1grp/home/common/Qiang/HPC/2025/20251018_ESKAPE_Miseq/251017_M00634_0384_000000000-M5F68 -o /research/groups/ma1grp/home/common/Qiang/HPC/2025/20251018_ESKAPE_Miseq/rawdata_fastq &

zcat  S_1ng_after_S10_L001_R2_trimmed.fastq.gz |head -n 20

bwa index GCF_905331265.2_AI2999v1_cpp_genomic.fna

samtools flagstat S_100ng_after_S2_L001.sorted.bam


cp -r /research/groups/ma1grp/home/common/Qiang/HPC/2024/20241231_human_gut_microbiota_meta_pilot/Working_on/fastq_pass/kraken2_db /research/groups/ma1grp/home/common/Qiang/HPC/kraken2_database


bsub -P bowtie2 -J bowtie2_pre_Ab -n 8 -R "rusage[mem=16GB]" -eo bowtie2_pre_Ab.err -oo bowtie2_pre_Ab.out \
"bowtie2 \
  -x /research/groups/ma1grp/home/common/Qiang/HPC/Reference_genome/MGH66_rRNA_sequences/MGH66_rRNA_sequences_index \
  -1 /research/groups/ma1grp/home/common/Qiang/HPC/2025/20251018_ESKAPE_Miseq/bam_files/Ab/A_100ng_before_S22_L001_R1_trimmed.fastq.gz \
  -2 /research/groups/ma1grp/home/common/Qiang/HPC/2025/20251018_ESKAPE_Miseq/bam_files/Ab/A_100ng_before_S22_L001_R2_trimmed.fastq.gz \
  -S A_100ng_before_PE.sam \
  --very-sensitive-local \
  -p 8"


grep "aligned" A_100ng_before_PE.log

  ##3.89%

  # 保留 >= 50 nt (单端示例)
seqtk seq -L 50 A_100ng_before_S22_L001_R1_trimmed.fastq.gz > R1_ge50.fastq
seqtk seq -L 50 A_100ng_before_S22_L001_R2_trimmed.fastq.gz > R2_ge50.fastq

bowtie2 -x /research/groups/ma1grp/home/common/Qiang/HPC/Reference_genome/SILVA_bacteria_16_23srRNA/silva_bacteria_rRNA \
  -1 R1_ge50.fastq -2 R2_ge50.fastq \
  --very-sensitive-local -p 16 -S strict.sam 2> strict.log
##sam file to bam file
samtools view -bS strict.sam > strict.bam 
samtools sort -o strict.sorted.bam strict.bam
samtools index strict.sorted.bam
samtools flagstat strict.sorted.bam

ls /research/groups/ma1grp/home/common/Qiang/HPC/Reference_genome/MGH66_rRNA_sequences/

bsub -P bowtie2 -J bowtie2 -n 8 -R "rusage[mem=64GB]" -eo bowtie2.err -oo bowtie2.out  /research/groups/ma1grp/home/common/Qiang/HPC/2025/20251018_ESKAPE_Miseq/bam_files/Human/Top10_genus_reads_Before_after/rRNA_ratio_stats_each_genus.sh

bowtie2 -f -p $THREADS -x $RRNA_DB \
  -U after_${GENUS}_R1.fq \
  -S after_${GENUS}.sam --no-unal 2> after_${GENUS}.log || true

THREADS=8
RRNA_DB=/path/to/your/rRNA_db/bowtie2_index_prefix /research/groups/ma1grp/home/common/Qiang/HPC/Database/SILVA_bacteria_16_23srRNA/rRNA_DB_build/silva_bacteria_rRNA

bowtie2 -f \
  -x /research/groups/ma1grp/home/common/Qiang/HPC/Database/SILVA_bacteria_16_23srRNA/rRNA_DB_build/silva_bacteria_rRNA \
  -U /research/groups/ma1grp/home/common/Qiang/HPC/2025/20251018_ESKAPE_Miseq/bam_files/Human/Top10_genus_reads_Before_after/before_Faecalibacterium_R2.fq \
  -S before_Faecalibacterium_R2.sam \
  --very-sensitive-local \
  -p 8 \
  2> before_Faecalibacterium_R2.log
grep "aligned" before_Faecalibacterium_R2.log

chmod +x demux_by_header_index.sh
./demux_by_header_index.sh


cd-hit --version
mamba create -n cd-hit cd-hit

bsub -P lenfilt -J lenfilt -n 32 -R "rusage[mem=64GB]" \
-e gtdb_cds_merge_lenfilt.err -o gtdb_cds_merge_lenfilt.out \
seqkit seq -m 120 -M 5000 -g gtdb_cds_merged.fna | \
seqkit replace -p " " -r "" > gtdb_cds_merge_lenfilt.fna

####
cat *_R2_001.fastq.gz > all_R2_merged.fastq.gz
####
fastp \
  -i all_R2_merged.fastq.gz \
  -o all_R2_trimmed_30bp.fastq.gz \
  --trim_front1 30 \
  --trim_tail1 10 \
  -w 8

fastp -i all_R2_merged.fastq.gz -o all_R2_trimmed_30.fastq.gz \
 --trim_front1 30 --trim_tail1 10 -w 8 --disable_quality_filtering

seqtk trimfq all_R2_merged.fastq.gz | \
awk 'NR%4==2 {seq=substr($0,51,length($0)-55); if(length(seq)>=25){print seq; keep=1} else {keep=0}} 
     NR%4==1 {h=$0} 
     NR%4==3 {p=$0} 
     NR%4==0 {qual=substr($0,51,length($0)-55); if(keep){print h; print seq; print p; print qual}}' | \
gzip > all_R2_trimmed_lenfiltered.fastq.gz

zcat all_R2_trimmed.fastq.gz | \
awk '{if(NR%4==1) h=$0; else if(NR%4==2) seq=$0; else if(NR%4==3) p=$0; else if(NR%4==0){q=$0; if(length(seq)>=25){print h"\n"seq"\n"p"\n"q}}}' | \
gzip > all_R2_trimmed_len25.fastq.gz


##use mem to align 

bwa aln 458QN3_1_sample_1_polished-assembly.fna all_R2_trimmed_len25.fastq.gz > all_R2_trimmed_len25.sai &
bwa samse 458QN3_1_sample_1_polished-assembly.fna R2.fastq.gz.sai R2.fastq.gz > R2.sam &
samtools view -b -S -o  R2.bam  R2.sam &
samtools flagstat R2.bam > R2.txt

samtools flagstat JB.R2_len25.bam

wget https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCF_047663525.1/download?include_annotation_type=GENOME_FASTA&include_annotation_type=GENOME_GFF&include_annotation_type=RNA_FASTA&include_annotation_type=CDS_FASTA&include_annotation_type=PROT_FASTA&include_annotation_type=SEQUENCE_REPORT&hydrated=FULLY_HYDRATED