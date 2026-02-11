#!/bin/bash

samtools merge -@ 8 HG002.merged.bam ~/HG002.m84005_220827_014912_s1.GRCh38.bam ~/HG002.m84011_220902_175841_s1.GRCh38.bam
samtools view -h -b HG002.merged.bam chr1 -o chr1_merged.bam
samtools index chr1_merged.bam
INPUT_BAM=chr1_merged.bam
OUTPUT_BAM=downsampled_HP1_20x.bam # 10x, 5x
TARGET_DEPTH=20
SEED=42

echo 'step 1 begin'
# step 1: extract HP:i:1 reads
samtools view -h $INPUT_BAM | grep -E '^@|HP:i:1' | samtools view -b -o hp1.bam
samtools index hp1.bam

echo 'bedtools begin'
# step 2: calculate local coverage
bedtools genomecov -bga -ibam hp1.bam > depth.bed

# step 3: calculate local downsample proportion
awk -v target=$TARGET_DEPTH '
BEGIN { OFS="\t" }
$4 > target {  # high coverage
    ratio = target / $4
    print $1, $2, $3, ratio
}
$4 <= target {  # low coverage
    print $1, $2, $3, 1.0  # remain all reads
}
' depth.bed > ratios.bed

echo 'step 4 begin'
# step 4: local downsample
TMPDIR=temp_dir
BAMLIST="temp_dir/bamlist.txt"

while read -r chr start end ratio; do

    REGION_BAM="$TMPDIR/${chr}_${start}_${end}.bam"
    
    if (( $(echo "$ratio < 1" | bc -l) )); then
        # downsample
        samtools view -h -b -s "$SEED.${ratio#0.}" hp1.bam "$chr:$start-$end" > "$REGION_BAM"
    else
        # retain
        samtools view -h -b hp1.bam "$chr:$start-$end" > "$REGION_BAM"
    fi
    
    echo "$REGION_BAM" >> "$BAMLIST"
done < fil_mer_final20.bed

samtools cat -b "$BAMLIST" -o merged.bam
samtools rmdup -s merged.bam dedup.bam
rm -rf "$TMPDIR"

# step 5: merge and sort
samtools sort dedup.bam -o $OUTPUT_BAM
samtools index $OUTPUT_BAM

rm hp1.bam* depth.bed ratios.bed temp.bam
samtools view -h -b NA12878.GRCh38.haplotagged.bam chr1 -o chr1_NA12878.bam
samtools merge -u - downsampled_HP1_20x.bam chr1_NA12878.bam | samtools sort -@ 8 -o merged_sorted_20.bam
samtools index merged_sorted_20.bam
