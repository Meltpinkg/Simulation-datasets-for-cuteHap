#!/usr/bin/bash

generate_fa_withsv() {
    VISOR HACk -b HACk.snps.h1.bed HACk.snps.h2.bed -g GRCh38_full_analysis_set_plus_decoy_hla.fa -o GRCh38withSNP
    VISOR HACk -b HACk.indel.h1.bed -g GRCh38withSNP/h1.fa -o GRCh38withSVH1
    VISOR HACk -b HACk.indel.h2.bed -g GRCh38withSNP/h2.fa -o GRCh38withSVH2
}

h1() {
    mkdir H1
    pushd H1
    ~/pbsim3/bin/pbsim --strategy wgs --genome GRCh38withSVH1/h1.fa --depth 15 --method qshmm --qshmm ~/pbsim3/data/QSHMM-RSII.model --length-mean 15000 --accuracy-mean 0.99 --pass-num 5 --id-prefix S1S
    samtools merge -@ 8 sd_0001_2.bam sd_0001.sam sd_0002.sam -O BAM

    ccs sd_0001_2.bam sd_0001_2.ccs.fastq.gz
    minimap2 GRCh38_full_analysis_set_plus_decoy_hla.fa sd_0001_2.ccs.fastq.gz -a -o sim_h1.sam -t 8 -x map-pb
    ### add hp
    samtools view -H -o header sim_h1.sam
    samtools view -@ 8 -o temp sim_h1.sam
    sed -i 's/$/\tHP:i:1/' temp
    cat header temp >> sim.tag.h1.sam
    rm header temp
    samtools view -@ 8 -b -S sim.tag.h1.sam > sim.tag.h1.bam
    popd
}

h2() {
    mkdir H2
    pushd H2
    ~/pbsim3/bin/pbsim --strategy wgs --genome GRCh38withSVH2/h2.fa --depth 15 --method qshmm --qshmm ~/pbsim3/data/QSHMM-RSII.model --length-mean 15000 --accuracy-mean 0.99 --pass-num 5 --id-prefix S2S
    samtools merge -@ 16 sd_0001_2.bam sd_0001.sam sd_0002.sam -O BAM

    ccs sd_0001_2.bam sd_0001_2.ccs.fastq.gz
    minimap2 GRCh38_full_analysis_set_plus_decoy_hla.fa sd_0001_2.ccs.fastq.gz -a -o sim_h2.sam -t 16 -x map-pb
    ## add hp
    samtools view -H -o header sim_h2.sam
    samtools view -@ 8 -o temp sim_h2.sam
    sed -i 's/$/\tHP:i:2/' temp
    cat header temp >> sim.tag.h2.sam
    rm header temp
    samtools view -@ 8 -b -S sim.tag.h2.sam > sim.tag.h2.bam
    popd
}
merge() {
    samtools merge -@ 8 sim.tag.bam H1/sim.tag.h1.bam H2/sim.tag.h2.bam -O BAM
    samtools sort -@ 8 sim.tag.bam -o sim.tag.sort.bam
    samtools index sim.tag.sort.bam
}

downsample() {
    samtools view -@ 16 -h -s 0.7 sim.tag.sort.bam | samtools view -bS > 20x.sim.sort.bam
    samtools index 20x.sim.sort.bam
    samtools view -@ 16 -h -s 0.4 sim.tag.sort.bam | samtools view -bS > 10x.sim.sort.bam
    samtools index 10x.sim.sort.bam
    samtools view -@ 16 -h -s 0.2 sim.tag.sort.bam | samtools view -bS > 5x.sim.sort.bam
    samtools index 5x.sim.sort.bam
}

generate_fa_withsv
h1
h2
merge
downsample
