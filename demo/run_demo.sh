#!/usr/bin/env bash
set -e

cd scdenofuse-demo-run

mkdir star
STAR --runMode genomeGenerate --runThreadN 2 --genomeDir star --genomeFastaFiles genome.fa --sjdbGTFfile genes.gtf --sjdbOverhang 74 --genomeSAindexNbases 6 --genomeChrBinNbits 12
python ../scDenoFuse.py Index -g genome.fa -a genes.gtf -d reference
python ../scDenoFuse.py Rename -i fastq
python ../scDenoFuse.py Run -i fastq -s star -d reference -m mappability.tsv -o output -t 2 --background-filter off
python ../scDenoFuse.py Clean -o output

cat output/Result.abridged.txt
