# scDenoFuse

scDenoFuse detects gene fusions in full-length, paired-end single-cell RNA-seq data and reports the supporting evidence in each cell.

## Installation

On Linux or WSL, clone the repository and create the Conda environment:

```bash
git clone https://github.com/gwmHIT/scDenoFuse.git
cd scDenoFuse
conda create -n scdenofuse --override-channels \
  -c conda-forge -c bioconda --strict-channel-priority \
  python=3.9 star=2.7.11b samtools bedtools r-base numpy pysam pyensembl
conda activate scdenofuse
python scDenoFuse.py --help
```

## Usage

### 1. Preprocessing

**Build the reference indexes.** Use a genome FASTA and gene annotation GTF from the same assembly with matching chromosome names. Build the STAR alignment index and the scDenoFuse annotation index once, then reuse them for other datasets aligned to that reference.

```bash
python scDenoFuse.py BuildSTARIndex -g genome.fa -a annotation.gtf -s STAR_index/ -t 16
python scDenoFuse.py Index -g genome.fa -a annotation.gtf -d reference/
```

**Prepare the mappability track.** Supply a tab-separated text file with four columns: chromosome, start, end and numeric score. Choose a track for your assembly and the length of **one sequenced mate**. For hg38, we provide [k50](data/mappability/hg38.k50.tsv.gz) for 50 bp reads and [k100](data/mappability/hg38.k100.tsv.gz) for 100 bp reads. For intermediate lengths such as 75 bp, k50 is the more conservative of these two choices. Unzip the selected track before running:

```bash
gzip -dc data/mappability/hg38.k50.tsv.gz > mappability.tsv
```

To prepare your own track, choose **Umap single-read mappability** for the matching assembly in the [UCSC Table Browser](https://genome.ucsc.edu/cgi-bin/hgTables). Select the whole genome and export **all fields** as text. For the six-column UCSC Umap table (`chrom chromStart chromEnd name score strand`), keep columns 1, 2, 3 and 5:

```bash
awk -F '\t' 'BEGIN {OFS="\t"} !/^#/ && NF >= 5 {print $1,$2,$3,$5}' umap.tsv > mappability.tsv
```

**Number the FASTQ pairs.** Put one pair per cell in `fastq/`, named `<sample>_1.fastq.gz` and `<sample>_2.fastq.gz` (uncompressed `.fastq` also works). Run:

```bash
python scDenoFuse.py Rename -i fastq/
```

This renames files **in place**, assigning consecutive cell numbers in filename order. For example, the first pair becomes `1_1.fastq.gz` and `1_2.fastq.gz`. Save `fastq/RenameList.txt` to match cell numbers in the results to original sample names. Skip this step for already numbered pairs. To restore the names after analysis, run `python scDenoFuse.py RestoreName -i fastq/`.

### 2. Run scDenoFuse

```bash
python scDenoFuse.py -i fastq/ -s STAR_index/ -d reference/ \
  -m mappability.tsv -o output/ -t 16
```

Start with a new or empty output directory. The bundled recurrent-breakpoint filter uses hg38 coordinates. For a different assembly, add `--background-filter off`.

### 3. Optional cleanup

A full run keeps `output/work/` by default. To remove the entire directory and free disk space, run:

```bash
python scDenoFuse.py Clean -o output/
```

If you still need the STAR alignment results in `output/work/STARMapping/`, do not run `Clean`.

## Output

```text
output/
├── Result.abridged.txt    # One row per detected fusion breakpoint
├── Result.full.txt        # The same rows with per-cell support
├── work/                  # Alignments, gene expression and other intermediate files
└── logs/                  # Pipeline log, threshold summary and run records
```

Both tables are tab-separated. Different breakpoints for the same gene pair are reported on separate rows.

| Column | Description |
|---|---|
| `FusionName` | Partner gene names joined by `--` |
| `Position1`, `Position2` | Breakpoints in partner order, as 1-based `chromosome:position` |
| `strands` | Annotated gene strands in partner order, e.g. `+/-` |
| `directions` | Retained transcript portions: `u` = upstream (5′), `d` = downstream (3′), `NA` = unknown |
| `CellSupport` | Number of cells with split-read support for this breakpoint |
| `JunctionReadCount` | Total split-read support for this breakpoint after deduplication |
| `SpanningFragCount` | Total spanning-fragment support for the gene pair across all cells |
| `Pvalue` | Model P-value |

`Result.full.txt` adds two pairs of lists. `SupportingCells` and `SplitReadCountsByCell` give the cells and split-read counts for this breakpoint. `SpanningCells` and `SpanningReadCountsByCell` give the cells and spanning-fragment counts for the gene pair. Counts follow the order of their corresponding cell list.
