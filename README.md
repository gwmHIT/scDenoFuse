# scDenoFuse

scDenoFuse detects gene fusions in full-length, paired-end single-cell RNA-seq data and reports the supporting evidence in each cell.

## Installation

On Linux or WSL, clone the repository and create the Conda environment:

```bash
git clone https://github.com/gwmHIT/scDenoFuse.git
cd scDenoFuse
conda create -n scdenofuse --override-channels \
  -c conda-forge -c bioconda --strict-channel-priority \
  python=3.11 star=2.7.11b samtools bedtools r-base numpy pysam \
  pyensembl=2.6.7 gtfparse=2.9.1 datacache=1.5.0 polars=0.20.31
conda activate scdenofuse
python -c "import pyensembl, pysam, numpy; print('Python dependencies OK')"
python scDenoFuse.py --version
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

This renames the original FASTQs **in place**, assigning consecutive cell numbers in filename order. For example, the first pair becomes `1_1.fastq.gz` and `1_2.fastq.gz`. Skip this step for already numbered pairs.

If you used `Rename`, leave `fastq/RenameList.txt` in place until the analysis finishes. To restore the original filenames, run:

```bash
python scDenoFuse.py RestoreName -i fastq/
```

After restoration, archive `RenameList.txt` with your results. It links numeric cell IDs to the original sample names. Move it out of the FASTQ directory before using `Rename` there again.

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

## Quick demo

From the repository root, activate the environment and unpack the [demo archive](demo/demo_inputs.tar.gz) into a new directory:

```bash
conda activate scdenofuse
mkdir scdenofuse-demo-run && tar -xzf demo/demo_inputs.tar.gz -C scdenofuse-demo-run
```

The step-by-step commands are in `scdenofuse-demo-run/run_demo.sh`
([view the script](demo/run_demo.sh)). Starting from the repository root, paste
its commands into the same terminal one at a time, or run them all at once:

```bash
bash scdenofuse-demo-run/run_demo.sh
```

The archive contains 20 sample-named FASTQ pairs, a synthetic genome FASTA,
a GTF annotation, and a four-column mappability file. Fusion labels use real
human gene symbols such as `BCR--ABL1` and `EWSR1--FLI1`. The reads and
breakpoint coordinates are synthetic. Use the `mappability.tsv` included in
the archive when running the demo. The script builds the STAR index
with settings for a small genome, builds the scDenoFuse reference, and numbers
the FASTQs. It then runs the full workflow
with two threads and calls `Clean` to remove `output/work/`. Skip the `Clean`
line when running manually if you want to keep the alignments.

Expect **10 fusion calls** in `scdenofuse-demo-run/output/Result.abridged.txt`.
The detailed table `output/Result.full.txt` and the cell-to-sample map
`fastq/RenameList.txt` are retained after cleanup.
