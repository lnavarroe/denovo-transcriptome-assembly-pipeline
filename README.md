# DTAP - De novo Transcriptome Assembly Pipeline
https://doi.org/10.5281/zenodo.25208876

A Bash pipeline that builds a non-redundant de novo transcriptome from Illumina
paired-end RNA-seq: one to six libraries (replicates, tissues, stages or
conditions), assembled together into one transcriptome. It assembles the reads with two
assemblers, merges the results with EvidentialGene, checks completeness with BUSCO
and writes an HTML quality report.

```mermaid
flowchart LR
    A[Paired-end reads<br/>1–6 libraries] --> B[fastp<br/>trimming]
    B --> C[Trinity]
    B --> D[rnaSPAdes]
    C --> E[EvidentialGene<br/>tr2aacds]
    D --> E
    E --> F[Final transcriptome<br/>main isoforms, proteins, CDS]
    C & D & F --> G[seqkit + BUSCO]
    G --> H[HTML report]
```

## Features

- **Two assemblers, one merged set.** Trinity and rnaSPAdes recover different
  transcripts; EvidentialGene keeps the best coding transcript per locus plus its
  alternative isoforms and removes redundant copies.
- **Strand-aware.** Works with reverse-stranded (RF, e.g. dUTP/TruSeq), forward-stranded
  (FR) and unstranded libraries.
- **Resumable.** Every step checks for its own finished output, so an interrupted run
  continues where it stopped when you run the same command again.
- **Fails early.** Missing tools, bad arguments and an incompatible salmon version are
  caught before hours of assembly, not after.
- **Quality report.** One self-contained HTML file (opens offline in any browser) with
  assembly statistics, BUSCO, read trimming, length distributions, Nx curves and
  EvidentialGene details, plus a tab-separated table of the same numbers.

![Top of the HTML report (example from simulated test data)](docs/report_preview.png)

An example report from the test dataset is in [`docs/example_report.html`](docs/example_report.html)
(download it and open it in a browser). It comes from simulated reads, and its BUSCO
values are placeholders.

## Requirements

- Linux (x86-64).
- [Miniforge](https://github.com/conda-forge/miniforge) (provides `mamba` and `conda`).
- Memory and time depend on the data. As a rough guide, Trinity needs about 1 GB of RAM
  per million read pairs; 64–128 GB and 16+ CPU cores suit a typical study of
  3 × 20–40 million read pairs, which takes about a day. More libraries mean more
  reads, so plan memory and disk space for the total.

All tools are installed from conda-forge and Bioconda by `setup_environment.sh`:
fastp, Trinity 2.15, SPAdes (rnaSPAdes), salmon 1.x, EvidentialGene, BLAST+, CD-HIT,
exonerate, seqkit and BUSCO.

## Installation

```bash
git clone https://github.com/lnavarroe/denovo-transcriptome-pipeline.git
cd denovo-transcriptome-pipeline
bash setup_environment.sh
mamba activate transcriptome_assembly
```

`setup_environment.sh` creates the `transcriptome_assembly` environment, adds a
`tr2aacds.pl` wrapper for EvidentialGene and checks that every tool is present.
Other modes:

| Command | Use it to |
|---|---|
| `bash setup_environment.sh --update` | bring an existing environment in line with `transcriptome_env.yml` |
| `bash setup_environment.sh --recreate` | delete the environment and rebuild it cleanly (if `--update` fails) |
| `bash setup_environment.sh --conda` | use `conda` instead of `mamba` |

## Quick test

Simulates a small stranded dataset (300 genes, about 195,000 read pairs) and runs the
whole pipeline on it with BUSCO skipped. It takes about 15–20 minutes on 2 cores.

```bash
mamba activate transcriptome_assembly
bash test/run_test.sh          # optional: number of threads, e.g. bash test/run_test.sh 8
```

It should end with about 300 genes assembled and a report at
`test/test_output/assembly_report.html`.

## Usage

```bash
mamba activate transcriptome_assembly
busco --list-datasets          # find the exact lineage name for your organism

bash denovo_transcriptome_pipeline.sh \
  --r1-rep1 data/rep1_R1.fastq.gz  --r2-rep1 data/rep1_R2.fastq.gz \
  --r1-rep2 data/rep2_R1.fastq.gz  --r2-rep2 data/rep2_R2.fastq.gz \
  --r1-rep3 data/rep3_R1.fastq.gz  --r2-rep3 data/rep3_R2.fastq.gz \
  --strand RF  --lineage insecta_odb12  --species Planococcus_citri \
  --outdir mealybug_assembly  --threads 24  --memory 128
```

With a single library, give only `--r1-rep1` and `--r2-rep1`; for more, add
`--r1-rep4`/`--r2-rep4` and so on, up to `--r1-rep6`/`--r2-rep6`.

All libraries in one run should share the same strandedness (`--strand`). The
pipeline records the libraries in `<outdir>/input_libraries.tsv`. If you rerun
an existing output folder with a different set of libraries, it stops instead
of reusing assemblies built from the old reads; use a new `--outdir` for that.

Keep `assembly_report.py` in the same folder as `denovo_transcriptome_pipeline.sh`.
For long runs on a server, start the pipeline inside `tmux` or `screen`, or with `nohup`,
so it keeps running if your connection drops.

### Options

| Option | Required | Description |
|---|---|---|
| `--r1-rep1`, `--r2-rep1` | yes | R1 and R2 FASTQ files of library 1, gzipped or not |
| `--r1-repN`, `--r2-repN` | no | R1 and R2 of library N, for N = 2 to 6. Every library needs both files |
| `--strand` | yes | `RF` (reverse-stranded, dUTP/TruSeq), `FR` (forward-stranded) or `no` (unstranded) |
| `--lineage` | yes | BUSCO lineage, e.g. `insecta_odb12`, `arthropoda_odb10`, `embryophyta_odb12`; `skip` disables BUSCO |
| `--species` | no | Organism name for EvidentialGene IDs, e.g. `Planococcus_citri` → `PlacitEVm000001t1` |
| `--busco-sets` | no | `all` (default): BUSCO on Trinity, rnaSPAdes and both EvidentialGene sets; `final`: only the EvidentialGene sets (faster) |
| `--outdir` | no | Output folder (default `transcriptome_assembly`) |
| `--threads` | no | CPU threads (default 16) |
| `--memory` | no | RAM in GB (default 64) |
| `--version`, `--help` | no | Print the version or the full help |

## Output

```
<outdir>/
├── final_transcriptome.fasta                 all transcripts kept (main + alternative isoforms)
├── final_transcriptome.main_isoforms.fasta   one transcript per gene (IDs ending in t1)
├── final_proteins.faa                        predicted proteins
├── final_cds.fasta                           coding sequences
├── assembly_report.html                      HTML quality report
├── pipeline.log                              full log of the run
├── input_libraries.tsv                       the libraries this folder was built from
├── 01_fastp/                                 trimmed reads and fastp reports per library
├── 02_trinity.Trinity.fasta                  Trinity assembly
├── 03_rnaspades/transcripts.fasta            rnaSPAdes assembly
├── 04_evidentialgene/                        EvidentialGene working folder (okayset/, dropset/)
└── 05_qc/
    ├── assembly_stats_detailed.tsv           statistics for every assembly
    ├── assembly_stats.txt / .tsv             seqkit statistics
    ├── busco_*/                              BUSCO results per assembly
    └── run_info.tsv                          parameters and tool versions
```

Which file to use downstream:
- **Read quantification and differential expression:** `final_transcriptome.fasta`
  (with the alternative isoforms), summarised to genes by their EvidentialGene locus ID.
- **Annotation, orthology, phylogenomics:** `final_transcriptome.main_isoforms.fasta`
  or the matching proteins.

The HTML report can also be rebuilt at any time:

```bash
python3 assembly_report.py <outdir>
```

## Troubleshooting

**Trinity crashes at the very end, in its salmon step.** Trinity 2.15 needs salmon 1.x;
salmon 2.x rejects one of its options. The environment pins salmon to 1.x, and the pipeline
stops at the start if it finds salmon 2.x. Fix with `bash setup_environment.sh --update`.

**`setup_environment.sh --update` cannot solve the environment.** Rebuild it with
`bash setup_environment.sh --recreate`.

**Many `Cannot use file /tmp/hsperfdata_… because it is locked` warnings during Trinity.**
Harmless Java messages from Trinity's many parallel Butterfly processes; the assembly is
not affected.

**BUSCO says the lineage does not exist.** Lineage names depend on the BUSCO version
(BUSCO 6 uses the `odb12` datasets by default). List them with `busco --list-datasets`.

## Citing

If you use this pipeline, please cite the tools it runs:
[fastp](https://github.com/OpenGene/fastp),
[Trinity](https://github.com/trinityrnaseq/trinityrnaseq),
[SPAdes/rnaSPAdes](https://github.com/ablab/spades),
[salmon](https://github.com/COMBINE-lab/salmon),
[EvidentialGene](http://arthropods.eugenes.org/EvidentialGene/),
[BUSCO](https://busco.ezlab.org/),
[seqkit](https://github.com/shenwei356/seqkit),
[CD-HIT](https://github.com/weizhongli/cdhit),
[BLAST+](https://blast.ncbi.nlm.nih.gov/) and
[exonerate](https://github.com/nathanweeks/exonerate).
Each project's page lists the paper to cite.

## License

See [LICENSE](LICENSE).
