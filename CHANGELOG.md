# Changelog

## 1.1.1
- Citation metadata; archived on Zenodo
  
## 1.1.0
- Accepts 1 to 6 paired-end libraries (`--r1-rep1`/`--r2-rep1` up to
  `--r1-rep6`/`--r2-rep6`) instead of exactly 3. Commands written for 1.0.0
  work unchanged.
- With a single library, rnaSPAdes reads the trimmed files directly (no merged
  copy is written).
- Clear errors when a library has only one of its two files, when R1 and R2 are
  the same file, or when a library number above 6 is used.
- The libraries are recorded in `<outdir>/input_libraries.tsv`; rerunning a
  folder with a different set of libraries stops instead of reusing assemblies
  built from the old reads.
- Report and run details list the libraries; "replicate" is now "library".

## 1.0.0
First public release.

- Quality trimming with fastp, per replicate.
- De novo assembly with Trinity and rnaSPAdes from all three replicates; RF, FR
  and unstranded libraries supported.
- Merge and redundancy reduction with EvidentialGene (`tr2aacds`); final outputs:
  all isoforms, main isoforms only, proteins and CDS; optional readable IDs with
  `--species`.
- BUSCO on Trinity, rnaSPAdes and both EvidentialGene sets (`--busco-sets final`
  limits it to the EvidentialGene sets).
- Self-contained HTML quality report (`assembly_report.html`), a detailed
  statistics table and a record of parameters and tool versions.
- Every step resumes: finished steps are skipped when the same command is rerun.
- Early checks for missing tools, bad arguments and an incompatible salmon
  version (Trinity 2.15 needs salmon 1.x).
- `setup_environment.sh` builds the conda environment (`--update` and
  `--recreate` modes) and checks every tool.
- Quick end-to-end test with simulated data (`test/run_test.sh`).
