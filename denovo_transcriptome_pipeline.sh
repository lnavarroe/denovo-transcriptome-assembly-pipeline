#!/usr/bin/env bash
# =============================================================================
#  DE NOVO TRANSCRIPTOME ASSEMBLY PIPELINE
#  fastp → Trinity + rnaSPAdes → EvidentialGene → seqkit + BUSCO
#  Input: Illumina paired-end RNA-seq data, 1 to 6 libraries
# =============================================================================
#
#  DEPENDENCIES (must be in PATH; setup_environment.sh installs them all):
#    - fastp          >= 0.23
#    - Trinity        >= 2.15
#    - SPAdes         >= 3.15   (rnaSPAdes is bundled inside SPAdes)
#    - EvidentialGene (tr2aacds.pl)
#    - seqkit                   (assembly statistics)
#    - BUSCO          >= 5.x    (completeness check; can be skipped)
#
#  USAGE:
#    bash denovo_transcriptome_pipeline.sh [REQUIRED] [OPTIONS]
#
#  Keep assembly_report.py in the same folder as this script: Step 5 uses it
#  to write the HTML report.
#
#  Run with --help for full usage information.
#
#  Version history: see CHANGELOG.md
#
# =============================================================================

set -euo pipefail

PIPELINE_VERSION="1.1.0"

# ─────────────────────────────────────────────────────────────────────────────
#  USAGE / HELP
# ─────────────────────────────────────────────────────────────────────────────

usage() {
cat <<EOF

USAGE:
  bash $(basename "$0") [REQUIRED ARGUMENTS] [OPTIONS]

REQUIRED — FASTQ inputs: 1 to 6 paired-end libraries
  --r1-rep1  FILE    R1 (forward) reads, library 1          (required)
  --r2-rep1  FILE    R2 (reverse) reads, library 1          (required)
  --r1-repN  FILE    R1 reads, library N (N = 2 to 6)       (optional)
  --r2-repN  FILE    R2 reads, library N (N = 2 to 6)       (optional)
                     Every library needs both its R1 and R2 file. Libraries
                     can be replicates, tissues, stages or conditions: all of
                     them are assembled together into one transcriptome.

REQUIRED — Library strandedness:
  --strand   STR     Library strand orientation. One of:
                       RF  — reverse-stranded (dUTP, TruSeq, most common)
                       FR  — forward-stranded
                       no  — unstranded

REQUIRED — BUSCO lineage (or skip):
  --lineage  STR     BUSCO lineage dataset. Check the names your BUSCO
                     version offers with:  busco --list-datasets
                       BUSCO 6 (default set odb12):  insecta_odb12,
                         arthropoda_odb12, embryophyta_odb12, fungi_odb12 ...
                       Older set, e.g. to compare with published studies:
                         insecta_odb10, arthropoda_odb10 ...
                       A bare name (e.g. insecta) uses BUSCO's default set.
                     Pass "skip" to disable BUSCO entirely.

OPTIONS:
  --species  NAME    Organism name for EvidentialGene transcript IDs, e.g.
                     Planococcus_citri  → IDs like PlacitEVm000001t1
                     (letters, digits and underscores only)
                                                 [default: none → NonamEVm...]
  --busco-sets STR   Which assemblies BUSCO checks:
                       all    Trinity, rnaSPAdes and both EvidentialGene sets
                       final  only the EvidentialGene sets (faster)
                                                 [default: all]
  --outdir   DIR     Output directory            [default: transcriptome_assembly]
  --threads  INT     CPU threads                 [default: 16]
  --memory   INT     RAM in GB                   [default: 64]
  --version          Print the pipeline version and exit
  --help             Show this help message and exit

FINAL OUTPUTS (in --outdir):
  final_transcriptome.fasta                 all transcripts kept by EvidentialGene
                                            (main + alternative isoforms)
  final_transcriptome.main_isoforms.fasta   one transcript per gene (IDs ending t1);
                                            this is what BUSCO is run on
  final_proteins.faa                        protein translations (all isoforms)
  final_cds.fasta                           coding sequences (all isoforms)
  assembly_report.html                      HTML report: statistics, BUSCO and plots
                                            for all assemblies (open in a browser)

EXAMPLES:

  # Stranded insect transcriptome with BUSCO for insects
  bash $(basename "$0") \\
    --r1-rep1 data/rep1_R1.fastq.gz  --r2-rep1 data/rep1_R2.fastq.gz \\
    --r1-rep2 data/rep2_R1.fastq.gz  --r2-rep2 data/rep2_R2.fastq.gz \\
    --r1-rep3 data/rep3_R1.fastq.gz  --r2-rep3 data/rep3_R2.fastq.gz \\
    --strand RF  --lineage insecta_odb12  --species Planococcus_citri \\
    --outdir mealybug_assembly  --threads 24  --memory 128

  # A single library, unstranded plant transcriptome, skip BUSCO
  bash $(basename "$0") \\
    --r1-rep1 lib1_R1.fq.gz  --r2-rep1 lib1_R2.fq.gz \\
    --strand no  --lineage skip  --species Coffea_arabica \\
    --outdir coffea_assembly  --threads 16  --memory 64

EOF
}

# ─────────────────────────────────────────────────────────────────────────────
#  DEFAULTS FOR OPTIONAL ARGUMENTS
# ─────────────────────────────────────────────────────────────────────────────

OUTDIR="transcriptome_assembly"
THREADS=16
MEMORY=64
SPECIES=""
BUSCO_SETS="all"

# Required arguments — initialised empty; validated after parsing
MAX_LIBS=6
R1_FILES=()   # R1_FILES[N] = R1 file of library N (index 1..MAX_LIBS)
R2_FILES=()
ANY_LIB_ARG=0
STRAND=""
BUSCO_LINEAGE=""

# Tool binaries (override if not in PATH)
FASTP="fastp"
TRINITY="Trinity"
RNASPADES="rnaspades.py"
TR2AACDS="tr2aacds.pl"
BUSCO_BIN="busco"
SEQKIT="seqkit"

# ─────────────────────────────────────────────────────────────────────────────
#  PARSE COMMAND-LINE ARGUMENTS
# ─────────────────────────────────────────────────────────────────────────────

if [[ $# -eq 0 ]]; then
    usage
    exit 0
fi

while [[ $# -gt 0 ]]; do
    # Every option except --help takes a value; catch a missing one cleanly
    # instead of crashing on an unbound $2 (set -u).
    if [[ "$1" != "--help" && "$1" != "-h" && "$1" != "--version" && ( $# -lt 2 || "$2" == --* ) ]]; then
        echo "ERROR: $1 requires a value." >&2
        exit 1
    fi
    case "$1" in
        # Fastq inputs
        --r1-rep[1-6])  R1_FILES[${1#--r1-rep}]="$2"; ANY_LIB_ARG=1; shift 2 ;;
        --r2-rep[1-6])  R2_FILES[${1#--r2-rep}]="$2"; ANY_LIB_ARG=1; shift 2 ;;
        # Library/biology settings
        --strand)   STRAND="$2";        shift 2 ;;
        --lineage)  BUSCO_LINEAGE="$2"; shift 2 ;;
        --species)  SPECIES="$2";       shift 2 ;;
        --busco-sets) BUSCO_SETS="$2";  shift 2 ;;
        # Resources
        --outdir)   OUTDIR="$2";        shift 2 ;;
        --threads)  THREADS="$2";       shift 2 ;;
        --memory)   MEMORY="$2";        shift 2 ;;
        # Help
        --help|-h)  usage; exit 0 ;;
        --version)  echo "denovo_transcriptome_pipeline ${PIPELINE_VERSION}"; exit 0 ;;
        --r[12]-rep*)
            echo "ERROR: $1 — libraries are numbered 1 to ${MAX_LIBS} (--r1-rep1 … --r2-rep${MAX_LIBS})." >&2
            exit 1 ;;
        *)
            echo "ERROR: Unknown argument: $1" >&2
            echo "       Run with --help for usage information." >&2
            exit 1 ;;
    esac
done

# ─────────────────────────────────────────────────────────────────────────────
#  VALIDATE REQUIRED ARGUMENTS
# ─────────────────────────────────────────────────────────────────────────────

ERRORS=0

# Libraries: at least one; each one needs both R1 and R2, and the files must exist
LIBS=()   # library numbers given, in order
for ((n = 1; n <= MAX_LIBS; n++)); do
    r1="${R1_FILES[n]:-}"
    r2="${R2_FILES[n]:-}"
    [[ -z "$r1" && -z "$r2" ]] && continue
    if [[ -z "$r1" ]]; then
        echo "ERROR: library ${n}: --r2-rep${n} was given but --r1-rep${n} is missing." >&2
        ERRORS=$((ERRORS + 1)); continue
    fi
    if [[ -z "$r2" ]]; then
        echo "ERROR: library ${n}: --r1-rep${n} was given but --r2-rep${n} is missing." >&2
        ERRORS=$((ERRORS + 1)); continue
    fi
    for f in "$r1" "$r2"; do
        if [[ ! -f "$f" ]]; then
            echo "ERROR: library ${n} — file not found: $f" >&2
            ERRORS=$((ERRORS + 1))
        fi
    done
    if [[ "$r1" == "$r2" ]]; then
        echo "ERROR: library ${n}: R1 and R2 are the same file: $r1" >&2
        ERRORS=$((ERRORS + 1))
    fi
    LIBS+=("$n")
done
if [[ $ANY_LIB_ARG -eq 0 ]]; then
    echo "ERROR: no input reads. Give at least --r1-rep1 and --r2-rep1." >&2
    ERRORS=$((ERRORS + 1))
fi

# Validate --strand
if [[ -z "$STRAND" ]]; then
    echo "ERROR: --strand is required. Use RF, FR, or no." >&2
    ERRORS=$((ERRORS + 1))
elif [[ "$STRAND" != "RF" && "$STRAND" != "FR" && "$STRAND" != "no" ]]; then
    echo "ERROR: --strand must be RF, FR, or no (got: '$STRAND')." >&2
    ERRORS=$((ERRORS + 1))
fi

# Validate --lineage
if [[ -z "$BUSCO_LINEAGE" ]]; then
    echo "ERROR: --lineage is required. Provide a BUSCO lineage name or 'skip'." >&2
    ERRORS=$((ERRORS + 1))
fi

# Validate --busco-sets
if [[ "$BUSCO_SETS" != "all" && "$BUSCO_SETS" != "final" ]]; then
    echo "ERROR: --busco-sets must be 'all' or 'final' (got: '$BUSCO_SETS')." >&2
    ERRORS=$((ERRORS + 1))
fi

# Validate --species (it becomes part of every transcript ID)
if [[ -n "$SPECIES" && ! "$SPECIES" =~ ^[A-Za-z][A-Za-z0-9_]*$ ]]; then
    echo "ERROR: --species may contain only letters, digits and underscores," >&2
    echo "       starting with a letter (got: '$SPECIES'). Example: Planococcus_citri" >&2
    ERRORS=$((ERRORS + 1))
fi

# Validate numeric arguments
if ! [[ "$THREADS" =~ ^[1-9][0-9]*$ ]]; then
    echo "ERROR: --threads must be a positive integer (got: '$THREADS')." >&2
    ERRORS=$((ERRORS + 1))
fi
if ! [[ "$MEMORY" =~ ^[1-9][0-9]*$ ]]; then
    echo "ERROR: --memory must be a positive integer in GB (got: '$MEMORY')." >&2
    ERRORS=$((ERRORS + 1))
fi

if [[ $ERRORS -gt 0 ]]; then
    echo "" >&2
    echo "Found ${ERRORS} error(s). Run with --help for usage information." >&2
    exit 1
fi

# Folder of this script (assembly_report.py is expected next to it)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"

# Use absolute paths from here on. Step 4 works inside the EvidentialGene
# folder, and relative paths (including the log file) would stop resolving.
abspath() { (cd "$(dirname "$1")" && echo "$(pwd -P)/$(basename "$1")"); }
mkdir -p "$OUTDIR"
OUTDIR="$(cd "$OUTDIR" && pwd -P)"
for n in "${LIBS[@]}"; do
    R1_FILES[n]="$(abspath "${R1_FILES[n]}")"
    R2_FILES[n]="$(abspath "${R2_FILES[n]}")"
done
N_LIBS=${#LIBS[@]}

# ─────────────────────────────────────────────────────────────────────────────
#  HELPER FUNCTIONS
# ─────────────────────────────────────────────────────────────────────────────

LOGFILE="${OUTDIR}/pipeline.log"

log() {
    echo -e "\n[$(date '+%Y-%m-%d %H:%M:%S')] === $* ===" | tee -a "$LOGFILE"
}

die() {
    echo -e "\n[$(date '+%Y-%m-%d %H:%M:%S')] ERROR: $*" | tee -a "$LOGFILE" >&2
    exit 1
}

check_tool() {
    local bin="$1"
    if ! command -v "$bin" &>/dev/null; then
        echo "ERROR: '${bin}' not found in PATH. Activate the environment first:" >&2
        echo "       mamba activate transcriptome_assembly" >&2
        return 1
    fi
}

# ─────────────────────────────────────────────────────────────────────────────
#  SETUP
# ─────────────────────────────────────────────────────────────────────────────

# The set of libraries is recorded in the output folder. Resuming with a
# different set would silently reuse assemblies built from the old reads, so
# stop instead.
LIB_RECORD="${OUTDIR}/input_libraries.tsv"
LIB_RECORD_NEW="$(for n in "${LIBS[@]}"; do
    printf 'rep%s\t%s\t%s\n' "$n" "$(basename "${R1_FILES[n]}")" "$(basename "${R2_FILES[n]}")"
done)"
if [[ -s "$LIB_RECORD" ]]; then
    if [[ "$(cat "$LIB_RECORD")" != "$LIB_RECORD_NEW" ]]; then
        echo "" >&2
        echo "ERROR: ${OUTDIR} was started with a different set of input libraries:" >&2
        sed 's/^/         /' "$LIB_RECORD" >&2
        echo "       Use a new --outdir for the new set of libraries (or delete the old folder)." >&2
        exit 1
    fi
else
    echo "$LIB_RECORD_NEW" > "$LIB_RECORD"
fi

mkdir -p "${OUTDIR}"/{01_fastp,02_trinity,03_rnaspades,04_evidentialgene,05_qc}

log "Pipeline started"
{
    echo "  Libraries      : ${N_LIBS}"
    for n in "${LIBS[@]}"; do
        echo "  Library ${n} R1   : ${R1_FILES[n]}"
        echo "  Library ${n} R2   : ${R2_FILES[n]}"
    done
    echo "  Strand         : ${STRAND}"
    echo "  BUSCO lineage  : ${BUSCO_LINEAGE}"
    echo "  Species        : ${SPECIES:-(none)}"
    echo "  BUSCO sets     : ${BUSCO_SETS}"
    echo "  Output dir     : ${OUTDIR}"
    echo "  Threads        : ${THREADS}"
    echo "  Memory         : ${MEMORY} GB"
} | tee -a "$LOGFILE"

# Required tools: stop now rather than fail hours into the run.
MISSING_TOOLS=0
for t in "$FASTP" "$TRINITY" "$RNASPADES" "$TR2AACDS" "$SEQKIT"; do
    check_tool "$t" || MISSING_TOOLS=$((MISSING_TOOLS + 1))
done
if [[ "$BUSCO_LINEAGE" != "skip" ]]; then
    check_tool "$BUSCO_BIN" || MISSING_TOOLS=$((MISSING_TOOLS + 1))
fi
[[ $MISSING_TOOLS -eq 0 ]] || die "${MISSING_TOOLS} required tool(s) missing (see above)."
if [[ ! -f "${SCRIPT_DIR}/assembly_report.py" ]]; then
    log "  WARNING: assembly_report.py not found next to this script; the run will"
    log "           finish without the HTML report. Copy it to ${SCRIPT_DIR}/"
fi

# Trinity 2.15 runs salmon as its final step and passes --minAssignedFrags,
# which salmon 2.x rejects: Trinity would crash only after hours of assembly.
# Check now. (Skipped if the Trinity assembly already exists.)
if [[ -z "$(find "${OUTDIR}" -maxdepth 2 -name '*Trinity.fasta' -size +0 2>/dev/null | head -1)" ]]; then
    if ! command -v salmon &>/dev/null; then
        die "salmon not found in PATH; Trinity needs it. Activate the environment first."
    fi
    SALMON_VER=$(salmon --version 2>&1 | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' | head -1)
    TRINITY_VER=$(${TRINITY} --version 2>&1 | grep -oE 'v[0-9]+\.[0-9]+' | head -1)
    if [[ "${SALMON_VER%%.*}" =~ ^[0-9]+$ && "${SALMON_VER%%.*}" -ge 2 && "$TRINITY_VER" == "v2.15" ]]; then
        die "salmon ${SALMON_VER} is not compatible with Trinity ${TRINITY_VER} (it needs salmon 1.x).
       Fix the environment:  bash setup_environment.sh --update"
    fi
fi

# ─────────────────────────────────────────────────────────────────────────────
#  STEP 1 — QUALITY TRIMMING WITH FASTP (per library)
# ─────────────────────────────────────────────────────────────────────────────

log "STEP 1: Quality trimming with fastp"

trim_fastp() {
    local label="$1"
    local r1="$2"
    local r2="$3"
    local outdir="${OUTDIR}/01_fastp/${label}"
    mkdir -p "$outdir"

    # Resume support: fastp writes its JSON report last, so its presence
    # means this library finished.
    if [[ -s "${outdir}/${label}_trimmed_R1.fastq.gz" && \
          -s "${outdir}/${label}_trimmed_R2.fastq.gz" && \
          -s "${outdir}/${label}_fastp.json" ]]; then
        log "  ${label}: trimmed reads already exist, skipping fastp"
        return 0
    fi

    log "  Trimming ${label}"

    ${FASTP} \
        --in1  "$r1" \
        --in2  "$r2" \
        --out1 "${outdir}/${label}_trimmed_R1.fastq.gz" \
        --out2 "${outdir}/${label}_trimmed_R2.fastq.gz" \
        --json "${outdir}/${label}_fastp.json" \
        --html "${outdir}/${label}_fastp.html" \
        --thread "$THREADS" \
        --detect_adapter_for_pe \
        --correction \
        --cut_tail \
        --cut_window_size 4 \
        --cut_mean_quality 20 \
        --length_required 50 \
        --low_complexity_filter \
        --complexity_threshold 30 \
        --overrepresentation_analysis \
        2>&1 | tee -a "$LOGFILE"
}

TRIM_R1=()   # TRIM_R1[N] = trimmed R1 of library N
TRIM_R2=()
for n in "${LIBS[@]}"; do
    trim_fastp "rep${n}" "${R1_FILES[n]}" "${R2_FILES[n]}"
    TRIM_R1[n]="${OUTDIR}/01_fastp/rep${n}/rep${n}_trimmed_R1.fastq.gz"
    TRIM_R2[n]="${OUTDIR}/01_fastp/rep${n}/rep${n}_trimmed_R2.fastq.gz"
done

log "STEP 1 complete. Trimmed reads in ${OUTDIR}/01_fastp/"

# ─────────────────────────────────────────────────────────────────────────────
#  STEP 2 — DE NOVO ASSEMBLY WITH TRINITY
# ─────────────────────────────────────────────────────────────────────────────

log "STEP 2: De novo assembly with Trinity ($([[ $N_LIBS -eq 1 ]] && echo "1 library" || echo "${N_LIBS} libraries combined"))"

TRINITY_OUTDIR="${OUTDIR}/02_trinity"

# Build Trinity --samples_file (tab-separated: condition  replicate  R1  R2)
SAMPLES_FILE="${OUTDIR}/trinity_samples.txt"
for n in "${LIBS[@]}"; do
    printf 'sample\trep%s\t%s\t%s\n' "$n" "${TRIM_R1[n]}" "${TRIM_R2[n]}"
done > "$SAMPLES_FILE"

# Map --strand to Trinity's --SS_lib_type
TRINITY_STRAND_OPT=()
if [[ "$STRAND" != "no" ]]; then
    TRINITY_STRAND_OPT=(--SS_lib_type "$STRAND")
fi

find_trinity_fasta() {
    # With --full_cleanup Trinity writes <outdir>.Trinity.fasta next to the
    # output folder; without it, <outdir>/Trinity.fasta
    if   [[ -s "${TRINITY_OUTDIR}.Trinity.fasta" ]]; then echo "${TRINITY_OUTDIR}.Trinity.fasta"
    elif [[ -s "${TRINITY_OUTDIR}/Trinity.fasta"  ]]; then echo "${TRINITY_OUTDIR}/Trinity.fasta"
    fi
}

TRINITY_FASTA="$(find_trinity_fasta)"

if [[ -n "$TRINITY_FASTA" ]]; then
    log "  Trinity assembly already exists, skipping Trinity"
else
    # Trinity's in-silico read normalization is on by default (the old
    # --normalize_reads flag is a no-op), so it is not passed here.
    ${TRINITY} \
        --seqType fq \
        --samples_file "$SAMPLES_FILE" \
        --max_memory "${MEMORY}G" \
        --CPU "$THREADS" \
        --output "$TRINITY_OUTDIR" \
        --full_cleanup \
        ${TRINITY_STRAND_OPT[@]+"${TRINITY_STRAND_OPT[@]}"} \
        2>&1 | tee -a "$LOGFILE"

    TRINITY_FASTA="$(find_trinity_fasta)"
    [[ -n "$TRINITY_FASTA" ]] || die "Trinity finished but no Trinity.fasta was found under ${OUTDIR}."
fi
log "Trinity assembly: ${TRINITY_FASTA}"

# ─────────────────────────────────────────────────────────────────────────────
#  STEP 3 — DE NOVO ASSEMBLY WITH rnaSPAdes
# ─────────────────────────────────────────────────────────────────────────────

log "STEP 3: De novo assembly with rnaSPAdes ($([[ $N_LIBS -eq 1 ]] && echo "1 library" || echo "${N_LIBS} libraries combined"))"

SPADES_OUTDIR="${OUTDIR}/03_rnaspades"

# Map --strand to SPAdes --ss flag
SPADES_STRAND_OPT=()
if [[ "$STRAND" == "RF" ]]; then
    SPADES_STRAND_OPT=(--ss rf)
elif [[ "$STRAND" == "FR" ]]; then
    SPADES_STRAND_OPT=(--ss fr)
fi

SPADES_FASTA="${SPADES_OUTDIR}/transcripts.fasta"

if [[ -s "$SPADES_FASTA" ]]; then
    log "  rnaSPAdes assembly already exists, skipping rnaSPAdes"
else
    # -1/-2 take a single file each (comma-separated lists are NOT accepted).
    # The rnaSPAdes manual recommends supplying replicates made with the same
    # protocol as ONE library (with several strand-specific libraries only
    # the first determines transcript strand), so we concatenate them.
    # Concatenated .gz files are valid gzip; R1 and R2 use the same library
    # order so read pairing is preserved.
    MERGED_R1="${OUTDIR}/01_fastp/all_reps_trimmed_R1.fastq.gz"
    MERGED_R2="${OUTDIR}/01_fastp/all_reps_trimmed_R2.fastq.gz"

    if [[ $N_LIBS -eq 1 ]]; then
        # One library: use its trimmed reads directly.
        SPADES_IN1="${TRIM_R1[${LIBS[0]}]}"
        SPADES_IN2="${TRIM_R2[${LIBS[0]}]}"
    else
        log "  Concatenating the ${N_LIBS} libraries into one R1 and one R2 file"
        for n in "${LIBS[@]}"; do cat "${TRIM_R1[n]}"; done > "$MERGED_R1"
        for n in "${LIBS[@]}"; do cat "${TRIM_R2[n]}"; done > "$MERGED_R2"
        SPADES_IN1="$MERGED_R1"
        SPADES_IN2="$MERGED_R2"
    fi

    ${RNASPADES} \
        -1 "$SPADES_IN1" \
        -2 "$SPADES_IN2" \
        -o "$SPADES_OUTDIR" \
        -t "$THREADS" \
        -m "$MEMORY" \
        ${SPADES_STRAND_OPT[@]+"${SPADES_STRAND_OPT[@]}"} \
        2>&1 | tee -a "$LOGFILE"

    [[ -s "$SPADES_FASTA" ]] || die "rnaSPAdes finished but ${SPADES_FASTA} was not found."

    # The merged files (several libraries only) duplicate the trimmed reads;
    # free the disk space.
    rm -f "$MERGED_R1" "$MERGED_R2"
fi
log "rnaSPAdes assembly: ${SPADES_FASTA}"

# ─────────────────────────────────────────────────────────────────────────────
#  STEP 4 — MERGE ASSEMBLIES AND REDUCE REDUNDANCY WITH EvidentialGene
# ─────────────────────────────────────────────────────────────────────────────

log "STEP 4: Merging assemblies and running EvidentialGene (tr2aacds)"

EVIGENE_OUTDIR="${OUTDIR}/04_evidentialgene"
COMBINED_FASTA="${EVIGENE_OUTDIR}/combined_assemblies.fasta"
EVIGENE_OKAY="${EVIGENE_OUTDIR}/okayset/combined_assemblies.okay.mrna"
mkdir -p "$EVIGENE_OUTDIR"

if [[ -s "$EVIGENE_OKAY" ]]; then
    log "  EvidentialGene output already exists, skipping tr2aacds"
else
    log "  Concatenating Trinity and rnaSPAdes assemblies"

    # Prefix each ID with its assembler so the origin stays traceable
    # (EvidentialGene keeps the original ID in the oid= field).
    awk '/^>/{print ">Trinity_" substr($0,2); next} {print}' "$TRINITY_FASTA" \
        > "$COMBINED_FASTA"
    awk '/^>/{print ">rnaSPAdes_" substr($0,2); next} {print}' "$SPADES_FASTA" \
        >> "$COMBINED_FASTA"

    log "  Combined FASTA: ${COMBINED_FASTA}"
    log "  Pre-EvidentialGene assembly stats:"
    ${SEQKIT} stats -a "$COMBINED_FASTA" | tee -a "$LOGFILE"

    TR2AACDS_SPECIES_OPT=()
    if [[ -n "$SPECIES" ]]; then
        TR2AACDS_SPECIES_OPT=(-species "$SPECIES")
    fi

    log "  Running tr2aacds (this may take a while)..."
    # Run in a subshell so the cd does not leak into the rest of the script.
    (
        cd "$EVIGENE_OUTDIR"
        ${TR2AACDS} \
            -mrnaseq combined_assemblies.fasta \
            -NCPU "$THREADS" \
            -MAXMEM "${MEMORY}000" \
            ${TR2AACDS_SPECIES_OPT[@]+"${TR2AACDS_SPECIES_OPT[@]}"}
    ) 2>&1 | tee -a "$LOGFILE"

    [[ -s "$EVIGENE_OKAY" ]] || \
        die "tr2aacds finished but ${EVIGENE_OKAY} was not found. Check the log and ${EVIGENE_OUTDIR}/."
fi

# ── Final output files ──
FINAL_FASTA="${OUTDIR}/final_transcriptome.fasta"
FINAL_MAIN="${OUTDIR}/final_transcriptome.main_isoforms.fasta"
FINAL_AA="${OUTDIR}/final_proteins.faa"
FINAL_CDS="${OUTDIR}/final_cds.fasta"

cp "$EVIGENE_OKAY" "$FINAL_FASTA"
for ext in aa cds; do
    src="${EVIGENE_OUTDIR}/okayset/combined_assemblies.okay.${ext}"
    dst="$FINAL_AA"; [[ "$ext" == "cds" ]] && dst="$FINAL_CDS"
    if [[ -s "$src" ]]; then
        cp "$src" "$dst"
    else
        log "  WARNING: ${src} not found; ${dst} not written"
    fi
done

# Main isoform of each gene: EvidentialGene IDs end in t1 (t2, t3... are
# alternative isoforms of the same gene).
awk '/^>/{split(substr($0,2), a, /[ \t]/); keep = (a[1] ~ /t1$/)} keep' \
    "$FINAL_FASTA" > "$FINAL_MAIN"

N_ALL=$(grep -c '^>' "$FINAL_FASTA" || true)
N_MAIN=$(grep -c '^>' "$FINAL_MAIN" || true)
[[ "$N_MAIN" -gt 0 ]] || die "No main isoforms (IDs ending in t1) found in ${FINAL_FASTA}."

log "  Final transcriptome: ${FINAL_FASTA} (${N_ALL} transcripts)"
log "  Main isoforms:       ${FINAL_MAIN} (${N_MAIN} genes)"

# ─────────────────────────────────────────────────────────────────────────────
#  STEP 5 — QUALITY ASSESSMENT
# ─────────────────────────────────────────────────────────────────────────────

log "STEP 5: Quality assessment"

QC_DIR="${OUTDIR}/05_qc"

# -- 5a. seqkit stats on every assembly --
log "  Assembly statistics (seqkit stats)"
${SEQKIT} stats -a -T \
    "$TRINITY_FASTA" "$SPADES_FASTA" "$FINAL_FASTA" "$FINAL_MAIN" \
    > "${QC_DIR}/assembly_stats.tsv"
${SEQKIT} stats -a \
    "$TRINITY_FASTA" "$SPADES_FASTA" "$FINAL_FASTA" "$FINAL_MAIN" \
    | tee "${QC_DIR}/assembly_stats.txt" | tee -a "$LOGFILE"

# -- 5b. BUSCO completeness on every assembly --
# Sets (folder names in 05_qc/):
#   busco_trinity, busco_rnaspades  raw assemblies (several isoforms per gene,
#                                   so "Duplicated" is expected to be high)
#   busco_main_isoforms             one transcript per gene: the fairest estimate
#   busco_evigene_all               the full EvidentialGene set
# --busco-sets final runs only the last two (saves time on large assemblies).
BUSCO_DL="${OUTDIR}/busco_downloads"   # lineage data, reused by every run

busco_summary_exists() {
    compgen -G "${QC_DIR}/$1/short_summary*.txt" > /dev/null
}

run_busco_one() {
    # $1 = label for the log, $2 = input FASTA, $3 = run name (folder)
    local label="$1" input="$2" name="$3"
    if busco_summary_exists "$name"; then
        log "  BUSCO ${label}: results already exist, skipping"
        return 0
    fi
    log "  Running BUSCO on ${label} (lineage: ${BUSCO_LINEAGE})"
    # -f lets a retry reuse the same run folder.
    local common=(-i "$input" -o "$name" --out_path "$QC_DIR" -m transcriptome
                  -l "$BUSCO_LINEAGE" -c "$THREADS" -f --download_path "$BUSCO_DL")
    # Try offline first (lineage already downloaded); if that fails, let BUSCO
    # download the lineage.
    if ! ${BUSCO_BIN} "${common[@]}" --offline 2>&1 | tee -a "$LOGFILE"; then
        log "  BUSCO offline run failed; retrying with lineage download"
        ${BUSCO_BIN} "${common[@]}" 2>&1 | tee -a "$LOGFILE" || true
    fi
    if busco_summary_exists "$name"; then
        grep -hE "C:[0-9.]+%" "${QC_DIR}/${name}"/short_summary*.txt | head -1 \
            | sed -e "s|^[[:space:]]*|  ${label}: |" -e "s|[[:space:]]*$||" | tee -a "$LOGFILE" || true
    else
        log "  WARNING: BUSCO did not produce a summary for ${label}. Check the"
        log "           lineage name (busco --list-datasets) and ${QC_DIR}/${name}/"
    fi
}

if [[ "$BUSCO_LINEAGE" == "skip" ]]; then
    log "  BUSCO skipped (--lineage skip)"
else
    if [[ "$BUSCO_SETS" == "all" ]]; then
        run_busco_one "Trinity"   "$TRINITY_FASTA" "busco_trinity"
        run_busco_one "rnaSPAdes" "$SPADES_FASTA"  "busco_rnaspades"
    fi
    run_busco_one "EvidentialGene main isoforms" "$FINAL_MAIN"  "busco_main_isoforms"
    run_busco_one "EvidentialGene all isoforms"  "$FINAL_FASTA" "busco_evigene_all"
fi

# -- 5c. Run details for the report (parameters and tool versions) --
tool_version() {
    # First line that contains a version-like number; "-" if not available.
    local v
    v=$("$@" 2>&1 | grep -m1 -oE '[vV]?[0-9]+\.[0-9]+(\.[0-9]+)?[A-Za-z0-9.-]*' || true)
    echo "${v:--}"
}
{
    printf 'Run date\t%s\n'          "$(date '+%Y-%m-%d %H:%M')"
    printf 'Pipeline\t%s\n'          "$(basename "$0") ${PIPELINE_VERSION}"
    printf 'Species\t%s\n'           "${SPECIES:-(none)}"
    printf 'Library strand\t%s\n'    "$STRAND"
    printf 'BUSCO lineage\t%s\n'     "$BUSCO_LINEAGE"
    printf 'BUSCO sets\t%s\n'        "$BUSCO_SETS"
    printf 'Threads / memory\t%s / %s GB\n' "$THREADS" "$MEMORY"
    printf 'Libraries\t%s\n'         "$N_LIBS"
    for n in "${LIBS[@]}"; do
        printf 'Library %s\t%s  %s\n' "$n" "$(basename "${R1_FILES[n]}")" "$(basename "${R2_FILES[n]}")"
    done
    printf 'fastp\t%s\n'             "$(tool_version ${FASTP} --version)"
    printf 'Trinity\t%s\n'           "$(tool_version ${TRINITY} --version)"
    printf 'SPAdes (rnaSPAdes)\t%s\n' "$(tool_version ${RNASPADES} --version)"
    printf 'salmon\t%s\n'            "$(tool_version salmon --version)"
    printf 'EvidentialGene\t%s\n'    "$(tool_version ${TR2AACDS} 2>&1)"
    printf 'seqkit\t%s\n'            "$(tool_version ${SEQKIT} version)"
    if [[ "$BUSCO_LINEAGE" != "skip" ]]; then
        printf 'BUSCO\t%s\n'         "$(tool_version ${BUSCO_BIN} --version)"
    fi
} > "${QC_DIR}/run_info.tsv"

# -- 5d. HTML report --
REPORT_HTML="${OUTDIR}/assembly_report.html"
REPORT_SCRIPT="${SCRIPT_DIR}/assembly_report.py"
if [[ ! -f "$REPORT_SCRIPT" ]]; then
    log "  WARNING: ${REPORT_SCRIPT} not found; HTML report not written."
    log "           Keep assembly_report.py in the same folder as this script."
    REPORT_HTML=""
else
    log "  Writing HTML report"
    if ! python3 "$REPORT_SCRIPT" "$OUTDIR" --out "$REPORT_HTML" 2>&1 | tee -a "$LOGFILE"; then
        log "  WARNING: the HTML report could not be written (see the log above)."
        REPORT_HTML=""
    fi
fi

# ─────────────────────────────────────────────────────────────────────────────
#  SUMMARY
# ─────────────────────────────────────────────────────────────────────────────

log "PIPELINE COMPLETE"

cat <<EOF | tee -a "$LOGFILE"

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
  PIPELINE SUMMARY
━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
  Trimmed reads     → ${OUTDIR}/01_fastp/
  Trinity           → ${TRINITY_FASTA}
  rnaSPAdes         → ${SPADES_FASTA}
  EvidentialGene    → ${EVIGENE_OUTDIR}/okayset/
  Final assembly    → ${FINAL_FASTA}  (${N_ALL} transcripts)
  Main isoforms     → ${FINAL_MAIN}  (${N_MAIN} genes)
  Proteins / CDS    → ${FINAL_AA} / ${FINAL_CDS}
  QC files          → ${QC_DIR}/
  HTML report       → ${REPORT_HTML:-(not written)}
  Pipeline log      → ${LOGFILE}
━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

EOF
