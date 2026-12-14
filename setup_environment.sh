#!/usr/bin/env bash
# =============================================================================
#  ENVIRONMENT SETUP SCRIPT
#  Creates (or repairs) the conda/mamba environment for the de novo
#  transcriptome pipeline and makes EvidentialGene's tr2aacds.pl available.
#
#  All tools, including EvidentialGene ("evigene"), come from conda-forge and
#  Bioconda. No manual downloads and no pip packages are needed.
#
#  USAGE:
#    bash setup_environment.sh              # create env, or repair if it exists
#    bash setup_environment.sh --conda      # force conda instead of mamba
#    bash setup_environment.sh --update     # add/upgrade packages to match the YAML
#    bash setup_environment.sh --recreate   # delete the env and rebuild it cleanly
#                                           # (use this if --update fails)
# =============================================================================

set -uo pipefail

ENV_NAME="transcriptome_assembly"
ENV_FILE="transcriptome_env.yml"

USE_CONDA=false
UPDATE=false
RECREATE=false
for arg in "$@"; do
    case "$arg" in
        --conda)    USE_CONDA=true ;;
        --update)   UPDATE=true ;;
        --recreate) RECREATE=true ;;
        *) echo "Unknown option: $arg" >&2; exit 1 ;;
    esac
done
if $UPDATE && $RECREATE; then
    echo "ERROR: use either --update or --recreate, not both." >&2
    exit 1
fi

# ── Choose installer ──────────────────────────────────────────────────────────
if $USE_CONDA; then
    PKG_MGR="conda"
elif command -v mamba &>/dev/null; then
    PKG_MGR="mamba"
elif command -v conda &>/dev/null; then
    echo "mamba not found; falling back to conda (slower)."
    PKG_MGR="conda"
else
    echo "ERROR: Neither mamba nor conda found. Install Miniforge first:" >&2
    echo "  https://github.com/conda-forge/miniforge/releases/latest" >&2
    exit 1
fi
echo "Using package manager: ${PKG_MGR}"

if [[ ! -f "$ENV_FILE" ]]; then
    echo "ERROR: ${ENV_FILE} not found in $(pwd). Run this script from the folder containing it." >&2
    exit 1
fi

# ─────────────────────────────────────────────────────────────────────────────
#  1. CREATE / REPAIR / UPDATE THE ENVIRONMENT
# ─────────────────────────────────────────────────────────────────────────────

env_exists() { conda env list | awk '{print $1}' | grep -qx "${ENV_NAME}"; }

if $RECREATE && env_exists; then
    # Nothing in the environment is user data: the tr2aacds wrapper is
    # recreated below, and BUSCO lineages live in the pipeline's output folder.
    echo "Removing existing environment '${ENV_NAME}' so it can be rebuilt cleanly..."
    ${PKG_MGR} env remove -y -n "${ENV_NAME}" || {
        echo "ERROR: could not remove '${ENV_NAME}'. Try:  conda env remove -n ${ENV_NAME}" >&2
        exit 1; }
fi

if env_exists; then
    if $UPDATE; then
        echo "Updating existing environment '${ENV_NAME}' from ${ENV_FILE}..."
        # No --prune on purpose: with mamba 2, --prune also tries to remove
        # packages that were once installed by name but are not in the YAML
        # (e.g. pip, salmon), even when other packages need them, and the
        # solve fails. Leftover packages are harmless; --recreate removes them.
        ${PKG_MGR} env update -n "${ENV_NAME}" -f "${ENV_FILE}" || {
            echo "ERROR: environment update failed." >&2
            echo "       Rebuild it from scratch instead:  bash $(basename "$0") --recreate" >&2
            exit 1; }
    else
        # Environment exists (e.g. from an earlier, partially failed run):
        # just make sure the packages that were previously missing are present.
        # Use --update to fully re-sync it with the YAML instead.
        echo "Environment '${ENV_NAME}' already exists. Installing any missing packages..."
        # --override-channels: ignore channels from ~/.condarc (e.g. "defaults"),
        # and use the same order as the YAML (conda-forge first).
        ${PKG_MGR} install -y -n "${ENV_NAME}" --override-channels \
            -c conda-forge -c bioconda evigene || {
            echo "ERROR: could not install evigene." >&2; exit 1; }
    fi
else
    echo "Creating environment '${ENV_NAME}' from ${ENV_FILE}..."
    # mamba asks "Confirm changes [Y/n]"; -y answers it. (Older conda
    # versions do not accept -y for env create, so it is only added for mamba.)
    CREATE_YES=(); [[ "$PKG_MGR" == "mamba" ]] && CREATE_YES=(-y)
    ${PKG_MGR} env create ${CREATE_YES[@]+"${CREATE_YES[@]}"} -f "${ENV_FILE}" || {
        echo "ERROR: environment creation failed." >&2; exit 1; }
fi

ENV_PREFIX=$(conda env list | awk -v n="${ENV_NAME}" '$1==n {print $NF}')
if [[ -z "$ENV_PREFIX" || ! -d "$ENV_PREFIX" ]]; then
    echo "ERROR: could not determine the prefix of '${ENV_NAME}'." >&2
    exit 1
fi
echo "Environment prefix: ${ENV_PREFIX}"

# ─────────────────────────────────────────────────────────────────────────────
#  2. MAKE tr2aacds.pl AVAILABLE ON PATH
#     The Bioconda "evigene" package keeps its Perl scripts in a nested
#     scripts/ folder, so we add a small wrapper to <env>/bin/.
# ─────────────────────────────────────────────────────────────────────────────

echo ""
echo "Locating EvidentialGene scripts..."

TR2AACDS_PATH=$(find "${ENV_PREFIX}" -name "tr2aacds.pl" \( -type f -o -type l \) 2>/dev/null | head -1)

if [[ -z "$TR2AACDS_PATH" ]]; then
    echo "  WARNING: tr2aacds.pl not found inside ${ENV_PREFIX}." >&2
    echo "  Check that the 'evigene' package installed:  ${PKG_MGR} list -n ${ENV_NAME} evigene" >&2
else
    echo "  Found: ${TR2AACDS_PATH}"
    # Typical layout: <EVIGENEHOME>/scripts/prot/tr2aacds.pl
    EVIGENE_HOME=$(dirname "$(dirname "$(dirname "$TR2AACDS_PATH")")")
    WRAPPER="${ENV_PREFIX}/bin/tr2aacds.pl"

    if [[ -x "$WRAPPER" && ! -L "$WRAPPER" ]] && grep -q EVIGENEHOME "$WRAPPER" 2>/dev/null; then
        echo "  Wrapper already present: ${WRAPPER}"
    else
        cat > "$WRAPPER" <<WRAPPER_EOF
#!/usr/bin/env bash
export EVIGENEHOME="${EVIGENE_HOME}"
exec perl "${TR2AACDS_PATH}" "\$@"
WRAPPER_EOF
        chmod +x "$WRAPPER"
        echo "  Created wrapper: ${WRAPPER}"
    fi
fi

# ─────────────────────────────────────────────────────────────────────────────
#  3. VERIFY TOOLS
# ─────────────────────────────────────────────────────────────────────────────

echo ""
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "  TOOL VERIFICATION"
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"

MISSING=0
check_tool() {
    local label="$1" bin="${ENV_PREFIX}/bin/$2"
    if [[ -x "$bin" ]]; then
        printf "  %-16s OK\n" "$label"
    else
        printf "  %-16s MISSING (%s)\n" "$label" "$2"
        MISSING=$((MISSING + 1))
    fi
}

check_tool "fastp"          fastp
check_tool "Trinity"        Trinity
check_tool "rnaSPAdes"      rnaspades.py
check_tool "BUSCO"          busco
check_tool "seqkit"         seqkit
check_tool "EvidentialGene" tr2aacds.pl
check_tool "blastn"         blastn
check_tool "cd-hit-est"     cd-hit-est
check_tool "exonerate"      exonerate
check_tool "salmon"         salmon

# Trinity 2.15 needs salmon 1.x: salmon 2.x rejects an option Trinity passes
# (--minAssignedFrags) and Trinity would crash at the end of the assembly.
if [[ -x "${ENV_PREFIX}/bin/salmon" ]]; then
    SALMON_VER=$("${ENV_PREFIX}/bin/salmon" --version 2>&1 | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' | head -1)
    if [[ "${SALMON_VER%%.*}" =~ ^[0-9]+$ && "${SALMON_VER%%.*}" -ge 2 ]]; then
        printf "  %-16s WRONG VERSION (%s; Trinity 2.15 needs 1.x)\n" "salmon version" "$SALMON_VER"
        echo "                   Fix: bash $(basename "$0") --update" >&2
        MISSING=$((MISSING + 1))
    else
        printf "  %-16s %s\n" "salmon version" "${SALMON_VER:-unknown}"
    fi
fi

echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"

if [[ $MISSING -gt 0 ]]; then
    echo "  ${MISSING} problem(s) found. See messages above." >&2
else
    echo "  All tools found."
fi

cat <<EOF

  Next steps:

    mamba activate ${ENV_NAME}
    busco --list-datasets        # check the exact lineage names your BUSCO version offers
    bash denovo_transcriptome_pipeline.sh --help

EOF
