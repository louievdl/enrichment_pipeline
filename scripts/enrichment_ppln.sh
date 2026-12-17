#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  enrichment_ppln.sh -t TT_XLSX -o ORGANISM [options]

Required:
  -t FILE   Excel workbook containing differential-expression sheets ending in
            _gene_table or _TT.
  -o NAME   Organism: human, mouse, Xlaevis, Xtropicalis, Calbicans, or rice.

Options:
  -s NAME   Gene-symbol column [symbol]
  -f NAME   Log2-fold-change column [logFC]
  -F VALUE  Absolute log2-fold-change threshold [0.0]
  -q NAME   Adjusted-p/FDR column [padj]
  -Q VALUE  Gene and category FDR threshold [0.05]
  -r NAME   Ranking column for GSEA [empty; disables ranked analyses]
  -v INT    Minimum category/gene overlap [3]
  -C TEXT   Comma-separated MSigDB collections [C2,C5,H]
  -c INT    Maximum categories/hill plots [50]
  -O FILE   Enrichment PDF filename stub [../results/enrichment/enr_.pdf]
  -U FILE   Optional user-defined gene-list file [empty]
  -h        Show help

The output directory must not already exist. This preserves the pipeline's
original safeguard against overwriting enrichment results.
USAGE
}

TT_XLSX=''
SYMBOL_COL='symbol'
RANKING_COL=''
LFC_COL='logFC'
PADJ_COL='padj'
LFC_THRESHOLD='0.0'
MIN_OVERLAP='3'
MSIG_CATEGORIES='C2,C5,H'
MAX_PLOT_CATEGORIES='50'
FDR_THRESHOLD='0.05'
ORGANISM=''
ENR_PDF='../results/enrichment/enr_.pdf'
USER_GENE_LISTS_FILE=''
SHOW_HELP=0

while getopts ':t:s:f:F:q:Q:r:v:C:c:o:O:U:h' option; do
  case "$option" in
    t) TT_XLSX=$OPTARG ;;
    s) SYMBOL_COL=$OPTARG ;;
    f) LFC_COL=$OPTARG ;;
    F) LFC_THRESHOLD=$OPTARG ;;
    q) PADJ_COL=$OPTARG ;;
    Q) FDR_THRESHOLD=$OPTARG ;;
    r) RANKING_COL=$OPTARG ;;
    v) MIN_OVERLAP=$OPTARG ;;
    C) MSIG_CATEGORIES=$OPTARG ;;
    c) MAX_PLOT_CATEGORIES=$OPTARG ;;
    o) ORGANISM=$OPTARG ;;
    O) ENR_PDF=$OPTARG ;;
    U) USER_GENE_LISTS_FILE=$OPTARG ;;
    h) SHOW_HELP=1 ;;
    :) printf 'Option -%s requires an argument.\n' "$OPTARG" >&2; usage >&2; exit 64 ;;
    \?) printf 'Unknown option: -%s\n' "$OPTARG" >&2; usage >&2; exit 64 ;;
  esac
done
shift $((OPTIND - 1))
if (( $# != 0 )); then
  printf 'Unexpected positional argument(s): %s\n' "$*" >&2
  usage >&2
  exit 64
fi
if (( SHOW_HELP )); then usage; exit 0; fi

if [[ -z "$TT_XLSX" ]]; then printf 'The -t workbook argument is required.\n' >&2; usage >&2; exit 64; fi
if [[ -z "$ORGANISM" ]]; then printf 'The -o organism argument is required.\n' >&2; usage >&2; exit 64; fi
if [[ ! -f "$TT_XLSX" ]]; then printf 'Workbook not found: %s\n' "$TT_XLSX" >&2; exit 66; fi
TT_XLSX=$(realpath "$TT_XLSX")
if [[ -n "$USER_GENE_LISTS_FILE" ]]; then
  if [[ ! -f "$USER_GENE_LISTS_FILE" ]]; then printf 'User gene-list file not found: %s\n' "$USER_GENE_LISTS_FILE" >&2; exit 66; fi
  USER_GENE_LISTS_FILE=$(realpath "$USER_GENE_LISTS_FILE")
fi

validate_number() {
  local value=$1 name=$2
  if ! awk -v x="$value" 'BEGIN { exit !(x ~ /^[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/) }'; then
    printf '%s must be numeric; received %q.\n' "$name" "$value" >&2; exit 65
  fi
}
validate_number "$LFC_THRESHOLD" 'LFC threshold'
if ! awk -v x="$LFC_THRESHOLD" 'BEGIN { exit !(x >= 0) }'; then printf 'LFC threshold must be non-negative.\n' >&2; exit 65; fi
validate_number "$FDR_THRESHOLD" 'FDR threshold'
if ! awk -v x="$FDR_THRESHOLD" 'BEGIN { exit !(x > 0 && x <= 1) }'; then printf 'FDR threshold must lie in (0, 1].\n' >&2; exit 65; fi
[[ "$MIN_OVERLAP" =~ ^[1-9][0-9]*$ ]] || { printf 'Minimum overlap must be a positive integer.\n' >&2; exit 65; }
[[ "$MAX_PLOT_CATEGORIES" =~ ^[1-9][0-9]*$ ]] || { printf 'Maximum plot categories must be a positive integer.\n' >&2; exit 65; }
[[ -n "$SYMBOL_COL" && -n "$LFC_COL" && -n "$PADJ_COL" ]] || { printf 'Symbol, LFC and FDR column names must be non-empty.\n' >&2; exit 65; }

case "$ORGANISM" in
  human)
    ORG_DB='org.Hs.eg.db'; ORG_DB_KEYTYPE='SYMBOL'; NCBI_KEY='ENTREZID'; MSIG_SPECIES='human'; KEGG_ORGANISM='hsa' ;;
  mouse)
    ORG_DB='org.Mm.eg.db'; ORG_DB_KEYTYPE='SYMBOL'; NCBI_KEY='ENTREZID'; MSIG_SPECIES='mouse'; KEGG_ORGANISM='mmu' ;;
  Xlaevis)
    ORG_DB='org.Xl.eg.db'; ORG_DB_KEYTYPE='SYMBOL'; NCBI_KEY='ENTREZID'; MSIG_SPECIES='x'; KEGG_ORGANISM='xla' ;;
  Xtropicalis)
    ORG_DB='org.Xtropicalis.eg.db'; ORG_DB_KEYTYPE='SYMBOL'; NCBI_KEY='GID'; MSIG_SPECIES='Xenopus tropicalis'; KEGG_ORGANISM='xtr' ;;
  Calbicans)
    ORG_DB='org.Calbicans.eg.db'; ORG_DB_KEYTYPE='GID'; NCBI_KEY='GID'; MSIG_SPECIES='x'; KEGG_ORGANISM='cal' ;;
  rice)
    ORG_DB='org.Osativa.eg.db'; ORG_DB_KEYTYPE='SYMBOL'; NCBI_KEY='GID'; MSIG_SPECIES='x'; KEGG_ORGANISM='osa' ;;
  *)
    printf 'Unsupported organism %q. Choose human, mouse, Xlaevis, Xtropicalis, Calbicans, or rice.\n' "$ORGANISM" >&2
    exit 65 ;;
esac

OUTPUT_DIR=$(dirname -- "$ENR_PDF")
if [[ -e "$OUTPUT_DIR" ]]; then
  printf 'Enrichment output directory already exists; refusing to overwrite: %s\n' "$OUTPUT_DIR" >&2
  exit 73
fi
mkdir -p -- "$OUTPUT_DIR"
OUTPUT_DIR=$(realpath "$OUTPUT_DIR")
ENR_PDF="${OUTPUT_DIR}/$(basename -- "$ENR_PDF")"

PPLN_SCRIPT_DIR=$(realpath "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")")
PPLN_PARENT_DIR=$(realpath "${PPLN_SCRIPT_DIR}/../..")
IMAGE_PATH="${PPLN_PARENT_DIR}/images/louievdl_rstudio_450l.sif"
R_LIBPATHS="${PPLN_PARENT_DIR}/R4.5s"
PROJ_SCRIPT_DIR=$(pwd -P)
RUN_OUTPUT_DIR="${PROJ_SCRIPT_DIR}/run_outputs"
RUN_SCRIPT="${PPLN_SCRIPT_DIR}/run_enrichments.sh"

for required_path in "$IMAGE_PATH" "$R_LIBPATHS" "$RUN_SCRIPT"; do
  if [[ ! -e "$required_path" ]]; then printf 'Required pipeline resource not found: %s\n' "$required_path" >&2; exit 66; fi
done
mkdir -p -- "$RUN_OUTPUT_DIR"

CONFIG_OUT_FILE="${OUTPUT_DIR}/config_variables_$(date +'%Y%m%d_%H%M%S').txt"
write_config() { printf '%s=%s\n' "$1" "$2" >> "$CONFIG_OUT_FILE"; }
write_config PPLN_SCRIPT_DIR "$PPLN_SCRIPT_DIR"
write_config PPLN_PARENT_DIR "$PPLN_PARENT_DIR"
write_config IMAGE_PATH "$IMAGE_PATH"
write_config R_LIBPATHS "$R_LIBPATHS"
write_config PROJ_SCRIPT_DIR "$PROJ_SCRIPT_DIR"
write_config TT_XLSX "$TT_XLSX"
write_config SYMBOL_COL "$SYMBOL_COL"
write_config LFC_COL "$LFC_COL"
write_config LFC_THRESHOLD "$LFC_THRESHOLD"
write_config PADJ_COL "$PADJ_COL"
write_config FDR_THRESHOLD "$FDR_THRESHOLD"
write_config RANKING_COL "$RANKING_COL"
write_config MIN_OVERLAP "$MIN_OVERLAP"
write_config MAX_PLOT_CATEGORIES "$MAX_PLOT_CATEGORIES"
write_config MSIG_CATEGORIES "$MSIG_CATEGORIES"
write_config ORGANISM "$ORGANISM"
write_config ORG_DB "$ORG_DB"
write_config ORG_DB_KEYTYPE "$ORG_DB_KEYTYPE"
write_config NCBI_KEY "$NCBI_KEY"
write_config MSIG_SPECIES "$MSIG_SPECIES"
write_config KEGG_ORGANISM "$KEGG_ORGANISM"
write_config ENR_PDF "$ENR_PDF"
write_config USER_GENE_LISTS_FILE "$USER_GENE_LISTS_FILE"

printf 'Configuration written to %s\n' "$CONFIG_OUT_FILE"
cat "$CONFIG_OUT_FILE"

# choose process launcher and set scheduler args if any
# note for SGE and like systems, need -cwd to mimic slurm behaviour, starting in the current wd
PROCESS_LAUNCHER=""
SCHEDULER_ARGS=()
if command -v sbatch >&2; then
  PROCESS_LAUNCHER="sbatch"
  SCHEDULER_ARGS=(
    --parsable
    "--error=${RUN_OUTPUT_DIR}/enr_err_%j"
    "--output=${RUN_OUTPUT_DIR}/enr_out_%j"
    --partition=compute
    --time=24:00:00
    --mem-per-cpu=80G
  )
elif command -v qsub >&2; then
  PROCESS_LAUNCHER="qsub"
  SCHEDULER_ARGS=(
    -terse
    -cwd
    -e "${RUN_OUTPUT_DIR}/enr_err_\$JOB_ID"
    -o "${RUN_OUTPUT_DIR}/enr_out_\$JOB_ID"
    -q eddie
    -l h_rt=24:00:00
    -l h_vmem=80G
  )
else
  PROCESS_LAUNCHER="bash"
  SCHEDULER_ARGS=()
fi


JOB_COMMAND=(
  "$RUN_SCRIPT"
  "$TT_XLSX" "$SYMBOL_COL" "$LFC_COL" "$LFC_THRESHOLD"
  "$PADJ_COL" "$FDR_THRESHOLD" "$RANKING_COL" "$MIN_OVERLAP"
  "$MAX_PLOT_CATEGORIES" "$MSIG_SPECIES" "$MSIG_CATEGORIES"
  "$KEGG_ORGANISM" "$ORG_DB" "$NCBI_KEY" "$ENR_PDF"
  "$R_LIBPATHS" "$PPLN_SCRIPT_DIR" "$IMAGE_PATH" "$PROJ_SCRIPT_DIR"
  "$USER_GENE_LISTS_FILE"
)

if [[ "$PROCESS_LAUNCHER" == "bash" ]]; then
  "${PROCESS_LAUNCHER}" "${JOB_COMMAND[@]}" \
    >"${RUN_OUTPUT_DIR}/enr_out_local" \
    2>"${RUN_OUTPUT_DIR}/enr_err_local"
  ENR_JOB_ID="local"
else
  ENR_JOB_ID=$("$PROCESS_LAUNCHER" "${SCHEDULER_ARGS[@]}" "${JOB_COMMAND[@]}")
  if [[ -z "$ENR_JOB_ID" ]]; then
    printf 'scheduler did not return an enrichment job ID.\n' >&2
    exit 74
  fi
  write_config ENR_JOB_ID "$ENR_JOB_ID"
  printf 'Enrichment analysis submitted as job %s.\n' "$ENR_JOB_ID"
fi
  
