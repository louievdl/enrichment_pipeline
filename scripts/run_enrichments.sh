#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat >&2 <<'USAGE'
Usage:
  run_enrichments.sh TT_XLSX SYMBOL_COL LFC_COL LFC_THRESHOLD PADJ_COL \
    FDR_THRESHOLD RANKING_COL MIN_OVERLAP MAX_PLOT_CATEGORIES MSIG_SPECIES \
    MSIG_CATEGORIES KEGG_ORGANISM ORG_DB NCBI_KEY ENR_PDF R_LIBPATHS \
    PPLN_SCRIPT_DIR IMAGE_PATH PROJ_SCRIPT_DIR [USER_GENE_LISTS_FILE]

The first 19 arguments are unchanged. USER_GENE_LISTS_FILE is optional and
defaults to an empty string.
USAGE
}

if (( $# < 19 || $# > 20 )); then
  usage
  exit 64
fi

TT_XLSX=$1
SYMBOL_COL=$2
LFC_COL=$3
LFC_THRESHOLD=$4
PADJ_COL=$5
FDR_THRESHOLD=$6
RANKING_COL=$7
MIN_OVERLAP=$8
MAX_PLOT_CATEGORIES=$9
MSIG_SPECIES=${10}
MSIG_CATEGORIES=${11}
KEGG_ORGANISM=${12}
ORG_DB=${13}
NCBI_KEY=${14}
ENR_PDF=${15}
R_LIBPATHS=${16}
PPLN_SCRIPT_DIR=${17}
IMAGE_PATH=${18}
PROJ_SCRIPT_DIR=${19}
USER_GENE_LISTS_FILE=${20:-}

OUTPUT_DIR=$(dirname -- "$ENR_PDF")
RMD_FILE="${PPLN_SCRIPT_DIR}/enrichment_analysis.Rmd"
OUTPUT_HTML="${OUTPUT_DIR}/enrichment_analysis.html"
SITE_LIBS_DIR="${OUTPUT_DIR}/site_libs"
WORKING_DIR=$(pwd -P)
HOST_NAME=$(hostname)

validate_number() {
  local value=$1 name=$2
  if ! awk -v x="$value" 'BEGIN { exit !(x ~ /^[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/) }'; then
    printf '%s must be numeric; received %q.\n' "$name" "$value" >&2
    exit 65
  fi
}
validate_nonnegative_number() {
  validate_number "$1" "$2"
  if ! awk -v x="$1" 'BEGIN { exit !(x >= 0) }'; then
    printf '%s must be non-negative; received %q.\n' "$2" "$1" >&2
    exit 65
  fi
}
validate_positive_integer() {
  if [[ ! "$1" =~ ^[1-9][0-9]*$ ]]; then
    printf '%s must be a positive integer; received %q.\n' "$2" "$1" >&2
    exit 65
  fi
}

validate_nonnegative_number "$LFC_THRESHOLD" "LFC_THRESHOLD"
validate_number "$FDR_THRESHOLD" "FDR_THRESHOLD"
if ! awk -v x="$FDR_THRESHOLD" 'BEGIN { exit !(x > 0 && x <= 1) }'; then
  printf 'FDR_THRESHOLD must lie in (0, 1]; received %q.\n' "$FDR_THRESHOLD" >&2
  exit 65
fi
validate_positive_integer "$MIN_OVERLAP" "MIN_OVERLAP"
validate_positive_integer "$MAX_PLOT_CATEGORIES" "MAX_PLOT_CATEGORIES"

for required_path in "$TT_XLSX" "$PPLN_SCRIPT_DIR" "$IMAGE_PATH" "$PROJ_SCRIPT_DIR" "$RMD_FILE"; do
  if [[ ! -e "$required_path" ]]; then
    printf 'Required path does not exist: %s\n' "$required_path" >&2
    exit 66
  fi
done
if [[ -n "$USER_GENE_LISTS_FILE" && ! -f "$USER_GENE_LISTS_FILE" ]]; then
  printf 'User gene-list file does not exist: %s\n' "$USER_GENE_LISTS_FILE" >&2
  exit 66
fi
if [[ -z "$SYMBOL_COL" || -z "$LFC_COL" || -z "$PADJ_COL" ]]; then
  printf 'SYMBOL_COL, LFC_COL and PADJ_COL must be non-empty.\n' >&2
  exit 65
fi

mkdir -p -- "$OUTPUT_DIR" "$SITE_LIBS_DIR"

# define project author, output dir, and main pipelines dir
passwd_details=$(getent passwd "$(whoami)" | cut -d : -f 5 || true)
if [[ -n "$passwd_details" ]]; then
  AUTHOR_DETAILS=$(getent passwd `whoami` | cut -d : -f 5 | perl -ne '($un, $ln, $fn, $gp) = split /, /; print "$fn $ln ($un\@abdn.ac.uk)"')
  echo "AUTHOR_DETAILS=$AUTHOR_DETAILS"
else
  AUTHOR_DETAILS=${USER:-Unknown user}
fi

printf 'Host: %s\n' "$HOST_NAME"
printf 'TT_XLSX=%s\nSYMBOL_COL=%s\nLFC_COL=%s\nLFC_THRESHOLD=%s\n' \
  "$TT_XLSX" "$SYMBOL_COL" "$LFC_COL" "$LFC_THRESHOLD"
printf 'PADJ_COL=%s\nFDR_THRESHOLD=%s\nRANKING_COL=%s\n' \
  "$PADJ_COL" "$FDR_THRESHOLD" "$RANKING_COL"
printf 'MIN_OVERLAP=%s\nMAX_PLOT_CATEGORIES=%s\n' "$MIN_OVERLAP" "$MAX_PLOT_CATEGORIES"
printf 'MSIG_SPECIES=%s\nMSIG_CATEGORIES=%s\nKEGG_ORGANISM=%s\n' \
  "$MSIG_SPECIES" "$MSIG_CATEGORIES" "$KEGG_ORGANISM"
printf 'ORG_DB=%s\nNCBI_KEY=%s\nENR_PDF=%s\n' "$ORG_DB" "$NCBI_KEY" "$ENR_PDF"
printf 'R_LIBPATHS=%s\nPPLN_SCRIPT_DIR=%s\nIMAGE_PATH=%s\n' \
  "$R_LIBPATHS" "$PPLN_SCRIPT_DIR" "$IMAGE_PATH"
printf 'PROJ_SCRIPT_DIR=%s\nUSER_GENE_LISTS_FILE=%s\nAUTHOR_DETAILS=%s\n' \
  "$PROJ_SCRIPT_DIR" "$USER_GENE_LISTS_FILE" "$AUTHOR_DETAILS"
printf 'Output HTML: %s\n' "$OUTPUT_HTML"

# Load HPC container module if modules available
if command -v module >/dev/null 2>&1; then
  module load singularity/4.1.0
fi

cleanup() {
  module unload singularity/4.1.0 >/dev/null 2>&1 || true
}
trap cleanup EXIT

if command -v singularity >/dev/null 2>&1; then
  CONTAINER_RUNTIME=singularity
elif command -v apptainer >/dev/null 2>&1; then
  CONTAINER_RUNTIME=apptainer
else
  printf 'Neither singularity nor apptainer is available\n' >&2
  exit 69
fi

# set a mount-point two directory levels deep toward the singularity image
IFS='/' read -ra parts <<< "$IMAGE_PATH"
BIND_POINT="/${parts[1]}/${parts[2]}"

# invoke image with script
"$CONTAINER_RUNTIME" exec \
  --bind "${HOME}:${HOME}:rw" \
  --bind "${WORKING_DIR}:${WORKING_DIR}:rw" \
  --bind /run:/run \
  --bind $BIND_POINT:$BIND_POINT:rw \
  --bind /tmp:/tmp:rw \
  --pwd "$WORKING_DIR" \
  --home "$HOME" \
  "$IMAGE_PATH" \
  Rscript --vanilla - \
    "$TT_XLSX" "$SYMBOL_COL" "$LFC_COL" "$LFC_THRESHOLD" "$PADJ_COL" \
    "$FDR_THRESHOLD" "$RANKING_COL" "$MIN_OVERLAP" "$MAX_PLOT_CATEGORIES" \
    "$MSIG_SPECIES" "$MSIG_CATEGORIES" "$KEGG_ORGANISM" "$ORG_DB" \
    "$NCBI_KEY" "$ENR_PDF" "$R_LIBPATHS" "$PPLN_SCRIPT_DIR" \
    "$PROJ_SCRIPT_DIR" "$USER_GENE_LISTS_FILE" "$AUTHOR_DETAILS" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 20L) {
  stop("Internal error: expected 20 arguments, received ", length(args), call. = FALSE)
}

parse_number <- function(value, name) {
  result <- suppressWarnings(as.numeric(value))
  if (length(result) != 1L || !is.finite(result)) {
    stop(name, " must be one finite numeric value; received '", value, "'.", call. = FALSE)
  }
  result
}
parse_integer <- function(value, name) {
  result <- suppressWarnings(as.integer(value))
  if (length(result) != 1L || is.na(result) || result < 1L) {
    stop(name, " must be one positive integer; received '", value, "'.", call. = FALSE)
  }
  result
}

r_library_paths <- args[[16]]
if (nzchar(r_library_paths)) {
  supplied_paths <- strsplit(r_library_paths, .Platform$path.sep, fixed = TRUE)[[1]]
  supplied_paths <- supplied_paths[nzchar(supplied_paths)]
  if (length(supplied_paths)) .libPaths(c(supplied_paths, .libPaths()))
}

out_pdf <- args[[15]]
pipeline_script_dir <- args[[17]]
project_script_dir <- args[[18]]
render_params <- list(
  author_details = args[[20]],
  tt_xlsx = args[[1]],
  symbol_col = args[[2]],
  lfc_col = args[[3]],
  lfc_thresh = parse_number(args[[4]], "lfc_thresh"),
  padj_col = args[[5]],
  fdr_thresh = parse_number(args[[6]], "fdr_thresh"),
  ranking_col = args[[7]],
  min_ovlp = parse_integer(args[[8]], "min_ovlp"),
  max_plot_cats = parse_integer(args[[9]], "max_plot_cats"),
  msig_org = args[[10]],
  msig_cats = args[[11]],
  kegg_org = args[[12]],
  org_db = args[[13]],
  ncbi_key = args[[14]],
  enr_pdf = out_pdf,
  rmd_dir = pipeline_script_dir,
  proj_scripts_dir = project_script_dir,
  user_gene_lists_file = args[[19]]
)

cat("R library paths:\n")
print(.libPaths())
cat("Enrichment render parameters:\n")
print(render_params)

rmarkdown::render(
  input = file.path(pipeline_script_dir, "enrichment_analysis.Rmd"),
  run_pandoc = TRUE,
  clean = TRUE,
  output_file = file.path(dirname(out_pdf), "enrichment_analysis.html"),
  output_options = list(
    lib_dir = file.path(dirname(out_pdf), "site_libs")
  ),
  intermediates_dir = tempdir(),
  params = render_params,
  envir = new.env(parent = globalenv())
)

print(sessionInfo())
RSCRIPT

printf 'Enrichment report completed successfully: %s\n' "$OUTPUT_HTML"
