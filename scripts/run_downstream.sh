#!/usr/bin/env bash
# Run the numbered downstream analyses in order, or select one with --step.
# Each invocation stages scripts in a temporary directory, writes results under
# the chosen run directory. Each analysis controls reuse of its existing outputs.
set -euo pipefail

# Resolve relative CLI paths from the repository root, regardless of where the
# caller launched this script. Despite its name, script_dir is the repo root.
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$script_dir"

# Environment variables supply defaults; parse_args below applies CLI overrides.
# A timestamp plus PID gives new runs separate output directories by default.
downstream_dir="${DOWNSTREAM_DIR:-code/downstream}"
run_root="${RUN_ROOT:-downstream_runs}"
run_id="${RUN_ID:-$(date '+%Y%m%d_%H%M%S')_pid$$}"
run_dir="${RUN_DIR:-${run_root}/${run_id}}"
log_dir="${LOG_DIR:-${run_dir}/logs}"
prepared_downstream_dir=""
runtime_config_dir=""
runtime_samples_file=""
rscript_cmd="${RSCRIPT_CMD:-Rscript}"
notify_email="${NOTIFY_EMAIL:-}"
mail_cmd="${MAIL_CMD:-msmtp}"
mail_from="${MAIL_FROM:-}"
include_pyscenic="${INCLUDE_PYSCENIC:-false}"
continue_on_error="${CONTINUE_ON_ERROR:-false}"
targets_mode="false"
selected_step="${STEP:-}"
existing_run="${EXISTING_RUN:-}"
params_file="${PARAMS_FILE:-code/config/params.yaml}"
analysis_file="${ANALYSIS_FILE:-code/config/analysis.yaml}"
random_seed="${TCR_RANDOM_SEED:-}"
samples_file="${SAMPLES_FILE:-code/config/samples.csv}"
cellranger_dir="${CELLRANGER_DIR:-}"
log_dir_explicit="false"
pyscenic_args=()

usage() {
  cat <<'USAGE'
Usage:
  bash scripts/run_downstream.sh [options]

Options:
  --downstream-dir DIR   Downstream script directory, default: code/downstream
  --run-root DIR         Parent output directory, default: downstream_runs
  --run-dir DIR          Exact run output directory, default: <run-root>/<time>_pid<PID>
  --existing-run DIR     Reuse an existing run directory; accepts full path or name under --run-root
  --resume-run DIR       Alias for --existing-run
  --log-dir DIR          Log directory, default: <run-dir>/logs
  --rscript CMD          Rscript command, default: Rscript
  --params PATH          Parameters YAML used to derive Cell Ranger output, default: code/config/params.yaml
  --samples PATH         Samples CSV passed to downstream scripts, default: code/config/samples.csv
  --analysis PATH        Analysis YAML copied into the run, default: code/config/analysis.yaml
  --seed INTEGER         Fixed seed; default: analysis.yaml seed or 1234
  --cellranger-dir DIR   Cell Ranger output directory; default: <params outdir>/cellranger_output
  --email EMAIL          Final notification recipient, default: disabled
  --mail-cmd CMD         Mail command, default: msmtp
  --mail-from EMAIL      Sender address, default: MAIL_FROM or empty
  --step STEP            Run one step only; accepts 11, 11_MSH2, 11_MSH2.R, or a script path
  --targets              Build the compatibility DAG instead of running copied scripts
  --include-pyscenic     Also run 12_pySCENIC.sh and 13_pySCENIC_visualization.R
  --tf-list PATH         Passed to 12_pySCENIC.sh
  --ranking-db PATH      Passed to 12_pySCENIC.sh; may be repeated
  --ranking-dbs PATHS    Passed to 12_pySCENIC.sh
  --motif-annotations PATH
                         Passed to 12_pySCENIC.sh
  --project-dir DIR      Passed to 12_pySCENIC.sh; default for step 12 is <run-dir>
  --out-dir DIR          Passed to 12_pySCENIC.sh; default for step 12 is <run-dir>/pyscenic_10k
  --pyscenic-python PATH Passed to 12_pySCENIC.sh
  --pyscenic-command CMD Passed to 12_pySCENIC.sh
  --force-selection      Passed to 12_pySCENIC.sh to rebuild selected cells
  --force-export         Passed to 12_pySCENIC.sh to rebuild exported expression
  --pyscenic-arg ARG     Pass one extra argument to 12_pySCENIC.sh; may be repeated
  --continue-on-error    Run remaining scripts after failures, then send failure summary
  -h, --help             Show help

Examples:
  bash scripts/run_downstream.sh
  bash scripts/run_downstream.sh --step 11
  bash scripts/run_downstream.sh --step 11_MSH2.R
  bash scripts/run_downstream.sh --existing-run 20260825_213811_pid1045941 --step 11
  bash scripts/run_downstream.sh --step 12 --tf-list /path/to/allTFs_hg38.txt --ranking-db /path/to/ranking.feather --motif-annotations /path/to/motifs.tbl
  bash scripts/run_downstream.sh --include-pyscenic
  bash scripts/run_downstream.sh --run-root downstream_runs
  NOTIFY_EMAIL='user@example.com' MAIL_FROM='sender@example.com' bash scripts/run_downstream.sh
USAGE
}

log() {
  echo "[$(date '+%F %T')] $*"
}

die() {
  echo "[ERROR] $*" >&2
  exit 1
}

require_cmd() {
  command -v "$1" >/dev/null 2>&1 || die "Required command not found: $1"
}

make_abs_path() {
  local path="$1"
  case "$path" in
    /*) printf "%s\n" "$path" ;;
    .) printf "%s\n" "$script_dir" ;;
    ./*) printf "%s/%s\n" "$script_dir" "${path#./}" ;;
    *) printf "%s/%s\n" "$script_dir" "$path" ;;
  esac
}

# Notification is optional: no email is sent unless a recipient is configured.
send_email_notification() {
  local status="$1"
  local detail_file="$2"
  local subject

  [[ -n "$notify_email" ]] || return 0
  if ! command -v "$mail_cmd" >/dev/null 2>&1; then
    echo "[WARN] Mail command not found, skipping email notification: ${mail_cmd}" >&2
    return 0
  fi

  subject="[run_downstream.sh] ${status}: $(basename "$PWD")"
  {
    printf "From: %s\n" "$mail_from"
    printf "To: %s\n" "$notify_email"
    printf "Subject: %s\n" "$subject"
    printf "\n"
    printf "Status: %s\n" "$status"
    printf "Time: %s\n" "$(date '+%F %T')"
    printf "Host: %s\n" "$(hostname)"
    printf "Workdir: %s\n" "$PWD"
    printf "Run directory: %s\n" "$run_dir"
    printf "Log directory: %s\n" "$log_dir"
    printf "\n"
    cat "$detail_file"
  } | "$mail_cmd" "$notify_email" || echo "[WARN] Failed to send email notification to ${notify_email}" >&2
}

# Keep an existing runtime path; create a symlink only when the path is absent.
link_runtime_path() {
  local source_path="$1"
  local link_path="$2"

  [[ -e "$link_path" || -L "$link_path" ]] && return 0
  ln -s "$source_path" "$link_path"
}

prepare_run_directory() {
  # Keep copies of the three configuration inputs used by this invocation.
  runtime_config_dir="${run_dir}/config"
  runtime_samples_file="${runtime_config_dir}/samples.csv"
  mkdir -p "$run_dir" "$log_dir" "$runtime_config_dir"
  cp "$params_file" "${runtime_config_dir}/params.yaml"
  cp "$samples_file" "$runtime_samples_file"
  cp "$analysis_file" "${runtime_config_dir}/analysis.yaml"
  # Shared libraries and renv are linked individually into the runtime layout.
  link_runtime_path "${script_dir}/code/downstream/lib" "${run_dir}/lib"
  link_runtime_path "${script_dir}/code/downstream/lib" "${prepared_downstream_dir}/lib"
  link_runtime_path "${script_dir}/renv" "${run_dir}/renv"
  if [[ -f "${script_dir}/renv.lock" && ! -e "${run_dir}/renv.lock" ]]; then
    ln -s "${script_dir}/renv.lock" "${run_dir}/renv.lock"
  fi

  # Patch disposable script copies so repository templates retain their paths.
  # The Perl replacements set runtime directories and the copied samples CSV;
  # environment values are escaped before they are inserted into R strings.
  find "$downstream_dir" -maxdepth 1 \( -name "*.R" -o -name "*.sh" \) -type f -print | while IFS= read -r source_script; do
    local dest_script
    dest_script="${prepared_downstream_dir}/$(basename "$source_script")"
    cp "$source_script" "$dest_script"
    RUN_DIR_FOR_R="$run_dir" CELLRANGER_DIR_FOR_R="$cellranger_dir" SAMPLES_FILE_FOR_R="$runtime_samples_file" perl -0pi -e '
      my $d = $ENV{"RUN_DIR_FOR_R"};
      my $c = $ENV{"CELLRANGER_DIR_FOR_R"};
      my $s = $ENV{"SAMPLES_FILE_FOR_R"};
      $d =~ s/\\/\\\\/g;
      $d =~ s/"/\\"/g;
      $c =~ s/\\/\\\\/g;
      $c =~ s/"/\\"/g;
      $s =~ s/\\/\\\\/g;
      $s =~ s/"/\\"/g;
      s#setwd\("/path/to/project"\)#"setwd(\"$d\")"#eg;
      s#project_dir <- "/path/to/project"#"project_dir <- \"$d\""#eg;
      s#project_dir = "/path/to/project"#"project_dir = \"$d\""#eg;
      s#PROJECT_DIR="\$\{PROJECT_DIR:-/path/to/project\}"#"PROJECT_DIR=\"\${PROJECT_DIR:-$d}\""#eg;
      s#cellranger_dir <- "/path/to/cellranger/output"#"cellranger_dir <- \"$c\""#eg;
      s#metadata_file <- "config/samples.csv"#"metadata_file <- \"$s\""#eg;
    ' "$dest_script"
    chmod --reference="$source_script" "$dest_script" 2>/dev/null || true
  done
}

parse_args() {
  while [[ $# -gt 0 ]]; do
    case "$1" in
      --downstream-dir) downstream_dir="$2"; shift 2 ;;
      --run-root)
        run_root="$2"
        run_dir="${2}/${run_id}"
        [[ "$log_dir_explicit" == "true" ]] || log_dir="${run_dir}/logs"
        shift 2
        ;;
      --run-dir)
        run_dir="$2"
        [[ "$log_dir_explicit" == "true" ]] || log_dir="${run_dir}/logs"
        shift 2
        ;;
      --existing-run|--resume-run)
        existing_run="$2"
        shift 2
        ;;
      --log-dir)
        log_dir="$2"
        log_dir_explicit="true"
        shift 2
        ;;
      --rscript) rscript_cmd="$2"; shift 2 ;;
      --params) params_file="$2"; shift 2 ;;
      --samples) samples_file="$2"; shift 2 ;;
      --analysis) analysis_file="$2"; shift 2 ;;
      --seed) random_seed="$2"; shift 2 ;;
      --cellranger-dir) cellranger_dir="$2"; shift 2 ;;
      --email) notify_email="$2"; shift 2 ;;
      --mail-cmd) mail_cmd="$2"; shift 2 ;;
      --mail-from) mail_from="$2"; shift 2 ;;
      --step) selected_step="$2"; shift 2 ;;
      --targets) targets_mode="true"; shift ;;
      --include-pyscenic) include_pyscenic="true"; shift ;;
      --tf-list|--ranking-db|--ranking-dbs|--motif-annotations|--project-dir|--out-dir|--pyscenic-python|--pyscenic-command)
        [[ -n "${2:-}" ]] || die "Missing value for argument: $1"
        pyscenic_args+=("$1" "$2")
        shift 2
        ;;
      --force-selection|--force-export)
        pyscenic_args+=("$1")
        shift
        ;;
      --pyscenic-arg)
        [[ -n "${2:-}" ]] || die "Missing value for argument: $1"
        pyscenic_args+=("$2")
        shift 2
        ;;
      --continue-on-error) continue_on_error="true"; shift ;;
      -h|--help) usage; exit 0 ;;
      *) die "Unknown argument: $1" ;;
    esac
  done
}

resolve_existing_run_dir() {
  local requested="$1"

  [[ -n "$requested" ]] || return 1
  if [[ "$requested" = /* && -d "$requested" ]]; then
    make_abs_path "$requested"
    return 0
  fi
  if [[ -d "$requested" ]]; then
    make_abs_path "$requested"
    return 0
  fi
  if [[ -d "${run_root}/${requested}" ]]; then
    make_abs_path "${run_root}/${requested}"
    return 0
  fi

  return 1
}

has_pyscenic_arg() {
  local flag="$1"
  local arg
  for arg in "${pyscenic_args[@]}"; do
    [[ "$arg" == "$flag" ]] && return 0
  done
  return 1
}

# NUL-separated arguments preserve spaces when mapfile builds the command array.
# Explicit pySCENIC project/output options override the defaults added here.
build_pyscenic_run_args() {
  local args=()
  if ! has_pyscenic_arg "--project-dir"; then
    args+=("--project-dir" "$run_dir")
  fi
  if ! has_pyscenic_arg "--out-dir"; then
    args+=("--out-dir" "pyscenic_10k")
  fi
  args+=("${pyscenic_args[@]}")
  printf "%s\0" "${args[@]}"
}

build_pyscenic_visualization_args() {
  # Visualization uses the standard pySCENIC products inside this run directory.
  local args=()
  args+=("--project-dir" "$run_dir")
  args+=("--auc-loom" "pyscenic_10k/auc_mtx.loom")
  args+=("--regulons-csv" "pyscenic_10k/regulons.csv")
  args+=("--adj-tsv" "pyscenic_10k/adjacencies.tsv")
  printf "%s\0" "${args[@]}"
}

run_one_script() {
  # Capture each R step's command, output, exit status, and timing in its log.
  local script="$1"
  local base log_file start_time end_time exit_code
  local args=()

  require_cmd "$rscript_cmd"
  base="$(basename "$script")"
  if [[ "$base" == "13_pySCENIC_visualization.R" ]]; then
    mapfile -d '' -t args < <(build_pyscenic_visualization_args)
  fi
  log_file="${log_dir}/${base}.log"
  start_time="$(date '+%F %T')"
  log "Running ${script}; log: ${log_file}"

  # Capture the child exit code explicitly so failures can be summarized.
  set +e
  {
    printf "[START] %s\n" "$start_time"
    printf "[CMD] %s %s" "$rscript_cmd" "$script"
    printf " %q" "${args[@]}"
    printf "\n"
    "$rscript_cmd" "$script" "${args[@]}"
  } > "$log_file" 2>&1
  exit_code="$?"
  set -e
  end_time="$(date '+%F %T')"

  if [[ "$exit_code" -eq 0 ]]; then
    printf "[END] %s\n[STATUS] SUCCESS\n" "$end_time" >> "$log_file"
    printf "%s\tSUCCESS\t%s\t%s\t%s\n" "$script" "$start_time" "$end_time" "$log_file" >> "$summary_file"
    log "Finished ${script}"
  else
    printf "[END] %s\n[STATUS] FAILED exit_code=%s\n" "$end_time" "$exit_code" >> "$log_file"
    printf "%s\tFAILED\t%s\t%s\t%s\n" "$script" "$start_time" "$end_time" "$log_file" >> "$summary_file"
    log "Failed ${script}; log: ${log_file}"
    return "$exit_code"
  fi
}

run_pyscenic_script() {
  # Shell steps use the same logging and exit-status handling as R steps.
  local script="$1"
  local base log_file start_time end_time exit_code
  local args=()

  base="$(basename "$script")"
  if [[ "$base" == "12_pySCENIC.sh" ]]; then
    mapfile -d '' -t args < <(build_pyscenic_run_args)
  fi
  log_file="${log_dir}/${base}.log"
  start_time="$(date '+%F %T')"
  log "Running ${script}; log: ${log_file}"

  set +e
  {
    printf "[START] %s\n" "$start_time"
    printf "[CMD] bash %s" "$script"
    printf " %q" "${args[@]}"
    printf "\n"
    bash "$script" "${args[@]}"
  } > "$log_file" 2>&1
  exit_code="$?"
  set -e
  end_time="$(date '+%F %T')"

  if [[ "$exit_code" -eq 0 ]]; then
    printf "[END] %s\n[STATUS] SUCCESS\n" "$end_time" >> "$log_file"
    printf "%s\tSUCCESS\t%s\t%s\t%s\n" "$script" "$start_time" "$end_time" "$log_file" >> "$summary_file"
    log "Finished ${script}"
  else
    printf "[END] %s\n[STATUS] FAILED exit_code=%s\n" "$end_time" "$exit_code" >> "$log_file"
    printf "%s\tFAILED\t%s\t%s\t%s\n" "$script" "$start_time" "$end_time" "$log_file" >> "$summary_file"
    log "Failed ${script}; log: ${log_file}"
    return "$exit_code"
  fi
}

run_script_by_type() {
  local script="$1"
  case "$script" in
    *.R) run_one_script "$script" ;;
    *.sh) run_pyscenic_script "$script" ;;
    *) die "Unsupported downstream script type: $script" ;;
  esac
}

# Accept a numeric step, script stem, filename, or path from the known step list.
resolve_selected_step() {
  local step="$1"
  local candidate candidate_base candidate_stem base stem number

  [[ -n "$step" ]] || return 1
  base="$(basename "$step")"
  stem="${base%.*}"

  for candidate in "${all_scripts[@]}"; do
    [[ -f "$candidate" ]] || continue
    candidate_base="$(basename "$candidate")"
    candidate_stem="${candidate_base%.*}"
    number="${candidate_base%%_*}"
    case "$step" in
      "$candidate"|"$candidate_base"|"$candidate_stem"|"$number")
        printf "%s\n" "$candidate"
        return 0
        ;;
    esac
    case "$base" in
      "$candidate_base"|"$candidate_stem"|"$number")
        printf "%s\n" "$candidate"
        return 0
        ;;
    esac
    case "$stem" in
      "$candidate_stem"|"$number")
        printf "%s\n" "$candidate"
        return 0
        ;;
    esac
  done

  return 1
}

parse_args "$@"
# The targets route delegates execution to the R pipeline.
# It uses configured project artifact paths rather than this runner's run layout.
if [[ "$targets_mode" == "true" ]]; then
  if [[ -n "$random_seed" ]]; then export TCR_RANDOM_SEED="$random_seed"; fi
  [[ "$include_pyscenic" == "false" ]] || die "--targets does not yet manage pySCENIC; use the existing --include-pyscenic runner."
  [[ -z "$existing_run" ]] || die "--targets uses the configured project artifact paths and cannot be combined with --existing-run."
  target_args=()
  if [[ -n "$selected_step" ]]; then
    case "${selected_step%%_*}" in
      1) target_name="step_01_read_data" ;;
      2) target_name="step_02_data_clean" ;;
      3) target_name="step_03_cluster_filtering" ;;
      4) target_name="step_04_cell_annotation" ;;
      5) target_name="step_05_vdj_gene" ;;
      6) target_name="step_06_cdr3_stat" ;;
      7) target_name="step_07_cdr3_between_samples" ;;
      8) target_name="step_08_cdr3_paired_sankey" ;;
      9) target_name="step_09_vd1_vs_vd2" ;;
      10) target_name="step_10_cdr3_paired" ;;
      11) target_name="step_11_msh2" ;;
      *) die "No targets compatibility mapping for downstream step: $selected_step" ;;
    esac
    target_args=(--target "$target_name")
  fi
  exec Rscript --vanilla "${script_dir}/code/pipeline/run.R" "${target_args[@]}"
fi
params_file="$(make_abs_path "$params_file")"
samples_file="$(make_abs_path "$samples_file")"
analysis_file="$(make_abs_path "$analysis_file")"
[[ -f "$analysis_file" ]] || die "Analysis config not found: $analysis_file"
# Seed precedence: --seed, TCR_RANDOM_SEED, analysis.yaml seed, then 1234.
# Export the same value for R, pySCENIC, and Python hash randomization.
if [[ -z "$random_seed" ]]; then
  random_seed="$(awk '/^seed:/ {print $2; exit}' "$analysis_file")"
  random_seed="${random_seed:-1234}"
fi
[[ "$random_seed" =~ ^[0-9]+$ ]] || die "Seed must be a nonnegative integer"
export TCR_RANDOM_SEED="$random_seed"
export SEED="$random_seed"
export PYTHONHASHSEED="$random_seed"
[[ -f "$params_file" ]] || die "Params file not found: $params_file"
[[ -f "$samples_file" ]] || die "Samples file not found: $samples_file"
needs_cellranger="false"
# Only step 1 (or a full run including it) needs to locate Cell Ranger outputs.
# Later steps read saved RDS inputs.
if [[ -z "$selected_step" || "$selected_step" =~ (^|/)1(_|\.|$) ]]; then
  needs_cellranger="true"
fi
if [[ "$needs_cellranger" == "true" ]]; then
  if [[ -z "$cellranger_dir" ]]; then
    cellranger_outdir="$(awk -F: '/^[[:space:]]*outdir:[[:space:]]*/ {sub(/^[[:space:]]*outdir:[[:space:]]*/, ""); print; exit}' "$params_file")"
    cellranger_outdir="${cellranger_outdir#\"}"
    cellranger_outdir="${cellranger_outdir%\"}"
    [[ -n "$cellranger_outdir" ]] || die "Missing outdir in params file: $params_file"
    cellranger_outdir="$(make_abs_path "$cellranger_outdir")"
    cellranger_dir="${cellranger_outdir}/cellranger_output"
  else
    cellranger_dir="$(make_abs_path "$cellranger_dir")"
  fi
  [[ -d "$cellranger_dir" ]] || die "Cell Ranger output directory not found: $cellranger_dir"
else
  cellranger_dir="/path/to/cellranger/output"
fi
if [[ -n "$existing_run" ]]; then
  # Reuse an explicitly requested run and its existing outputs.
  run_dir="$(resolve_existing_run_dir "$existing_run")" || die "Existing run directory not found: $existing_run"
  run_id="$(basename "$run_dir")"
  [[ "$log_dir_explicit" == "true" ]] || log_dir="${run_dir}/logs"
fi
run_dir="$(make_abs_path "$run_dir")"
if [[ "$log_dir_explicit" == "true" ]]; then
  log_dir="$(make_abs_path "$log_dir")"
else
  log_dir="${run_dir}/logs"
fi
# Only this mktemp staging directory is cleaned up on exit; run results persist.
prepared_downstream_dir="$(mktemp -d "${TMPDIR:-/tmp}/tcr-downstream.XXXXXX")"
trap '[[ -z "${prepared_downstream_dir:-}" || ! -d "$prepared_downstream_dir" ]] || rm -rf "$prepared_downstream_dir"' EXIT
require_cmd perl
[[ -d "$downstream_dir" ]] || die "Downstream directory not found: $downstream_dir"
prepare_run_directory

summary_file="${run_dir}/run_summary.tsv"
message_file="${run_dir}/run_message.txt"
printf "script\tstatus\tstart_time\tend_time\tlog_file\n" > "$summary_file"

# Default order: steps 1--11. Optional pySCENIC steps are appended after success.
main_scripts=(
  "${prepared_downstream_dir}/1_ReadData.R"
  "${prepared_downstream_dir}/2_DataClean.R"
  "${prepared_downstream_dir}/3_ClusterFiltering.R"
  "${prepared_downstream_dir}/4_cellAnnotation.R"
  "${prepared_downstream_dir}/5_VDJgene.R"
  "${prepared_downstream_dir}/6_CDR3stat.R"
  "${prepared_downstream_dir}/7_CDR3betweenSamples.R"
  "${prepared_downstream_dir}/8_CDR3pairedSankey.R"
  "${prepared_downstream_dir}/9_Vd1vs2.R"
  "${prepared_downstream_dir}/10_CDR3paired.R"
  "${prepared_downstream_dir}/11_MSH2.R"
)
# Single-step selection can also target either of the optional pySCENIC steps.
all_scripts=(
  "${prepared_downstream_dir}/1_ReadData.R"
  "${prepared_downstream_dir}/2_DataClean.R"
  "${prepared_downstream_dir}/3_ClusterFiltering.R"
  "${prepared_downstream_dir}/4_cellAnnotation.R"
  "${prepared_downstream_dir}/5_VDJgene.R"
  "${prepared_downstream_dir}/6_CDR3stat.R"
  "${prepared_downstream_dir}/7_CDR3betweenSamples.R"
  "${prepared_downstream_dir}/8_CDR3pairedSankey.R"
  "${prepared_downstream_dir}/9_Vd1vs2.R"
  "${prepared_downstream_dir}/10_CDR3paired.R"
  "${prepared_downstream_dir}/11_MSH2.R"
  "${prepared_downstream_dir}/12_pySCENIC.sh"
  "${prepared_downstream_dir}/13_pySCENIC_visualization.R"
)

if [[ -n "$selected_step" ]]; then
  selected_script="$(resolve_selected_step "$selected_step")" || die "Unknown downstream step: $selected_step"
  scripts=("$selected_script")
  include_pyscenic="false" # A selected step runs alone, without appended steps.
else
  scripts=("${main_scripts[@]}")
fi

{
  printf "run_id\t%s\n" "$run_id"
  printf "run_dir\t%s\n" "$run_dir"
  printf "log_dir\t%s\n" "$log_dir"
  printf "start_time\t%s\n" "$(date '+%F %T')"
  printf "workdir\t%s\n" "$PWD"
  printf "downstream_dir\t%s\n" "$downstream_dir"
  printf "selected_step\t%s\n" "${selected_step:-all}"
  printf "include_pyscenic\t%s\n" "$include_pyscenic"
  printf "pyscenic_args\t"
  printf "%q " "${pyscenic_args[@]}"
  printf "\n"
  printf "continue_on_error\t%s\n" "$continue_on_error"
} > "${run_dir}/run_info.tsv"

failed=0
failed_script=""
failed_log=""

# Stop at the first failure by default. --continue-on-error attempts the remaining
# requested steps, but the overall run still fails if any step fails.
for script in "${scripts[@]}"; do
  [[ -f "$script" ]] || die "Missing downstream script: $script"
  if ! run_script_by_type "$script"; then
    failed=1
    failed_script="$script"
    failed_log="${log_dir}/$(basename "$script").log"
    [[ "$continue_on_error" == "true" ]] || break
  fi
done

if [[ "$failed" -eq 0 && "$include_pyscenic" == "true" ]]; then
  # Run network inference before attempting its visualization step.
  pyscenic_script="${prepared_downstream_dir}/12_pySCENIC.sh"
  [[ -f "$pyscenic_script" ]] || die "Missing pySCENIC script: $pyscenic_script"
  if ! run_pyscenic_script "$pyscenic_script"; then
    failed=1
    failed_script="$pyscenic_script"
    failed_log="${log_dir}/$(basename "$pyscenic_script").log"
  fi
fi

if [[ "$failed" -eq 0 && "$include_pyscenic" == "true" ]]; then
  pyscenic_vis_script="${prepared_downstream_dir}/13_pySCENIC_visualization.R"
  [[ -f "$pyscenic_vis_script" ]] || die "Missing pySCENIC visualization script: $pyscenic_vis_script"
  if ! run_one_script "$pyscenic_vis_script"; then
    failed=1
    failed_script="$pyscenic_vis_script"
    failed_log="${log_dir}/$(basename "$pyscenic_vis_script").log"
  fi
fi

if [[ "$failed" -eq 0 ]]; then
  {
    if [[ -n "$selected_step" ]]; then
      printf "Selected downstream step completed successfully: %s\n" "$selected_step"
    else
      printf "All downstream scripts completed successfully.\n"
    fi
    printf "Run directory: %s\n" "$run_dir"
    printf "Logs: %s\n" "$log_dir"
    printf "Summary: %s\n" "$summary_file"
  } > "$message_file"
  send_email_notification "SUCCESS" "$message_file"
  if [[ -n "$selected_step" ]]; then
    log "Selected downstream step completed successfully: ${selected_step}. Summary: ${summary_file}"
  else
    log "All downstream scripts completed successfully. Summary: ${summary_file}"
  fi
else
  # Preserve the run and include the failed log tail in the summary.
  {
    if [[ -n "$selected_step" ]]; then
      printf "Selected downstream step failed: %s\n" "$selected_step"
    else
      printf "Downstream run failed.\n"
    fi
    printf "Run directory: %s\n" "$run_dir"
    printf "Logs: %s\n" "$log_dir"
    printf "Failed script: %s\n" "$failed_script"
    printf "Failed log: %s\n" "$failed_log"
    printf "Summary: %s\n" "$summary_file"
    printf "\nLast 60 log lines:\n"
    tail -n 60 "$failed_log"
  } > "$message_file"
  send_email_notification "FAILED" "$message_file"
  exit 1
fi
