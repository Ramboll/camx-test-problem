# ===========================================================================
# Shared helper: Discover run.env.<run>.<period> files for a given RUN.
#
# Runs may be segmented into periods (Q1, Q2, ...) or have a single
# unsegmented period conventionally named "full" (e.g. run.env.run2.full).
# Either way the file is named templates/run.env.<run>.<period>.
#
# Usage: resolve_periods <script_dir> <run> [period]
#   - If [period] is given, PERIODS is set to just that one value.
#   - If omitted, PERIODS is populated from every matching
#     templates/run.env.<run>.* file found, so callers can loop over all
#     segments (or the single "full" segment) without extra arguments.
# ===========================================================================
resolve_periods() {
   local script_dir=$1 run=$2 period_arg=${3:-}
   PERIODS=()

   if [ -n "$period_arg" ]; then
      PERIODS=("$period_arg")
      return
   fi

   local f base
   for f in "$script_dir"/templates/run.env."$run".*; do
      [ -e "$f" ] || continue
      base=$(basename "$f")
      PERIODS+=("${base#run.env.$run.}")
   done

   if [ ${#PERIODS[@]} -eq 0 ]; then
      echo "ERROR: no templates/run.env.$run.<period> files found (e.g. templates/run.env.$run.full)" >&2
      exit 1
   fi
}
