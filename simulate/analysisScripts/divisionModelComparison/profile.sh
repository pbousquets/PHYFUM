#!/bin/bash
# Compile against this checkout and split the evaluations across independent JVMs.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../.." && pwd)
out=${1:?Pass the directory containing the input table}
mode=${2:-probe}
case "$mode" in
    probe) batch_size=10 ;;
    draw|state|size) batch_size=$(( ($(wc -l < "$out/$mode-input.tsv") + 3) / 4 )) ;;
    *) echo "Expected probe, draw, state or size" >&2; exit 1 ;;
esac
scratch=$(mktemp -d "$out/probe.XXXXXX")
javac -proc:none -encoding UTF-8 -sourcepath "$repo/src" -classpath "$repo/lib/*" \
    -d "$scratch" "$here/DivisionModelProbe.java"
split -l "$batch_size" "$out/$mode-input.tsv" "$scratch/input-"

# Run up to four independent batches, each in a separate JVM.
run_batch() {
    java -Xmx512m -cp "$scratch:$repo/lib/*" DivisionModelProbe "$mode" < "$1" > "$1.results"
}
jobs_started=()
for batch in "$scratch"/input-??; do
    run_batch "$batch" &
    jobs_started+=("$!")
    if [[ ${#jobs_started[@]} -eq 4 ]]; then
        for pid in "${jobs_started[@]}"; do wait "$pid"; done
        jobs_started=()
    fi
done
for pid in "${jobs_started[@]:-}"; do
    if [[ -n "$pid" ]]; then wait "$pid"; fi
done
cat "$scratch"/input-??.results > "$out/$mode-output.tsv"
# Only remove the disposable compilation directory created for this invocation.
rm -r -- "$scratch"
