#!/bin/bash
# Compile against this checkout and keep BEAST's global model registry local to small batches.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../.." && pwd)
out=${1:?Pass the directory containing probe-input.tsv}
scratch=$(mktemp -d "$out/probe.XXXXXX")
javac -proc:none -encoding UTF-8 -sourcepath "$repo/src" -classpath "$repo/lib/*" \
    -d "$scratch" "$here/DivisionModelProbe.java"
split -l 10 "$out/probe-input.tsv" "$scratch/input-"

# Run up to four independent batches, each in a separate JVM.
run_batch() {
    java -Xmx512m -cp "$scratch:$repo/lib/*" DivisionModelProbe < "$1" > "$1.results"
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
cat "$scratch"/input-??.results > "$out/probe-output.tsv"
# Only remove the disposable compilation directory created for this invocation.
rm -r -- "$scratch"
