#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 3 ]]; then
  echo "Usage: $0 <query.faa> <search.faa> <out.sto> [--evalue 1e-3] [--cpu 8] [--iterations 1]" >&2
  exit 2
fi

query="$1"
database="$2"
out="$3"
shift 3

evalue="1e-3"
cpus="8"
iterations="1"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --evalue) evalue="$2"; shift 2 ;;
    --cpu) cpus="$2"; shift 2 ;;
    --iterations) iterations="$2"; shift 2 ;;
    *) echo "Unknown option: $1" >&2; exit 2 ;;
  esac
done

command -v jackhmmer >/dev/null || { echo "jackhmmer not found (install HMMER)" >&2; exit 1; }
[[ -s "$query" ]] || { echo "Query FASTA missing or empty: $query" >&2; exit 1; }
[[ -s "$database" ]] || { echo "Search FASTA missing or empty: $database" >&2; exit 1; }

log="${out%.sto}.log"
jackhmmer --cpu "$cpus" -N "$iterations" -E "$evalue" --incE "$evalue" \
  -A "$out" --noali "$query" "$database" > "$log" 2>&1

hits=$(grep -c '^>' "$out" || true)
echo "Saved $out ($hits alignment rows). Log: $log"
