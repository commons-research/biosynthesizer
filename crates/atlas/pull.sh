#!/usr/bin/env bash
# Pulls what `biosynthesizer-atlas assemble` reads into the directory given as first argument.
#
# The answer of every query in `queries/` comes from the Wikidata endpoint of QLever, as
# `<query>.csv`. The lineage table `ott.tsv` is the Open Tree of Life cache that the LOTUS
# exporter of `Adafede/marimo` joins to its organisms. `pulled.txt` records the time of the pull.
set -euo pipefail

answers=${1:?usage: pull.sh <directory>}
here=$(dirname "$0")
agent='biosynthesizer (https://github.com/commons-research/biosynthesizer)'
endpoint=https://qlever.dev/api/wikidata
lineages=https://adafede.github.io/marimo/apps/public/ott/ott.tsv

# QLever answers 429 once a client has spent its query time. curl then waits and asks again.
fetch() {
  curl --fail --silent --show-error --location --user-agent "$agent" \
    --max-time 600 --retry 10 --retry-max-time 3600 "$@"
}

mkdir -p "$answers"
for query in "$here"/queries/*.rq; do
  name=$(basename "$query" .rq)
  fetch --header 'Accept: text/csv' --data-urlencode "query@$query" --output "$answers/$name.csv" "$endpoint"
  echo "$name: $(($(wc -l <"$answers/$name.csv") - 1)) rows"
done
fetch --output "$answers/ott.tsv" "$lineages"
echo "ott: $(($(wc -l <"$answers/ott.tsv") - 1)) rows"
date -u +%Y-%m-%dT%H:%M:%SZ >"$answers/pulled.txt"
