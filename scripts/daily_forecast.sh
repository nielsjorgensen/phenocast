#!/bin/sh
# Daily first-flowering forecasts (garlic mustard, Morrow's honeysuckle) for every in-range county.
# Writes examples/output/live/<date>/, and index.html plus one page per further species beside it.
# usage: scripts/daily_forecast.sh [output dir]
set -eu
cd "$(dirname "$0")/.."
OUT="${1:-examples/output/live}"
case "$OUT" in /*) ;; *) OUT="$PWD/$OUT" ;; esac
PY="${PYTHON:-$PWD/.venv/bin/python}"
cd examples
exec "$PY" -W ignore season_forecast.py live --out "$OUT"
