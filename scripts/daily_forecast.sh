#!/bin/sh
# Daily garlic mustard first-flowering forecast for every in-range county.
# Writes examples/output/live/<date>/ and examples/output/live/latest.html.
# usage: scripts/daily_forecast.sh [output dir]
set -eu
cd "$(dirname "$0")/.."
OUT="${1:-examples/output/live}"
case "$OUT" in /*) ;; *) OUT="$PWD/$OUT" ;; esac
PY="${PYTHON:-$PWD/.venv/bin/python}"
cd examples
exec "$PY" -W ignore season_forecast.py live --out "$OUT"
