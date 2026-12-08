#!/usr/bin/env bash
# Interactive tview check on helium (see compare.py):  scripts/hx 'tests/interactive/tview/run.sh [scenario...]'
# Builds the curses-enabled samtools 1.25 image once, the samx release binary, then compares screens.
set -euo pipefail
cd "$(dirname "$0")"
IMAGE=${TVIEW_CURSES_IMAGE:-samx-tview-curses:1.25}
docker image inspect "$IMAGE" >/dev/null 2>&1 || docker build -q -t "$IMAGE" .
(cd ../../.. && cargo build -q --release)
exec python3 compare.py "$@"
