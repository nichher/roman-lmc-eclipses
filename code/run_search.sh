#!/bin/bash
# The settings used for the published list. One detector per call; needs numpy, scipy, astropy, pyarrow.
# usage: code/run_search.sh DETECTOR(1-18) OUTDIR
set -eu
H=$(cd "$(dirname "$0")" && pwd)
TS_SCAN=v3 TS_DETREND=clip TS_MAGMAX=23.5 TS_DIAG_SNR=7 TS_KEEP_SNR=12 TS_INJ=1 \
TS_WORKERS=${TS_WORKERS:-4} TS_THREADS=${TS_THREADS:-24} \
  python3 "$H/search/ts_det.py" 1018 "$1" "$H/data/l4_names_1018_f146.txt" "$2" f146
