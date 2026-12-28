#!/bin/bash
# Everything in order. The windows can also run at the same time as separate jobs.
cd "$(dirname "$0")"
set -e
bash 1_build/build.sh
bash 2_equilibrate/run.sh
bash step1/run_pull.sh && bash step1/run_windows.sh && python3 step1/pmf.py
