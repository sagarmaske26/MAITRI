#!/bin/bash
# MTC 1988-2000 from data on the HPC (build_mtc_input_newstor.py + run_mtc.py --src newstor). Log: logs/mtc_newstor.log
cd /scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india
PY=~/.conda/envs/env_1/bin/python; export PY
one(){ $PY scripts/build_mtc_input_newstor.py $1 > logs/mtc_newstor_in_$1.log 2>&1 && $PY scripts/run_mtc.py $1 06,07,08,09 --src newstor > logs/mtc_newstor_$1.log 2>&1; echo "$(date +%H:%M) $1 $(tail -1 logs/mtc_newstor_$1.log)"; }
export -f one
seq 1988 2000 | xargs -P 6 -I{} bash -c 'one {}'
echo "$(date +%H:%M) ALL DONE"
