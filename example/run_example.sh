#!/usr/bin/env bash
# Runs the pipeline on small simulated genomes and compares the pairs with the expected ones.
set -euo pipefail
cd "$(dirname "$0")"
python3 ../synrbh.py -a A.faa -b B.faa --gff-a A.gff3 --gff-b B.gff3 -o out
if diff <(tail -n +2 out/rbh.tsv | cut -f1,2 | LC_ALL=C sort) expected_pairs.tsv; then
    echo "PASS: pairs match expected_pairs.tsv"
else
    echo "FAIL: pairs differ from expected_pairs.tsv"; exit 1
fi
