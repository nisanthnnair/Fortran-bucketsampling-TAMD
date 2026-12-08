#!/usr/bin/env bash
# Run the 4-CV synthetic example with both grids of the other CVs.
#   ./run_example.sh            -> run_coarse/ and run_fine/
#   gnuplot plot_example.gp     -> example_F1d.png (both runs vs. the exact profiles)
set -euo pipefail
cd "$(dirname "$0")"
[[ -x ../bucket_reweight_nobias ]] || ../run_bucket_reweight_nobias.sh build
for w in w1 w2 w3; do [[ -s $w/COLVAR ]] || gunzip -k $w/COLVAR.gz; done
for g in coarse fine; do
   mkdir -p run_$g
   (cd run_$g && ../../bucket_reweight_nobias ../input_$g.inp .. > stdout.txt 2>&1)
   echo "run_$g:"; grep -E 'chi2/dof =|coarser:' run_$g/stdout.txt | sed 's/  *(about.*//'
done
