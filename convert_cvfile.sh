#!/usr/bin/env bash
# Convert an interleaved TAMD/d-AFED CV file into the COLVAR layout used by
# bucket_reweight_nobias:
#
#   input : time  S_1 s_1  S_2 s_2 ... S_n s_n      (S_i = scaled auxiliary, s_i = physical CV)
#   output: time  z_1 ... z_n  s_1 ... s_n          with z_i = S_i / scale_i
#
# so that the auxiliary variables (the ones the walls act on) are in columns
# 2..n+1 and the physical CVs in columns n+2..2n+1 (SCOLS n+2 ... 2n+1).
# With a coupling 0.5*k_i*(S_i - scale_i*s_i)**2, the coupling constant in the
# units of z and s is KCOUPLE_i = k_i * scale_i**2.
#
# Usage: convert_cvfile.sh IN OUT scale_1 ... scale_n
set -euo pipefail
(( $# >= 3 )) || { echo "usage: $0 IN OUT scale_1 ... scale_n" >&2; exit 2; }
in=$1; out=$2; shift 2
LC_ALL=C awk -v scales="$*" '
BEGIN { n = split(scales, c, " ") }
/^[ \t]*(#|$)/ { next }
{
   if (NF < 2*n + 1) { printf "line %d: %d columns, need %d\n", NR, NF, 2*n+1 > "/dev/stderr"; exit 1 }
   line = $1
   for (i = 1; i <= n; i++) line = line " " sprintf("%.10g", $(2*i) / c[i])
   for (i = 1; i <= n; i++) line = line " " $(2*i+1)
   print line
}' "$in" > "$out"
