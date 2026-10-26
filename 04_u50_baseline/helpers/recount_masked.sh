#!/bin/bash
#
# recount_masked.sh
#
# Recomputes the masked percentage from existing RepeatMasker output, merging
# overlapping annotations per read before summing. Summing every row counts a
# base twice when two repeats are called over the same stretch, which inflates
# the total and can push it above 100%.
#
# Nothing is remasked; this reads the .out files already written by
# 07_missed_read_repeats.sh.
#
# Usage:
#   bash scripts/recount_masked.sh p50T_ASM2736675v1
#   bash scripts/recount_masked.sh p50ma_ASM3026992v2
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ASSEMBLY="${1:?Usage: $0 <assembly_id>}"
SIMULATOR="${SIMULATOR:-pbsim3}"
SET="${SET:-female}"
OUT="${ROOT}/Partition/${ASSEMBLY}/${SIMULATOR}/${SET}/repeats"

[[ -d "${OUT}" ]] || { echo "No repeat output at ${OUT}" >&2; exit 1; }

echo "${ASSEMBLY}"
echo
printf '%-10s %10s %13s %12s %12s %10s %10s\n' \
    set reads bp 'masked%(new)' 'masked%(old)' families medianDiv

for s in W_kept W_missed FP_auto A_random; do
    fa="${OUT}/${s}.fasta"
    o="${OUT}/${s}/${s}.fasta.out"
    [[ -s "${o}" && -s "${fa}" ]] || { printf '%-10s  (missing output)\n' "${s}"; continue; }

    tot=$(awk '!/^>/ {s += length($0)} END {print s}' "${fa}")
    n=$(grep -c '^>' "${fa}")

    # RepeatMasker .out columns: 2 = % divergence, 5 = query name,
    # 6 = query start, 7 = query end, 10 = repeat name.
    # Sort by read then start, then merge overlapping intervals.
    awk 'NR > 3 && NF > 10 {print $5"\t"$6"\t"$7"\t"$10"\t"$2}' "${o}" \
      | sort -k1,1 -k2,2n \
      | awk -v s="${s}" -v n="${n}" -v tot="${tot}" '
            {
                raw += $3 - $2 + 1              # the old, double-counting sum
                fam[$4] = 1
                d[++k] = $5
                if ($1 != cur) {
                    if (cur != "") merged += end - start + 1
                    cur = $1; start = $2; end = $3
                } else if ($2 > end + 1) {
                    merged += end - start + 1
                    start = $2; end = $3
                } else if ($3 > end) {
                    end = $3                     # overlapping, extend
                }
            }
            END {
                if (cur != "") merged += end - start + 1
                nf = 0; for (f in fam) nf++
                asort(d)
                printf "%-10s %10d %13d %11.1f%% %11.1f%% %10d %10.1f\n",
                       s, n, tot, 100*merged/tot, 100*raw/tot, nf, d[int(k/2)+1]
            }'
done

echo
echo "masked%(new) merges overlapping annotations; masked%(old) is the"
echo "double-counting figure reported earlier. Family counts and divergence"
echo "are unaffected."
