#!/bin/bash
#SBATCH --job-name=kmer_val
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=logs/kmerval_%j.out
#SBATCH --error=logs/kmerval_%j.err
#
# 13_validate_kmers.sh
#
# Asks whether the female-specific k-mers look like W sequence.
#
# The reference is a B. mandarina assembly with no W: 27 nuclear chromosomes,
# the Z plus 26 autosomes, deliberately excluded because the W is too
# repetitive to help coverage estimates. So a k-mer that genuinely comes from
# the W has nowhere to be in that reference and should be absent from it.
#
# A k-mer that IS in the reference and yet absent from all ten males is a
# contradiction worth knowing about: it would mean reference sequence the
# males do not carry, which points at something other than the W.
#
# This is not proof. Absence from a W-less reference is consistent with W
# origin and with several other things, including sequence absent from the
# reference for ordinary assembly reasons. But a large overlap would falsify
# the result outright, and that is worth five minutes.
#
set -uo pipefail
ROOT="/scratch/y344n359/Bombyx_W_kmer"
SPECIES="${SPECIES:-mori}"
K="${K:-31}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

REF="${ROOT}/Reference/Bmandarina_GCA_030267445.2_ASM3026744v2_genomic_mtDNAincluded.fna"
SPEC="${ROOT}/Kmer/criteria/${SPECIES}/female_specific"
OUT="${ROOT}/Kmer/criteria/${SPECIES}/validation"
mkdir -p "${OUT}/tmp"

module purge; module load kmc/3.2.4

[[ -s "${SPEC}.kmc_pre" ]] || { echo "No ${SPEC}" >&2; exit 1; }
[[ -s "${REF}" ]] || { echo "No ${REF}" >&2; exit 1; }

count() { kmc_tools -t"${THREADS}" transform "$1" histogram "${OUT}/tmp/h.txt" -cx1000000 >/dev/null 2>&1 \
          && awk '{s+=$2} END {printf "%d", s}' "${OUT}/tmp/h.txt"; }

if [[ ! -s "${OUT}/ref_kmers.kmc_pre" ]]; then
    echo "Counting the reference's ${K}-mers ..."
    kmc -k"${K}" -ci1 -cs255 -m24 -fm -t"${THREADS}" \
        "${REF}" "${OUT}/ref_kmers" "${OUT}/tmp" || exit 1
fi

echo
echo "Intersecting ..."
kmc_tools -t"${THREADS}" simple "${SPEC}" "${OUT}/ref_kmers" \
          intersect "${OUT}/in_reference" || exit 1
kmc_tools -t"${THREADS}" simple "${SPEC}" "${OUT}/ref_kmers" \
          kmers_subtract "${OUT}/not_in_reference" || exit 1

n_spec=$(count "${SPEC}")
n_in=$(count "${OUT}/in_reference")
n_out=$(count "${OUT}/not_in_reference")

echo
echo "=============================================================="
printf '  female-specific k-mers      %12d\n' "${n_spec}"
printf '  of those, in the reference  %12d  %5.2f%%\n' "${n_in}" \
  "$(awk -v a="${n_in}" -v b="${n_spec}" 'BEGIN {print (b ? 100*a/b : 0)}')"
printf '  absent from the reference   %12d  %5.2f%%\n' "${n_out}" \
  "$(awk -v a="${n_out}" -v b="${n_spec}" 'BEGIN {print (b ? 100*a/b : 0)}')"
echo "=============================================================="
echo
echo "  The reference has no W. A high 'absent' fraction is consistent with"
echo "  these being W sequence. A high 'in the reference' fraction would mean"
echo "  sequence that is in the assembly yet in no male, which needs a"
echo "  different explanation and would undermine the result."
