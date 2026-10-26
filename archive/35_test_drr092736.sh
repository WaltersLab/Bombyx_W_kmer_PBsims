#!/bin/bash
#SBATCH --job-name=test_DRR
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/testDRR_%j.out
#SBATCH --error=logs/testDRR_%j.err
#
# 35_test_drr092736.sh
#
# Fetches one run from the accession list Jamie gave for p50T and tests it
# directly against the female-specific k-mer set, so the question is settled
# on the data rather than on archive metadata.
#
# The archive says all thirteen of those runs are Bombyx mandarina, strain
# Bma_Sakado, male, on PacBio RS II. If that is right then two things follow:
# a male carries no W, and RS II is CLR at roughly 87% per base accuracy, so
# a 31-mer survives a read intact about one time in a hundred and exact
# matching has almost nothing to work with. Either would produce zero calls.
#
# If instead the reads come back at HiFi accuracy and some of them carry
# female-specific k-mers, the metadata is wrong and the full list should be
# fetched and run.
#
# Two cutoffs are tried: the 2% operating point used on SRR23490963, and 0.2%,
# which is below the floor where that set starts matching sequence at random.
# If even 0.2% returns nothing then there is no signal at any threshold.
#
# Submit from the project root:
#   sbatch Kmer/scripts/35_test_drr092736.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ACC="${ACC:-DRR092736}"
SET="${SET:-/scratch/y344n359/Bombyx_W_kmer/Kmer/criteria/mori/female_specific}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

OUT="${ROOT}/real_reads/${ACC}"
mkdir -p "${OUT}" "${ROOT}/logs"
cd "${OUT}" || exit 1

echo "=============================================================="
echo " ${ACC} against the mori female-specific k-mer set"
echo "=============================================================="
echo

# ---------------------------------------------------------------------------
# Fetch, resuming whatever is already here
# ---------------------------------------------------------------------------
URL=$(curl -s --max-time 120 --retry 3 \
  "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${ACC}&result=read_run&fields=fastq_ftp&format=tsv" \
  | tail -1 | cut -f2)
MD5=$(curl -s --max-time 120 --retry 3 \
  "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${ACC}&result=read_run&fields=fastq_md5&format=tsv" \
  | tail -1 | cut -f2)

[[ -n "${URL}" ]] || { echo "No FASTQ URL for ${ACC}" >&2; exit 1; }
FQ="${OUT}/$(basename "${URL}")"
echo " url : https://${URL}"
echo " md5 : ${MD5:-none published}"
echo

if [[ ! -s "${FQ}" ]] || ! md5sum "${FQ}" 2>/dev/null | grep -q "^${MD5} "; then
    echo "Fetching, resuming any partial file ..."
    started=$(date +%s)
    wget -q -c --tries=20 --waitretry=30 --timeout=60 --read-timeout=300 \
         -O "${FQ}" "https://${URL}" \
        || { echo "download did not finish" >&2; exit 1; }
    sz=$(stat -c%s "${FQ}")
    awk -v s="${sz}" -v t="$(( $(date +%s) - started ))" \
        'BEGIN {if (t > 0) printf "  %.2f GB in %d min, %.2f MB/s\n", s/1073741824, t/60, s/t/1048576}'
fi

if [[ -n "${MD5}" ]]; then
    got=$(md5sum "${FQ}" | cut -d' ' -f1)
    if [[ "${got}" == "${MD5}" ]]; then echo "  md5 ok"
    else echo "  md5 MISMATCH, expected ${MD5} got ${got}" >&2; exit 1; fi
fi
echo

# ---------------------------------------------------------------------------
# What the reads actually are
# ---------------------------------------------------------------------------
module purge
module load seqkit/2.13.0 kmc/3.2.4 2>/dev/null || { module load seqkit; module load kmc; }

echo "=============================================================="
echo " Read properties"
echo "=============================================================="
seqkit stats -a "${FQ}" | sed 's/^/  /'
echo
echo "  Q30 above 90% would be HiFi. RS II subreads sit far below that."
echo

# ---------------------------------------------------------------------------
# Does anything match
# ---------------------------------------------------------------------------
echo "=============================================================="
echo " Scoring against the female-specific set"
echo "=============================================================="
for cut in 0.02 0.002; do
    kmc_tools -t"${THREADS}" filter "${SET}" "${FQ}" -fq -ci"${cut}" \
              "${OUT}/called_${cut}.fa" -fa >"${OUT}/filter_${cut}.log" 2>&1
    n=$(grep -c '^>' "${OUT}/called_${cut}.fa" 2>/dev/null || echo 0)
    printf '  cutoff %-6s  %8d reads called W\n' "${cut}" "${n}"
done
echo

echo "  For comparison, SRR23490963 gives 15,763 calls at the 2% cutoff from"
echo "  1,708,715 reads, which is 0.92%."
echo
awk 'BEGIN {print "  A result near zero at both cutoffs means these reads cannot be"
            print "  partitioned by exact k-mer matching, whether because they carry no"
            print "  W or because their error rate destroys the k-mers, and the two"
            print "  cannot be separated from this test alone."}'
