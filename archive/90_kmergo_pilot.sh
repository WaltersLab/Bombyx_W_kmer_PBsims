#!/bin/bash
#SBATCH --job-name=kgo_pilot
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=logs/kgopilot_%j.out
#SBATCH --error=logs/kgopilot_%j.err
#
# 90_kmergo_pilot.sh
#
# Learns the mechanics of KmerGO2 on four mori samples at a depth far too low
# to find anything real. The questions are not biological:
#
#   does union find databases that kmc3 wrote, and does it need them all built
#   in one invocation or will separate ones do (which decides whether we can
#   process samples one at a time and delete each concatenated FASTQ as we go,
#   instead of holding 84 GB at once)
#
#   what does filtering write, and in what format
#
#   does cap3 run from the symlink in bin/
#
# Run from the project root: KmerGO2 resolves its helpers relative to the
# working directory, which is why bin/ lives there.
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_kmer"
P="${ROOT}/Kmer/pilot"
READS="${READS:-4000000}"          # lines, so a quarter of this many reads

cd "${ROOT}" || exit 1
rm -rf "${P}"
mkdir -p "${P}"/{in_all,in_one,out_all,out_sep,tmp}

module purge
module load kmergo2/2.0.1

# Two females and two males, the shallowest of each so the subsample is honest
SAMPLES="DRR783202:F DRR783205:F DRR783201:M DRR783203:M"

echo "=== building subsampled inputs"
for s in ${SAMPLES}; do
    acc="${s%%:*}"
    zcat "Raw_seq/mori/${acc}/${acc}_1.fastq.gz" | head -"${READS}" | gzip -1 \
        > "${P}/in_all/${acc}.fastq.gz"
    printf '  %-12s %s\n' "${acc}" "$(du -h "${P}/in_all/${acc}.fastq.gz" | cut -f1)"
done

echo "id,trait" > "${P}/trait.csv"
for s in ${SAMPLES}; do
    printf '%s.fastq.gz,%s\n' "${s%%:*}" "${s##*:}" >> "${P}/trait.csv"
done
echo "=== trait file"
cat "${P}/trait.csv"

echo
echo "=== A: all four in one kmc3 invocation, then the rest"
KmerGO2 all -i "${P}/in_all" -o "${P}/out_all" -t "${P}/trait.csv" \
            -e "${P}/tmp" -m 0 -k 31 -ci 1 -n 8
echo "exit ${?}"
echo "--- out_all:"
ls -la "${P}/out_all" | head -30

echo
echo "=== B: kmc3 one sample at a time into a shared output directory"
for s in ${SAMPLES}; do
    acc="${s%%:*}"
    rm -f "${P}/in_one"/*
    ln -s "${P}/in_all/${acc}.fastq.gz" "${P}/in_one/${acc}.fastq.gz"
    KmerGO2 kmc3 -i "${P}/in_one" -o "${P}/out_sep" -e "${P}/tmp" -k 31 -ci 1 -n 8 \
        2>&1 | tail -2
done
echo "--- out_sep after four separate invocations:"
ls -la "${P}/out_sep" | head -20

echo
echo "=== C: can union and filtering use those separately built databases?"
cp "${P}/trait.csv" "${P}/trait_sep.csv"
KmerGO2 union     -i "${P}/in_all" -o "${P}/out_sep" -e "${P}/tmp" -n 8 2>&1 | tail -5
KmerGO2 filtering -i "${P}/in_all" -o "${P}/out_sep" -t "${P}/trait_sep.csv" \
                  -m 0 -n 8 2>&1 | tail -5
echo "--- out_sep after union and filtering:"
ls -la "${P}/out_sep" | head -25

echo
echo "=== disk used by the pilot"
du -sh "${P}"
