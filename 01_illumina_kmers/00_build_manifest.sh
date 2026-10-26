#!/bin/bash
#
# 00_build_manifest.sh
#
# Queries ENA for every accession in Martina's two sample sheets and writes a
# single manifest for the download step. Run it on the login node: it is a
# series of small web requests and needs network access, which compute nodes
# may not have.
#
# What it produces, in config/samples.tsv:
#   species  accession  expected_sex  layout  platform  strategy
#   read_count  base_count  est_coverage  bytes  ftp_1  ftp_2
#
# And on screen, the things worth knowing before downloading anything:
#   - total size, to weigh against the quota
#   - per species and per sex counts, since "absent from all males" is only as
#     good as the number of males
#   - estimated coverage per sample, because a shallow male is worse than no
#     male at all: sequence missing from it by chance looks female specific
#   - anything that is not paired Illumina WGS, or that ENA cannot resolve
#
# Nothing is downloaded here.
#
# This version keeps going when one accession misbehaves rather than dying on
# it, records why in the manifest, and resumes: accessions already present in
# config/samples.tsv are skipped, so it can be rerun after a failure without
# repeating the queries that worked. Delete the manifest to start over, or set
# FRESH=1.
#
#   bash scripts/00_build_manifest.sh
#   FRESH=1 bash scripts/00_build_manifest.sh
#
set -uo pipefail          # deliberately not -e: one bad row must not stop the run

ROOT="/scratch/y344n359/Bombyx_W_kmer"
SHEETS="/work/jwalters/mdalikova/Bmori_kmer_analysis"
GENOME_SIZE="${GENOME_SIZE:-460000000}"   # Bombyx, for the coverage estimate only
MIN_DEPTH="${MIN_DEPTH:-10}"              # below this a sample is flagged, not used
OUT="${ROOT}/config/samples.tsv"
RAW="${ROOT}/config/ena_raw.tsv"
FRESH="${FRESH:-0}"

mkdir -p "${ROOT}/config"

declare -A SHEET=(
    [mori]="${SHEETS}/Bmori_sra.csv"
    [mandarina]="${SHEETS}/Bmandarina_sra.csv"
)

for f in "${SHEET[@]}"; do
    if [[ ! -s "${f}" ]]; then
        echo "Missing sample sheet: ${f}" >&2
        exit 1
    fi
done

FIELDS="run_accession,fastq_bytes,base_count,read_count,library_strategy,instrument_platform,library_layout,fastq_ftp"
HEADER=$'species\taccession\texpected_sex\tlayout\tplatform\tstrategy\tread_count\tbase_count\test_coverage\tbytes\tftp_1\tftp_2'

if [[ "${FRESH}" == "1" ]] || [[ ! -s "${OUT}" ]]; then
    printf '%s\n' "${HEADER}" > "${OUT}"
    : > "${RAW}"
    echo "Starting a fresh manifest."
else
    done_n=$(( $(wc -l < "${OUT}") - 1 ))
    echo "Resuming: ${done_n} accessions already in ${OUT}"
fi
echo

# A numeric field is usable only if it is actually a number.
is_num() { [[ "${1:-}" =~ ^[0-9]+$ ]]; }

# ---------------------------------------------------------------------------
# Query each accession
# ---------------------------------------------------------------------------
for species in mori mandarina; do
    # read the sheet fully first, so a missing trailing newline cannot drop its
    # last row
    mapfile -t rows < "${SHEET[$species]}"

    for row in "${rows[@]}"; do
        row="${row//$'\r'/}"
        [[ -n "${row// /}" ]] || continue

        acc="${row%%,*}"
        sex="${row##*,}"
        acc="${acc// /}"
        sex="${sex// /}"
        [[ -n "${acc}" ]] || continue

        # resume: already recorded?
        if cut -f2 "${OUT}" | grep -qx "${acc}"; then
            continue
        fi

        resp=$(curl -s --max-time 120 --retry 2 --retry-delay 3 \
            "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${acc}&result=read_run&fields=${FIELDS}&format=tsv" \
            2>/dev/null | tail -n +2)

        # --- nothing came back ------------------------------------------------
        if [[ -z "${resp// /}" ]]; then
            printf '%-12s %-10s %-2s  NO RESPONSE FROM ENA\n' "${acc}" "${species}" "${sex}"
            printf '%s\t%s\t%s\tNA\tNA\tNA\tNA\tNA\tNA\t0\tNO_ENA_RECORD\tNA\n' \
                   "${species}" "${acc}" "${sex}" >> "${OUT}"
            sleep 0.3
            continue
        fi

        printf '%s\n' "${resp}" >> "${RAW}"

        # --- more than one run under this accession ---------------------------
        n_lines=$(printf '%s\n' "${resp}" | grep -c .)
        if (( n_lines > 1 )); then
            printf '%-12s %-10s %-2s  %d RUNS UNDER THIS ACCESSION, all recorded\n' \
                   "${acc}" "${species}" "${sex}" "${n_lines}"
        fi

        # Record every run the accession resolves to. An experiment or sample
        # accession can hold several, and silently taking the first would lose
        # data without saying so.
        while IFS=$'\t' read -r r_acc r_bytes r_bases r_reads r_strat r_plat r_layout r_ftp || [[ -n "${r_acc:-}" ]]; do
            [[ -n "${r_acc// /}" ]] || continue

            bytes=$(printf '%s' "${r_bytes:-}" | tr ';' '\n' | awk '{s += $1} END {printf "%d", s+0}')
            ftp1=$(printf '%s' "${r_ftp:-}" | cut -d';' -f1)
            ftp2=$(printf '%s' "${r_ftp:-}" | cut -d';' -f2)
            [[ -z "${ftp1// /}" ]] && ftp1="NO_FASTQ_ON_ENA"
            [[ "${ftp2}" == "${ftp1}" || -z "${ftp2// /}" ]] && ftp2="NA"

            if is_num "${r_bases:-}"; then
                cov=$(awk -v b="${r_bases}" -v g="${GENOME_SIZE}" 'BEGIN {printf "%.1f", b/g}')
            else
                cov="NA"
                r_bases="NA"
            fi
            is_num "${r_reads:-}" || r_reads="NA"

            gb=$(awk -v b="${bytes}" 'BEGIN {printf "%.2f", b/1073741824}')

            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
                   "${species}" "${r_acc}" "${sex}" "${r_layout:-NA}" "${r_plat:-NA}" \
                   "${r_strat:-NA}" "${r_reads}" "${r_bases}" "${cov}" \
                   "${bytes}" "${ftp1}" "${ftp2}" >> "${OUT}"

            flag=""
            [[ "${cov}" != "NA" ]] && awk -v c="${cov}" -v m="${MIN_DEPTH}" \
                'BEGIN {exit !(c < m)}' && flag="  << below ${MIN_DEPTH}x"
            [[ "${ftp1}" == "NO_FASTQ_ON_ENA" ]] && flag="${flag}  << no FASTQ"

            printf '%-12s %-10s %-2s %-7s %8s %9s GB%s\n' \
                   "${r_acc}" "${species}" "${sex}" "${r_layout:-NA}" \
                   "$( [[ "${cov}" == "NA" ]] && echo "NA" || echo "${cov}x" )" \
                   "${gb}" "${flag}"
        done <<< "${resp}"

        sleep 0.3
    done
done

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
echo
echo "=============================================================="
awk -F'\t' -v mind="${MIN_DEPTH}" 'NR > 1 {
    n[$1"\t"$3]++
    bytes += $10
    if ($9 != "NA" && $9 + 0 < mind) {
        shallow[$1"\t"$3]++
        thin = thin sprintf("  %-12s %-10s %-2s %6.1fx\n", $2, $1, $3, $9)
    }
    if ($5 != "ILLUMINA" && $5 != "NA") odd = odd $2" ("$5") "
    if ($4 != "PAIRED"  && $4 != "NA") single = single $2" ("$4") "
    if ($11 == "NO_ENA_RECORD")  missing = missing $2" "
    if ($11 == "NO_FASTQ_ON_ENA") nofq = nofq $2" "
}
END {
    printf "Samples by species and expected sex\n\n"
    printf "  %-12s %-4s %6s %12s\n", "species", "sex", "n", "under " mind "x"
    PROCINFO["sorted_in"] = "@ind_str_asc"
    for (k in n) {
        split(k, p, "\t")
        printf "  %-12s %-4s %6d %12s\n", p[1], p[2], n[k], (k in shallow ? shallow[k] : "-")
    }
    printf "\nTotal download: %.1f GB\n", bytes/1073741824
    if (thin)    printf "\nBelow %sx, usable only after indexcov confirms what they are:\n%s", mind, thin
    if (odd)     printf "\nNot Illumina: %s\n", odd
    if (single)  printf "\nNot paired-end: %s\n", single
    if (missing) printf "\nNo ENA record: %s\n", missing
    if (nofq)    printf "\nNo FASTQ on ENA (submitted format only): %s\n", nofq
}' "${OUT}"
echo "=============================================================="
echo
echo "Manifest : ${OUT}"
echo "Raw ENA  : ${RAW}"
echo
echo "Sex labels are Martina's expectations, not measurements. Every sample"
echo "goes through indexcov before use, and those labelled X carry no"
echo "expectation at all. The male count is the one that matters: a k-mer"
echo "counts as female specific only if no male carries it, so every missing"
echo "or shallow male lets more autosomal sequence through as false W."
