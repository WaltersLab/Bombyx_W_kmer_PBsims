#!/bin/bash
#
# 01_prep_assembly.sh
#
# Downloads one of the six candidate Bombyx assemblies, renames its scaffolds
# to the Bombyx_W_analyses convention, and splits it into three nuclear
# compartments: autosomes, Z, W. Also writes a W-removed reference for the
# negative control, and optionally a mitochondrial compartment.
#
# The split is three-way rather than the two-way W/ZA split used in
# Bombyx_W_analyses, because a ZW female carries two copies of each autosome
# but only one Z and one W. Simulating the whole assembly at a single depth
# would give the W autosomal coverage.
#
# Mitogenome: the one packaged with an assembly is not necessarily the
# sample's own. For p50ma it is the standard B. mori mitogenome (NC_002355.1),
# while the reads show the sequenced insect carries a B. mandarina one. So the
# mito compartment is built from a separate file, config/<assembly>_mito.fa,
# containing the sample's own mitogenome, never from the assembly. If that
# file is absent, no mito compartment is made. It is written as two copies
# joined end to end, so simulated reads can start anywhere on the circle, and
# the circle length is recorded so reads can be capped at it.
#
# Other sequence left out of the simulation:
#   - sequences absent from the rename map are dropped at renaming
#   - sequences in the rename map but in no compartment list are kept in the
#     renamed assembly but not simulated. The report lists them.
#
# Usage, from the project root:
#   bash scripts/01_prep_assembly.sh --list
#   bash scripts/01_prep_assembly.sh p50ma_ASM3026992v2
#   bash scripts/01_prep_assembly.sh --all
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
REGISTRY="${ROOT}/config/assemblies.tsv"
REPO="${ROOT}/Bombyx_W_analyses"
RAW_DIR="${ROOT}/Assemblies/raw"
RENAMED_DIR="${ROOT}/Assemblies/renamed"
SUBSET_DIR="${ROOT}/Assemblies/subsets"
CONFIG="${ROOT}/config"

usage() {
    echo "Usage: $0 <assembly_id> | --list | --all"
    echo
    echo "Available assemblies:"
    awk -F'\t' '!/^#/ && $1!="id" && $1!="" {printf "  %-26s %s\n", $1, $4}' "${REGISTRY}"
}

[[ $# -eq 1 ]] || { usage; exit 1; }
[[ -f "${REGISTRY}" ]] || { echo "Missing registry: ${REGISTRY}" >&2; exit 1; }
[[ "$1" == "--list" ]] && { usage; exit 0; }

if [[ "$1" == "--all" ]]; then
    while IFS=$'\t' read -r id _; do
        [[ "${id}" =~ ^# || "${id}" == "id" || -z "${id}" ]] && continue
        echo; echo "######## ${id} ########"
        bash "$0" "${id}"
    done < "${REGISTRY}"
    exit 0
fi

ASSEMBLY="$1"
URL=$(awk -F'\t' -v a="${ASSEMBLY}" '!/^#/ && $1==a {print $3}' "${REGISTRY}")
[[ -n "${URL}" ]] || { echo "Unknown assembly: ${ASSEMBLY}" >&2; usage; exit 1; }

module purge
module load samtools/1.22.1
mkdir -p "${RAW_DIR}" "${RENAMED_DIR}" "${SUBSET_DIR}" "${CONFIG}"

# --- compartment definitions ----------------------------------------------
for f in W.txt autosomes_Z.txt; do
    [[ -f "${CONFIG}/${f}" ]] || cp "${REPO}/config/${f}" "${CONFIG}/"
done
printf 'ChrZ\n' > "${CONFIG}/Z.txt"
grep -vx 'ChrZ' "${CONFIG}/autosomes_Z.txt" > "${CONFIG}/autosomes.txt"

# --- rename map ------------------------------------------------------------
MAP="${CONFIG}/${ASSEMBLY}_rename_tab.txt"
if [[ ! -f "${MAP}" ]]; then
    src="${REPO}/data_downloads/rename_maps/${ASSEMBLY}_rename_tab.txt"
    [[ -f "${src}" ]] || { echo "No rename map for ${ASSEMBLY} at ${src}" >&2; exit 1; }
    cp "${src}" "${MAP}"
fi

# --- download and recompress ----------------------------------------------
# NCBI ships plain gzip, which samtools cannot index, so convert to bgzip.
RAW="${RAW_DIR}/${ASSEMBLY}.fas.bgz"
if [[ ! -s "${RAW}" ]]; then
    tmp="${RAW_DIR}/${ASSEMBLY}.dl.gz"
    echo "Downloading ${ASSEMBLY} ..."
    wget -q --show-progress -O "${tmp}" "${URL}"
    gunzip -c "${tmp}" | bgzip -@ 4 > "${RAW}"
    rm -f "${tmp}"
fi
[[ -f "${RAW}.fai" ]] || samtools faidx "${RAW}"

# --- rename ----------------------------------------------------------------
# Columns: old_name, length, description, new_name, ...
# Each sequence is extracted by accession and its header rewritten, rather than
# a regex substitution, so there is no room for a partial accession match.
ID_MAP="${CONFIG}/${ASSEMBLY}_id_map.tsv"
awk -F'\t' 'NR>1 && $1!="" && $4!="" {print $1"\t"$4}' "${MAP}" > "${ID_MAP}"

echo
echo "Rename map: $(wc -l < "${ID_MAP}") entries; assembly: $(wc -l < "${RAW}.fai") sequences."
echo "Dropped at renaming (not in the rename map):"
dropped=$(comm -13 <(cut -f1 "${ID_MAP}" | sort) <(cut -f1 "${RAW}.fai" | sort) || true)
if [[ -n "${dropped}" ]]; then echo "${dropped}" | sed 's/^/  /'; else echo "  none"; fi

RENAMED="${RENAMED_DIR}/${ASSEMBLY}_chr.fas"
if [[ ! -s "${RENAMED}.gz" ]]; then
    : > "${RENAMED}"
    while IFS=$'\t' read -r old new; do
        samtools faidx "${RAW}" "${old}" | sed "1s|.*|>${new}|" >> "${RENAMED}"
    done < "${ID_MAP}"
    bgzip -f -@ 4 "${RENAMED}"
    samtools faidx "${RENAMED}.gz"
fi

# --- three-way nuclear split, plus the W-removed negative control ----------
for comp in autosomes Z W; do
    out="${SUBSET_DIR}/${ASSEMBLY}_${comp}.fas"
    samtools faidx "${RENAMED}.gz" $(cat "${CONFIG}/${comp}.txt") > "${out}"
    bgzip -f -@ 4 "${out}"
    samtools faidx "${out}.gz"
done

noW="${SUBSET_DIR}/${ASSEMBLY}_noW.fas"
samtools faidx "${RENAMED}.gz" $(cat "${CONFIG}/autosomes_Z.txt") > "${noW}"
bgzip -f -@ 4 "${noW}"
samtools faidx "${noW}.gz"

# --- mitochondrial compartment, from the sample's own mitogenome -----------
MITO_SRC="${CONFIG}/${ASSEMBLY}_mito.fa"
MITO_OUT="${SUBSET_DIR}/${ASSEMBLY}_mito.fas"
MITO_LEN_FILE="${SUBSET_DIR}/${ASSEMBLY}_mito.circle_length"

if [[ -s "${MITO_SRC}" ]]; then
    nrec=$(grep -c '^>' "${MITO_SRC}")
    [[ "${nrec}" -eq 1 ]] || { echo "${MITO_SRC} must contain exactly one sequence (found ${nrec})" >&2; exit 1; }

    MITO_LEN=$(awk '!/^>/ {gsub(/[ \t\r]/, ""); s += length($0)} END {print s}' "${MITO_SRC}")
    echo "${MITO_LEN}" > "${MITO_LEN_FILE}"

    # Two copies joined end to end, so a read can span the point where the
    # circle was opened. Reads are capped at MITO_LEN in scripts 02 and 04.
    awk '!/^>/ {gsub(/[ \t\r]/, ""); s = s $0}
         END {d = s s; print ">mito"; for (i = 1; i <= length(d); i += 60) print substr(d, i, 60)}' \
        "${MITO_SRC}" > "${MITO_OUT}"
    bgzip -f -@ 4 "${MITO_OUT}"
    samtools faidx "${MITO_OUT}.gz"
else
    # No mitogenome supplied: remove any mito compartment left from an earlier
    # run, so it cannot be simulated by mistake.
    rm -f "${MITO_OUT}.gz" "${MITO_OUT}.gz.fai" "${MITO_OUT}.gz.gzi" "${MITO_LEN_FILE}"
fi

# --- report ----------------------------------------------------------------
echo
echo "=== ${ASSEMBLY} ==="
printf '%-12s %10s %14s\n' "compartment" "sequences" "bp"
total=0
for comp in autosomes Z W; do
    fai="${SUBSET_DIR}/${ASSEMBLY}_${comp}.fas.gz.fai"
    n=$(wc -l < "${fai}")
    bp=$(awk '{s+=$2} END {print s+0}' "${fai}")
    total=$((total + bp))
    printf '%-12s %10s %14s\n' "${comp}" "${n}" "${bp}"
done
printf '%-12s %10s %14s\n' "TOTAL" "" "${total}"

echo
awk -v t="${total}" '{printf "W: %s  %d bp  (%.2f%% of nuclear sequence)\n", $1, $2, 100*$2/t}' \
    "${SUBSET_DIR}/${ASSEMBLY}_W.fas.gz.fai"
awk -F'\t' '$4=="ChrW" {print "   original accession: " $1}' "${MAP}"

echo
if [[ -s "${MITO_SRC}" ]]; then
    echo "Mitogenome: $(head -1 "${MITO_SRC}" | cut -c2- | cut -c1-80)"
    echo "   from ${MITO_SRC}"
    echo "   circle ${MITO_LEN} bp, written as two copies joined ($(awk '{print $2}' "${MITO_OUT}.gz.fai") bp)"
else
    echo "Mitogenome: none. To simulate mitochondrial reads, put the sample's own"
    echo "   mitogenome in ${MITO_SRC} and rerun."
fi

echo
echo "Renamed but in no compartment (kept in the renamed assembly, not simulated):"
outside=$(comm -23 <(cut -f1 "${RENAMED}.gz.fai" | sort) \
                   <(cat "${CONFIG}/autosomes.txt" "${CONFIG}/Z.txt" "${CONFIG}/W.txt" | sort) || true)
if [[ -n "${outside}" ]]; then
    while read -r name; do
        awk -v n="${name}" '$1==n {printf "  %-12s %12d bp\n", $1, $2}' "${RENAMED}.gz.fai"
    done <<< "${outside}"
    [[ -s "${MITO_SRC}" ]] && echo "  (the assembly's own mitogenome is replaced by the one above)"
else
    echo "  none"
fi

# Storage, scaled from the measured p50ma run at the default settings
# (HAP_DEPTH=15, PASS_NUM=12): 461,688,958 bp simulated, about 141 GB of
# PBSIM3 intermediate files before ccs, 12.38 Gbp of HiFi reads after.
# The mito compartment adds under 1% to either.
echo
awk -v t="${total}" 'BEGIN {
    ref = 461688958
    printf "Expected at the default settings (HAP_DEPTH=15, PASS_NUM=12),\n"
    printf "scaled from the measured p50ma run:\n"
    printf "  PBSIM3 intermediate files ~ %.0f GB before ccs, mostly deletable afterwards\n", 141*t/ref
    printf "  HiFi reads after ccs      ~ %.1f Gbp\n", 12.38*t/ref
}'

echo
echo "Subsets: ${SUBSET_DIR}/${ASSEMBLY}_*.fas.gz"
