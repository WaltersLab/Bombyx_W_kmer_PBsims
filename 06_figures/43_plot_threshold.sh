#!/bin/bash
#SBATCH --job-name=plot_threshold
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=logs/plot_threshold_%j.out
#SBATCH --error=logs/plot_threshold_%j.err
#
# 43_plot_threshold.sh
#
# Draws the threshold calibration figures from the sweep tables the other
# scripts leave behind, on the cluster, so the figure is made from the files on
# disk rather than from numbers copied out of a log.
#
#   KIND=real   the sweeps written by 41, one per dataset, at
#               Partition/<dataset>_call/sweep.tsv
#   KIND=sim    the sweeps written by 44, one per read set, at
#               Simulation/partition/<dataset>_<sim>_<set>/sweep.tsv
#   KIND=both   whichever of those exist
#
# Light enough for the login node:
#   bash Kmer/scripts/43_plot_threshold.sh
# or through the queue:
#   sbatch --export=ALL,KIND=both Kmer/scripts/43_plot_threshold.sh
#
# plot_threshold.py must sit beside this script.

set -uo pipefail

ROOT="${ROOT:-/scratch/y344n359/Bombyx_W_chromosome}"
KIND="${KIND:-both}"
FIGS="${FIGS:-${ROOT}/Figures}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY_SCRIPT="${HERE}/plot_threshold.py"

mkdir -p "${FIGS}" "${ROOT}/logs"

[[ -s "${PY_SCRIPT}" ]] || { echo "missing ${PY_SCRIPT}" >&2; exit 1; }

# ------------------------------------------------------------------ the python
#
# Needs matplotlib and nothing else. Tried in order, first one that can import
# it wins, so this works whether or not a module is available.

PLOT_ENV="${PLOT_ENV:-/scratch/y344n359/envs/plotting}"

has_mpl() {
    "$1" -c 'import matplotlib' >/dev/null 2>&1
}

PY=""
if [[ -n "${PLOT_PY:-}" ]]; then
    has_mpl "${PLOT_PY}" && PY="${PLOT_PY}"
    [[ -n "${PY}" ]] || echo "PLOT_PY=${PLOT_PY} has no matplotlib" >&2
fi
if [[ -z "${PY}" && -x "${PLOT_ENV}/bin/python" ]] && has_mpl "${PLOT_ENV}/bin/python"; then
    PY="${PLOT_ENV}/bin/python"
fi
if [[ -z "${PY}" ]]; then
    module load python 2>/dev/null || module load anaconda 2>/dev/null || true
    for cand in python3 python; do
        if command -v "${cand}" >/dev/null 2>&1 && has_mpl "$(command -v "${cand}")"; then
            PY="$(command -v "${cand}")"
            break
        fi
    done
fi

if [[ -z "${PY}" ]]; then
    cat >&2 <<EOF
No python with matplotlib found.

Tried: \${PLOT_PY}, ${PLOT_ENV}/bin/python, and python3 after 'module load python'.

Make one once, the same way the sratools env was made:

  conda create -y -p ${PLOT_ENV} -c conda-forge python=3.12 matplotlib

then rerun this script. Nothing else is needed; the plotting uses no other
package and writes with the Agg backend, so it does not want a display.
EOF
    exit 1
fi
echo "python: ${PY} ($("${PY}" -c 'import matplotlib; print("matplotlib", matplotlib.__version__)'))"
echo

# ------------------------------------------------------------------- the data

args_real=()
for ds in p50T p50ma; do
    f="${ROOT}/Partition/${ds}_call/sweep.tsv"
    if [[ -s "${f}" ]]; then
        args_real+=(--sweep "${ds}=${f}")
        printf '  real  %-6s %s (%s rows)\n' "${ds}" "${f}" "$(wc -l < "${f}")"
    else
        printf '  real  %-6s no sweep at %s\n' "${ds}" "${f}"
    fi
done

args_sim=()
if [[ -d "${ROOT}/Simulation/partition" ]]; then
    while IFS= read -r f; do
        [[ -s "${f}" ]] || continue
        dir="$(basename "$(dirname "${f}")")"
        # p50T_pbsim3_female -> "p50T pbsim3", and the W-only variant marked,
        # because the directory name makes an unreadable panel title.
        label="${dir%_female}"
        if [[ "${label}" != "${dir}" ]]; then
            label="${label//_/ }"
        else
            label="${dir%_wonly}"
            label="${label//_/ } (W-only set)"
        fi
        args_sim+=(--sweep "${label}=${f}")
        printf '  sim   %-24s %s (%s rows)\n' "${label}" "${f}" "$(wc -l < "${f}")"
    done < <(find "${ROOT}/Simulation/partition" -mindepth 2 -maxdepth 2 \
                  -name 'sweep.tsv' | sort)
fi
echo

# A figure built from a stale table is worse than no figure, because it looks
# finished. Report the age of every input rather than silently using it.
for spec in ${args_real[@]+"${args_real[@]}"} ${args_sim[@]+"${args_sim[@]}"}; do
    [[ "${spec}" == --sweep ]] && continue
    f="${spec#*=}"
    printf '  %-70s last written %s\n' "$(basename "$(dirname "${f}")")/sweep.tsv" \
        "$(date -r "${f}" '+%F %T')"
done
echo

# -------------------------------------------------------------------- draw it

draw() {
    local kind="$1" out="$2"; shift 2
    (( $# )) || { echo "nothing to plot for ${kind}"; return 0; }
    echo "drawing ${kind} -> ${out}.png and ${out}.pdf"
    "${PY}" "${PY_SCRIPT}" --kind "${kind}" "$@" --out "${out}" || return 1

    # Verify rather than assume. A truncated or empty write leaves a file that
    # still shows up in a listing.
    local bad=0
    for ext in png pdf; do
        local f="${out}.${ext}"
        if [[ ! -s "${f}" ]]; then
            echo "  MISSING ${f}" >&2; bad=1; continue
        fi
        local sz; sz=$(stat -c %s "${f}")
        if (( sz < 5000 )); then
            echo "  SUSPICIOUS ${f} is only ${sz} bytes" >&2; bad=1; continue
        fi
        local magic; magic=$(head -c 4 "${f}" | od -An -tx1 | tr -d ' \n')
        case "${ext}" in
            png) [[ "${magic}" == "89504e47" ]] || { echo "  ${f} is not a PNG" >&2; bad=1; } ;;
            pdf) [[ "${magic}" == "25504446" ]] || { echo "  ${f} is not a PDF" >&2; bad=1; } ;;
        esac
        (( bad )) || printf '  ok  %-60s %s bytes\n' "${f}" "${sz}"
    done
    return "${bad}"
}

rc=0
case "${KIND}" in
    real) draw real "${FIGS}/fig_threshold_real" ${args_real[@]+"${args_real[@]}"} || rc=1 ;;
    sim)  draw sim  "${FIGS}/fig_threshold_sim"  ${args_sim[@]+"${args_sim[@]}"}  || rc=1 ;;
    both)
        draw real "${FIGS}/fig_threshold_real" ${args_real[@]+"${args_real[@]}"} || rc=1
        echo
        draw sim  "${FIGS}/fig_threshold_sim"  ${args_sim[@]+"${args_sim[@]}"}  || rc=1
        ;;
    *) echo "KIND must be real, sim or both" >&2; exit 1 ;;
esac

echo
if (( rc )); then
    echo "finished with problems, see above" >&2
else
    echo "figures in ${FIGS}"
fi
exit "${rc}"
