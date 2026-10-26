#!/bin/bash
#
# make_repo.sh
#
# Assembles the Bombyx_W_kmer_PBsims repository from the three working trees on
# scratch. Run it once, check what it reports, then git init and push.
#
#   bash make_repo.sh [destination]
#
# Default destination is ~/Bombyx_W_kmer_PBsims. Nothing on scratch is moved or
# changed; everything here is a copy.
#
# What it does NOT do: rename or renumber any script. The scripts cross-refer to
# each other by name, the SLURM logs are named after them, and the write-up
# cites them by number. The organisation comes from the directory each script
# sits in, which costs nothing and breaks nothing. If the numbers should be made
# sequential within each stage that is a separate, deliberate pass, and it needs
# the scripts' internals edited and rerun to confirm, not just a mv.

set -uo pipefail

DEST="${1:-${HOME}/Bombyx_W_kmer_PBsims}"
SIM_ROOT="${SIM_ROOT:-/scratch/y344n359/Bombyx_W_chromosome}"
KMER_ROOT="${KMER_ROOT:-/scratch/y344n359/Bombyx_W_kmer}"
DELIVERABLES="${DELIVERABLES:-/nfs/work/jwalters/Bombyx_K_mer}"

missing=0
copied=0

say()  { printf '%s\n' "$*"; }
head2() { printf '\n=== %s\n' "$*"; }

# take <source> <destination directory> [new name]
take() {
    local src="$1" dir="$2" name="${3:-}"
    local dst="${DEST}/${dir}/${name:-$(basename "${src}")}"
    mkdir -p "$(dirname "${dst}")"
    if [[ ! -e "${src}" ]]; then
        printf '  MISSING  %s\n' "${src}"; missing=$((missing + 1)); return
    fi
    cp -p "${src}" "${dst}"
    copied=$((copied + 1))
    printf '  %-28s <- %s\n' "${dir}/${name:-$(basename "${src}")}" "${src}"
}

say "assembling into ${DEST}"
mkdir -p "${DEST}"

# ===========================================================================
head2 "01_illumina_kmers  (real resequencing to a female-specific k-mer set)"
S="${KMER_ROOT}/scripts"
for f in 00_build_manifest.sh 01_download.sh 02_verify_downloads.sh \
         03_prep_reference.sh 04_align.sh 05_sex_call.sh 06_taxon_check.sh \
         10_kmergo_prep.sh 11_kmergo_run.sh 12_kmer_criteria.sh \
         13_validate_kmers.sh 14_validate_against_W.sh 15_score_reads_real.sh; do
    take "${S}/${f}" 01_illumina_kmers
done
# The per-sample matrix exists in two places and the Kmer one is newer.
take "${SIM_ROOT}/Kmer/scripts/36_kmer_sample_matrix.sh" 01_illumina_kmers

# ===========================================================================
head2 "02_hifi_real  (calling W reads in real HiFi, and the deliverables)"
K="${SIM_ROOT}/Kmer/scripts"
take "${K}/26_confirm_hifi_sex.sh"  02_hifi_real
take "${K}/40_fetch_female_hifi.sh" 02_hifi_real
take "${K}/41_hifi_deliverables.sh" 02_hifi_real
take "${S}/43_package_deliverables.sh" 02_hifi_real

# ===========================================================================
head2 "03_simulation  (building the PacBio read simulations)"
W="${SIM_ROOT}/scripts"
take "${W}/01_prep_assembly.sh"     03_simulation
take "${W}/02_simulate.sh"          03_simulation
take "${W}/03_ccs.sh"               03_simulation
take "${W}/04_simulate_badread.sh"  03_simulation
take "${W}/05_compare_simulators.sh" 03_simulation
take "${K}/20_simulate_male.sh"     03_simulation
take "${K}/29_simulated_read_quality.sh"  03_simulation
take "${K}/30_simulated_read_identity.sh" 03_simulation
for f in filter_N_reads.sh mito_depth.sh tune_mito_length.sh; do
    take "${W}/${f}" 03_simulation/helpers
done

# ===========================================================================
head2 "04_u50_baseline  (the published criterion, and its repeat landscape)"
take "${W}/06_partition_reads.sh"    04_u50_baseline
take "${W}/07_missed_read_repeats.sh" 04_u50_baseline
take "${W}/08_landscape_fidelity.sh"  04_u50_baseline
take "${K}/24_landscape_kmer.sh"      04_u50_baseline
take "${W}/recount_masked.sh"         04_u50_baseline/helpers

# ===========================================================================
head2 "05_benchmark  (the test: Illumina k-mers against simulated reads)"
take "${K}/21_kmer_build.sh"          05_benchmark
take "${K}/22_score_reads.sh"         05_benchmark
take "${K}/23_sweep_k.sh"             05_benchmark
take "${K}/27_compare_sim_real_kmers.sh" 05_benchmark
take "${K}/28_partition_sim_table.sh" 05_benchmark
take "${K}/44_simulated_partition.sh" 05_benchmark
take "${SIM_ROOT}/Simulation/partition/config.sh" 05_benchmark

# ===========================================================================
head2 "06_figures"
take "${K}/43_plot_threshold.sh" 06_figures
take "${K}/plot_threshold.py"    06_figures

# ===========================================================================
head2 "archive  (superseded, exploratory, or shelved; kept for the record)"
for f in 25_complexity_filter.sh 31_full_run_W_reads.sh 32_assemble_W.sh \
         33_real_landscape.sh 34_deliverables.sh 35_test_drr092736.sh \
         37_diagnose_calls.sh 38_sim_assembly_comparison.sh \
         39_apply_kmer_floor.sh 42_mito_insert_test.sh; do
    take "${K}/${f}" archive
done
take "${S}/90_kmergo_pilot.sh" archive

# ===========================================================================
head2 "config  (sample panels)"
for f in "${KMER_ROOT}"/config/*.csv "${KMER_ROOT}"/Kmer/meta/*.csv; do
    [[ -e "${f}" ]] && take "${f}" config/panels
done
for f in "${DELIVERABLES}"/supporting/*.csv; do   # .tsv would duplicate results/deliverables
    [[ -e "${f}" ]] && take "${f}" config/panels
done

# ===========================================================================
head2 "results  (small tables: the evidence behind the write-up)"
take "${SIM_ROOT}/Partition/p50T_call/sweep.tsv"   results/real p50T_sweep.tsv
take "${SIM_ROOT}/Partition/p50ma_call/sweep.tsv"  results/real p50ma_sweep.tsv
take "${SIM_ROOT}/Partition/p50T_call/density_k20.tsv"  results/real p50T_density.tsv
take "${SIM_ROOT}/Partition/p50ma_call/density_k20.tsv" results/real p50ma_density.tsv
for d in p50T_pbsim3 p50T_badread p50ma_pbsim3 p50ma_badread; do
    take "${SIM_ROOT}/Simulation/partition/${d}_female/sweep.tsv"   results/sim "${d}_sweep.tsv"
    take "${SIM_ROOT}/Simulation/partition/${d}_female/density.tsv" results/sim "${d}_density.tsv"
done
for d in p50T_pbsim3 p50ma_pbsim3; do
    for f in "${SIM_ROOT}/Simulation/partition/${d}_female"/windows_k*.tsv; do
        [[ -e "${f}" ]] && take "${f}" results/sim "${d}_$(basename "${f}")"
    done
done
take "${DELIVERABLES}/MANIFEST.txt" results/deliverables
take "${DELIVERABLES}/README.md"    results/deliverables
for f in sex_calls.tsv validated.tsv; do
    take "${DELIVERABLES}/supporting/${f}" results/deliverables
done

# ===========================================================================
head2 "figures"
for f in "${SIM_ROOT}"/Figures/*.png "${SIM_ROOT}"/Figures/*.pdf; do
    [[ -e "${f}" ]] && take "${f}" figures
done

# ===========================================================================
say ""
say "copied ${copied} files, ${missing} missing"
say ""
say "Still to add by hand, from the chat outputs rather than from scratch:"
say "  README.md, .gitignore, config/paths.sh"
say "  doc/        W_kmer_pipeline.docx, build_doc.js"
say "  06_figures/ plot_pipeline.py, plot_accuracy.py"
say "  figures/    fig1_pipeline, fig2_accuracy, fig_sim_full, fig_threshold_real_doc"
say ""
if (( missing )); then
    say "Check every MISSING line above before committing: a file that moved is"
    say "worth chasing, and a file that never existed should come out of this"
    say "script so the next run is clean."
fi
say "Then:"
say "  cd ${DEST} && git init -b main && git add -A && git status"
