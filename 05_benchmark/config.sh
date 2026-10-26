# Configuration for 44_simulated_partition.sh
#
# Filled in from what STEP=check found on 22 October 2026. Keys are DATASET:SIM.
# Every later step sources this, so there is one place where the paths live and
# no two steps can disagree about which file they are reading.
#
# What this test is. Jamie asked whether the female-specific k-mers found in the
# real Illumina resequencing data recover W reads in the simulated HiFi sets,
# where the true origin of every read is known. That is a different question
# from the one the project has already answered: the existing simulated
# partition under Kmer/results/<assembly>/<simulator>/sim_partition used a
# female-specific table built by 21_kmer_build.sh from the simulated reads
# themselves. Here the set comes from outside the simulation entirely.
#
# So FEMALE_SET_DB below is the same KMC database behind the six deliverables,
# 1,144,328 31-mers, and it is the same database for both datasets because
# there is only one female-specific set. What differs between the datasets is
# the simulated reads and the assembly their W came from.

declare -A SIM_READS=(
  [p50T:badread]="/scratch/y344n359/Bombyx_W_chromosome/Simulation/p50T_ASM2736675v1/badread/female/p50T_ASM2736675v1_female_hifi.fastq.gz"
  [p50T:pbsim3]="/scratch/y344n359/Bombyx_W_chromosome/Simulation/p50T_ASM2736675v1/pbsim3/female/p50T_ASM2736675v1_female_hifi.fastq.gz"
  [p50ma:badread]="/scratch/y344n359/Bombyx_W_chromosome/Simulation/p50ma_ASM3026992v2/badread/female/p50ma_ASM3026992v2_female_hifi.fastq.gz"
  [p50ma:pbsim3]="/scratch/y344n359/Bombyx_W_chromosome/Simulation/p50ma_ASM3026992v2/pbsim3/female/p50ma_ASM3026992v2_female_hifi.fastq.gz"
)

# Three columns with a header: read_id, compartment, contig. TRUTH_COL=2 and
# TRUTH_W=W in the script, so recall counts the compartment rather than the
# contig name. For p50T pbsim3 that denominator is 7,707 W reads out of 788,287.
declare -A TRUTH=(
  [p50T:badread]="/scratch/y344n359/Bombyx_W_chromosome/Simulation/p50T_ASM2736675v1/badread/female/p50T_ASM2736675v1_female_read_truth.tsv"
  [p50T:pbsim3]="/scratch/y344n359/Bombyx_W_chromosome/Simulation/p50T_ASM2736675v1/pbsim3/female/p50T_ASM2736675v1_female_read_truth.tsv"
  [p50ma:badread]="/scratch/y344n359/Bombyx_W_chromosome/Simulation/p50ma_ASM3026992v2/badread/female/p50ma_ASM3026992v2_female_read_truth.tsv"
  [p50ma:pbsim3]="/scratch/y344n359/Bombyx_W_chromosome/Simulation/p50ma_ASM3026992v2/pbsim3/female/p50ma_ASM3026992v2_female_read_truth.tsv"
)

# The Illumina-derived set, the one behind the deliverables.
declare -A FEMALE_SET_DB=(
  [p50T]="/scratch/y344n359/Bombyx_W_kmer/Kmer/criteria/mori/female_specific"
  [p50ma]="/scratch/y344n359/Bombyx_W_kmer/Kmer/criteria/mori/female_specific"
)

# Left empty on purpose. The W-only subset exists only as a dumped table in the
# deliverables, not as a KMC database, and the female-specific set is the W set
# by construction, so the assembly-labelled subset is not what we are testing.
# Running SETNAME=wonly would need a database built from the dumped table first.
declare -A W_ONLY_SET_DB=(
  [p50T]=""
  [p50ma]=""
)

declare -A FEMALE_REF=(
  [p50T]="/scratch/y344n359/Bombyx_W_chromosome/Assemblies/renamed/p50T_ASM2736675v1_chr.fas.gz"
  [p50ma]="/scratch/y344n359/Bombyx_W_chromosome/Assemblies/renamed/p50ma_ASM3026992v2_chr.fas.gz"
)

# The sequence name in the assembly, which is not the same string as the
# compartment in the truth table. Used only for the window metric.
declare -A W_NAME=(
  [p50T]="ChrW"
  [p50ma]="ChrW"
)

# Left empty on purpose. The u50 sets already exist from the earlier simulation
# work, at Kmer/results/<assembly>/<simulator>/landscape/U50_W.fasta, and the
# u50 criterion does not depend on which k-mer set is under test, so there is no
# reason to realign everything against a male assembly to rebuild them.
declare -A MALE_REF=(
  [p50T]=""
  [p50ma]=""
)

# The u50 sets from the earlier simulation work. U50_W.ids is the full set, not
# the equal-size subsample the landscape comparison used: in landscape/ the
# .sub.ids file is byte-identical to .ids, so that set was the smallest and the
# others were cut down to match it. Only pbsim3 has one; badread would need
# STEP=u50 to build it.
declare -A U50_IDS=(
  [p50T:pbsim3]="/scratch/y344n359/Bombyx_W_chromosome/Kmer/results/p50T_ASM2736675v1/pbsim3/landscape/U50_W.ids"
  [p50ma:pbsim3]="/scratch/y344n359/Bombyx_W_chromosome/Kmer/results/p50ma_ASM3026992v2/pbsim3/landscape/U50_W.ids"
  [p50T:badread]=""
  [p50ma:badread]=""
)
