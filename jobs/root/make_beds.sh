#!/bin/bash
#SBATCH --job-name=goss_beds
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:30:00
set -euo pipefail

# Per-assembly BED exports from the motif tables. Three BEDs each, kept in their own
# coordinate system (donor vs reference) since they lift to different genomes:
#   *.structural_relocation.bed  donor coords, all translocation/rearrangement calls
#   *.donor_strong.bed           donor coords, strong source distortion
#   *.reference_strong.bed       GRCh38 coords, strong sink distortion
#
# $1 = packet dir (holds <ASM>.motifs.parquet), $2 = one-column assembly manifest.
# Both default to the original 12-assembly SMaHT set so the historical invocation
# (stage J4 of Migrate_GOSSAMER_to_base_pair_units.md, job 43638775) still reproduces.
D="${1:-/scratch/twlab/Juan/GOSSAMER_Data/all_donors}"
MAN="${2:-/scratch/twlab/Juan/GOSSAMER_Data/Parameters/donors_manifest.tsv}"
G=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env/bin/gossamer
mkdir -p "$D/beds"

while read ASM; do
  M="$D/$ASM.motifs.parquet"
  "$G" bed "$M" --family structural_relocation \
       -o "$D/beds/$ASM.structural_relocation.bed"
  "$G" bed "$M" --coordinate donor --motif dispersion --motif orphan_leak --motif dropout \
       -o "$D/beds/$ASM.donor_strong.bed"
  "$G" bed "$M" --coordinate reference --motif compression --motif attraction --motif depletion \
       -o "$D/beds/$ASM.reference_strong.bed"
  echo "  $ASM beds done"
done < "$MAN"

echo "=== all BEDs written to $D/beds/ ==="
wc -l "$D"/beds/*.bed | tail -1
