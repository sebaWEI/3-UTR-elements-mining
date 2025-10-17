#!/bin/bash
set -euo pipefail
# ==============================================
# Find SINE/B2 elements overlapping 3'/5'UTRs (on opposite/template strand)
# Simplified version (no transcript start/end calculation needed)
# ==============================================

OUTDIR="results"
while [[ $# -gt 0 ]]; do
  case "$1" in
    -o|--outdir) OUTDIR="$2"; shift 2 ;;
    *) echo "Unknown argument: $1"; echo "Usage: $0 [-o|--outdir <output_directory>]"; exit 1 ;;
  esac
done
mkdir -p "$OUTDIR"

# ---------- Input files ----------
GTF="Mus_musculus.GRCm39.113.chr.gtf"
RMSK="rmsk.bed"
FASTA="Mus_musculus.GRCm39.dna.primary_assembly.fa"

# ---------- Step 1: Extract UTRs ----------

# ---------- Step 1: Extract UTRs ----------
UTR_BED="$OUTDIR/UTRs.bed"
if [ -s "$GTF" ]; then
  echo "📘 Step 1: Extracting 3'/5'UTR coordinates..."
  awk 'BEGIN{OFS="\t"}
    {feat=tolower($3);
     if(feat=="three_prime_utr" || feat=="five_prime_utr"){
         chrom=$1; if(chrom !~ /^chr/) chrom="chr"chrom;
         start=$4-1; end=$5; strand=$7;
         print chrom, start, end, feat, ".", strand
     }}' "$GTF" > "$UTR_BED"
else
  echo "⚠️ Warning: $GTF not found, using existing $UTR_BED."
fi
echo "✅ UTRs saved to $UTR_BED ($(wc -l < "$UTR_BED") entries)"

# ---------- Step 2: Extract SINE/B2 elements ----------
SINE_BED="$OUTDIR/SINEB2.bed"
echo "📘 Step 2: Filtering SINE/B2 elements..."
awk 'BEGIN{OFS="\t"} tolower($4) ~ /sine\/b2/ || tolower($4) ~ /^b2_/ {
    print $1, $2, $3, $4, ".", $6
}' "$RMSK" > "$SINE_BED"
echo "✅ SINEB2 saved to $SINE_BED ($(wc -l < "$SINE_BED") entries)"

# ---------- Step 3: Find overlaps on opposite strands ----------
INTERSECT_TSV="$OUTDIR/SINEB2_UTR_opposite.tsv"
INTERSECT_BED="$OUTDIR/SINEB2_UTR_opposite.bed"
echo "📘 Step 3: Finding SINEB2 elements overlapping UTRs on opposite strands..."
bedtools intersect -a "$SINE_BED" -b "$UTR_BED" -wa -wb -S > "$INTERSECT_TSV"

if [ ! -s "$INTERSECT_TSV" ]; then
  echo "⚠️ No opposite-strand overlaps found. Exiting."
  exit 0
fi

awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$4,$5,$6}' "$INTERSECT_TSV" > "$INTERSECT_BED"
echo "✅ Opposite-strand overlaps saved to $INTERSECT_BED ($(wc -l < "$INTERSECT_BED") matches)"

# ---------- Step 4: Prepare genome FASTA ----------
CHR_FASTA="$OUTDIR/Mus_musculus_chr.fa"
if [ ! -s "$CHR_FASTA" ]; then
  echo "📘 Converting genome FASTA headers..."
  sed -E 's/^>([^[:space:]]+)/>chr\1/' "$FASTA" > "$CHR_FASTA"
fi
command -v samtools >/dev/null 2>&1 && samtools faidx "$CHR_FASTA"

# ---------- Step 5: Extract FASTA sequences ----------
# ---------- Step 5: Extract FASTA sequences ----------
OPP_FA="$OUTDIR/SINEB2_UTR_opposite.fa"
echo "Extracting overlapping SINEB2 sequences with UTR info in header..."

awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$4,$6,$7,$8,$9,$10,$11,$12}' "$INTERSECT_TSV" | \
while read -r s_chr s_start s_end s_name s_score s_strand u_chr u_start u_end u_name u_feat u_strand; do
  echo ">SINEB2_${s_chr}:${s_start}-${s_end}(${s_strand})_overlaps_UTR_${u_feat}_${u_chr}:${u_start}-${u_end}(${u_strand})"
  bedtools getfasta -s -fi "$CHR_FASTA" -bed <(echo -e "${s_chr}\t${s_start}\t${s_end}\t.\t.\t${s_strand}") | tail -n +2
done > "$OPP_FA"


# ---------- Step 6: Generate validation FASTA ----------
VAL_FA="$OUTDIR/validation.fa"
read -r first < "$INTERSECT_TSV" || true
if [ -n "${first:-}" ]; then
  sineb2_chr=$(echo "$first" | awk '{print $1}')
  sineb2_start=$(echo "$first" | awk '{print $2}')
  sineb2_end=$(echo "$first" | awk '{print $3}')
  sineb2_strand=$(echo "$first" | awk '{print $6}')
  utr_chr=$(echo "$first" | awk '{print $7}')
  utr_start=$(echo "$first" | awk '{print $8}')
  utr_end=$(echo "$first" | awk '{print $9}')
  utr_strand=$(echo "$first" | awk '{print $12}')

  {
    echo ">SINEB2_${sineb2_chr}:${sineb2_start}-${sineb2_end}(${sineb2_strand})"
    bedtools getfasta -s -fi "$CHR_FASTA" -bed <(echo -e "${sineb2_chr}\t${sineb2_start}\t${sineb2_end}\t.\t.\t${sineb2_strand}") | tail -n +2
    echo ">UTR_${utr_chr}:${utr_start}-${utr_end}(${utr_strand})"
    bedtools getfasta -s -fi "$CHR_FASTA" -bed <(echo -e "${utr_chr}\t${utr_start}\t${utr_end}\t.\t.\t${utr_strand}") | tail -n +2
  } > "$VAL_FA"
  echo "✅ validation.fa generated → $VAL_FA"
else
  echo "⚠️ No overlaps found for validation.fa"
fi

# ---------- Summary ----------
echo -e "\nPipeline complete! Results in: $OUTDIR"
printf "• UTRs.bed: %d regions\n" "$(wc -l < "$UTR_BED")"
printf "• SINEB2.bed: %d elements\n" "$(wc -l < "$SINE_BED")"
printf "• SINEB2_UTR_opposite.tsv: %d overlaps\n" "$(wc -l < "$INTERSECT_TSV")"
echo "• Output FASTAs: $(basename "$SINE_FA"), $(basename "$OPP_FA"), $(basename "$VAL_FA")"