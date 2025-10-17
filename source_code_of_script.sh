#!/bin/bash
set -euo pipefail
# ==============================================
# Find SINE/B2 elements overlapping 3'/5'UTRs (on opposite/template strand)
# Compatible with GENCODE mouse GTF + UCSC RepeatMasker BED
# Author: Weiziheng (optimized by ChatGPT)
# ==============================================

# ---------- Parse arguments ----------
OUTDIR="results"
while [[ $# -gt 0 ]]; do
  case "$1" in
    -o|--outdir)
      OUTDIR="$2"
      shift 2
      ;;
    *)
      echo "Unknown argument: $1"
      echo "Usage: $0 [-o|--outdir <output_directory>]"
      exit 1
      ;;
  esac
done

mkdir -p "$OUTDIR"

# ---------- Input files ----------
GTF="gencode.vM38.annotation.gtf"
RMSK="rmsk.bed"
FASTA="Mus_musculus.GRCm39.dna.primary_assembly.fa"

if [ ! -s "$RMSK" ]; then
  echo "Error: RepeatMasker BED file ($RMSK) not found."
  exit 1
fi

if [ ! -s "$FASTA" ]; then
  echo "Error: Genome FASTA ($FASTA) not found."
  exit 1
fi

# ---------- Step 1: Extract UTRs ----------
UTR_BED="$OUTDIR/UTRs.bed"
if [ -s "$GTF" ]; then
  echo "Extracting UTR coordinates from $GTF ..."
  awk 'BEGIN{OFS="\t"}
    {feat=tolower($3);
     if (feat ~ /utr/) {
       chrom=$1;
       if(chrom !~ /^chr/) chrom="chr"chrom;
       print chrom, $4-1, $5, $9, ".", $7
     }}' "$GTF" > "$UTR_BED"
else
  echo "Warning: $GTF not found, using existing $UTR_BED."
fi

# Ensure tab-delimited formatting
awk 'BEGIN{OFS="\t"}{$1=$1; print}' "$UTR_BED" > "$OUTDIR/UTRs.tmp" && mv "$OUTDIR/UTRs.tmp" "$UTR_BED"
echo "UTR regions saved to $UTR_BED ($(wc -l < "$UTR_BED") entries)"

# ---------- Step 2: Extract SINE/B2 elements ----------
SINE_BED="$OUTDIR/SINEB2.bed"
echo "Filtering SINE/B2 elements from $RMSK ..."
awk 'BEGIN{OFS="\t"} tolower($4) ~ /sine\/b2/ {print $1,$2,$3,$4,".",$6}' "$RMSK" > "$SINE_BED"
echo "SINEB2 elements saved to $SINE_BED ($(wc -l < "$SINE_BED") entries)"

# ---------- Step 3: Find overlaps on opposite strands ----------
echo "Finding SINEB2 elements overlapping UTRs (on opposite strands)..."
INTERSECT_TSV="$OUTDIR/SINEB2_UTR_opposite.tsv"
INTERSECT_BED="$OUTDIR/SINEB2_UTR_opposite.bed"

bedtools intersect -a "$SINE_BED" -b "$UTR_BED" -wa -wb -S > "$INTERSECT_TSV"

if [ ! -s "$INTERSECT_TSV" ]; then
  echo "No opposite-strand overlaps found. Exiting."
  exit 0
fi

awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$4,$5,$6}' "$INTERSECT_TSV" > "$INTERSECT_BED"
echo "Opposite-strand overlaps saved to $INTERSECT_TSV ($(wc -l < "$INTERSECT_TSV") matches)"

# ---------- Step 4: Prepare genome FASTA ----------
CHR_FASTA="$OUTDIR/Mus_musculus_chr.fa"
if [ ! -s "$CHR_FASTA" ]; then
  echo "🧱 Converting genome FASTA header format..."
  sed -E 's/^>([^[:space:]]+)/>chr\1/' "$FASTA" > "$CHR_FASTA"
fi

if command -v samtools >/dev/null 2>&1; then
  echo "Indexing FASTA..."
  rm -f "$CHR_FASTA.fai"
  samtools faidx "$CHR_FASTA"
else
  echo "Warning: samtools not found, skipping FASTA indexing."
fi

# ---------- Step 5: Extract FASTA sequences ----------
SINE_FA="$OUTDIR/SINEB2.fa"
OPP_FA="$OUTDIR/SINEB2_UTR_opposite.fa"
VAL_FA="$OUTDIR/validation.fa"

echo "Extracting SINEB2 sequences..."
bedtools getfasta -s -name -fi "$CHR_FASTA" -bed "$SINE_BED" -fo "$SINE_FA"

echo "Extracting overlapping SINEB2 sequences (opposite strand)..."
bedtools getfasta -s -name -fi "$CHR_FASTA" -bed "$INTERSECT_BED" -fo "$OPP_FA"

# ---------- Step 6: Generate validation FASTA ----------
echo "Generating validation.fa for first overlap..."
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

  echo "validation.fa generated → $VAL_FA"
else
  echo "No entries found in $INTERSECT_TSV, skipping validation."
fi

# ---------- Summary ----------
echo -e "\n Pipeline complete! Results in: $OUTDIR"
printf "• UTRs.bed: %d regions\n" "$(wc -l < "$UTR_BED")"
printf "• SINEB2.bed: %d elements\n" "$(wc -l < "$SINE_BED")"
printf "• SINEB2_UTR_opposite.tsv: %d overlaps\n" "$(wc -l < "$INTERSECT_TSV")"
echo "• Output FASTAs: $(basename "$SINE_FA"), $(basename "$OPP_FA"), $(basename "$VAL_FA")"