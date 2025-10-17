#!/bin/bash
set -euo pipefail
# ==============================================
# Find SINE/B2 elements overlapping 3'/5'UTRs
# Annotate whether SINEB2 is on same strand or opposite strand of UTR
# ==============================================

DATADIR="data"
while [[ $# -gt 0 ]]; do
  case "$1" in
    -o|--outdir) DATADIR="$2"; shift 2 ;;
    *) echo "Unknown argument: $1"; echo "Usage: $0 [-o|--outdir <output_directory>]"; exit 1 ;;
  esac
done
mkdir -p "$DATADIR"

# ---------- Input files ----------
GTF="Mus_musculus.GRCm39.113.chr.gtf"
RMSK="rmsk.bed"
FASTA="Mus_musculus.GRCm39.dna.primary_assembly.fa"

# ---------- Step 1: Extract UTRs ----------
UTR_BED="$DATADIR/UTRs.bed"
if [ -s "$GTF" ]; then
  echo "📘 Step 1: Extracting 3'/5'UTR coordinates..."
  awk 'BEGIN{OFS="\t"}
      {feat=tolower($3);
       if(feat=="three_prime_utr" || feat=="five_prime_utr"){
         chrom=$1; if(chrom !~ /^chr/) chrom="chr"chrom;
         start=$4-1; end=$5; strand=$7;
         print chrom,start,end,feat,strand
       }}' "$GTF" > "$UTR_BED"
else
  echo "⚠️ Warning: $GTF not found, using existing $UTR_BED."
fi
echo "✅ UTRs saved to $UTR_BED ($(wc -l < "$UTR_BED") entries)"

# ---------- Step 2: Extract SINE/B2 elements ----------
SINE_BED="$DATADIR/SINEB2.bed"
echo "📘 Step 2: Filtering SINE/B2 elements..."
awk 'BEGIN{OFS="\t"} tolower($4) ~ /sine\/b2/ || tolower($4) ~ /^b2_/ {
    print $1, $2, $3, $4, ".", $6
}' "$RMSK" > "$SINE_BED"
echo "✅ SINEB2 saved to $SINE_BED ($(wc -l < "$SINE_BED") entries)"

# ---------- Step 3: Find all overlaps ----------
INTERSECT_TSV="$DATADIR/SINEB2_UTR_overlaps.tsv"
INTERSECT_BED="$DATADIR/SINEB2_UTR_overlaps.bed"
echo "📘 Step 3: Finding all SINEB2 elements overlapping UTRs..."
bedtools intersect -a "$SINE_BED" -b "$UTR_BED" -wa -wb > "$INTERSECT_TSV"

if [ ! -s "$INTERSECT_TSV" ]; then
  echo "⚠️ No overlaps found. Exiting."
  exit 0
fi

# ---------- Step 4: Prepare genome FASTA ----------
CHR_FASTA="$DATADIR/Mus_musculus_chr.fa"
if [ ! -s "$CHR_FASTA" ]; then
  echo "📘 Converting genome FASTA headers..."
  sed -E 's/^>([^[:space:]]+)/>chr\1/' "$FASTA" > "$CHR_FASTA"
fi
command -v samtools >/dev/null 2>&1 && samtools faidx "$CHR_FASTA"

# ---------- Step 5: Extract FASTA sequences with strand info ----------
# 定义输出目录
SEQDIR="sine_b2_seq"
mkdir -p "$SEQDIR"

echo "Extracting overlapping SINEB2 sequences with strand info..."

awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$4,$6,$7,$8,$9,$10,$11}' "$INTERSECT_TSV" | \
while read -r s_chr s_start s_end s_name s_strand u_chr u_start u_end u_feat u_strand; do
  # 判断链关系
  if [ "$s_strand" == "$u_strand" ]; then
    strand_info="same"
  else
    strand_info="opposite"
  fi

  # 判断UTR类型（3' 或 5'）
  if [[ "$u_feat" == *"three_prime_utr"* ]]; then
    utr_type="three_prime_utr"
  elif [[ "$u_feat" == *"five_prime_utr"* ]]; then
    utr_type="five_prime_utr"
  else
    utr_type="unknown"
  fi

  # 跳过未知类型
  if [ "$utr_type" == "unknown" ]; then
    continue
  fi

  # 确定输出文件
  OUT_FA="$SEQDIR/SINEB2_${utr_type}_${strand_info}.fa"

  # 输出FASTA格式
  {
    echo ">SINEB2_${s_chr}:${s_start}-${s_end}(${s_strand})_overlaps_${utr_type}_${u_chr}:${u_start}-${u_end}(${u_strand})_strand_info=${strand_info}"
    bedtools getfasta -s -fi "$CHR_FASTA" -bed <(echo -e "${s_chr}\t${s_start}\t${s_end}\t.\t.\t${s_strand}") | tail -n +2
  } >> "$OUT_FA"

done

echo "Done. Results saved to:"
echo "  - $SEQDIR/SINEB2_3prime_same.fa"
echo "  - $SEQDIR/SINEB2_3prime_opposite.fa"
echo "  - $SEQDIR/SINEB2_5prime_same.fa"
echo "  - $SEQDIR/SINEB2_5prime_opposite.fa"

# ---------- Step 6: Generate validation FASTA ----------
VAL_FA="$DATADIR/validation.fa"
read -r first < "$INTERSECT_TSV" || true
if [ -n "${first:-}" ]; then
  s_chr=$(echo "$first" | awk '{print $1}')
  s_start=$(echo "$first" | awk '{print $2}')
  s_end=$(echo "$first" | awk '{print $3}')
  s_strand=$(echo "$first" | awk '{print $6}')
  u_chr=$(echo "$first" | awk '{print $7}')
  u_start=$(echo "$first" | awk '{print $8}')
  u_end=$(echo "$first" | awk '{print $9}')
  u_strand=$(echo "$first" | awk '{print $12}')
  u_feat=$(echo "$first" | awk '{print $10}')

  if [ "$s_strand" == "$u_strand" ]; then
    strand_info="same"
  else
    strand_info="opposite"
  fi

  {
    echo ">SINEB2_${s_chr}:${s_start}-${s_end}(${s_strand})_overlaps_UTR_${u_feat}_${u_chr}:${u_start}-${u_end}(${u_strand})_strand_info=${strand_info}"
    bedtools getfasta -s -fi "$CHR_FASTA" -bed <(echo -e "${s_chr}\t${s_start}\t${s_end}\t.\t.\t${s_strand}") | tail -n +2
  } > "$VAL_FA"
  echo "✅ validation.fa generated → $VAL_FA"
else
  echo "⚠️ No overlaps found for validation.fa"
fi

# ---------- Summary ----------
echo -e "\nPipeline complete! Results in: $DATADIR"
printf "• UTRs.bed: %d regions\n" "$(wc -l < "$UTR_BED")"
printf "• SINEB2.bed: %d elements\n" "$(wc -l < "$SINE_BED")"
printf "• SINEB2_UTR_overlaps.tsv: %d overlaps\n" "$(wc -l < "$INTERSECT_TSV")"
echo "• Output FASTA: $(basename "$OPP_FA"), $(basename "$VAL_FA")"