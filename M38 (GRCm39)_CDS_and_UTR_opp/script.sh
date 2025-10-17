#!/bin/bash
set -e

# ==== 输入文件 ====
RMSK="rmsk.bed"
GTF="Mus_musculus.GRCm39.113.chr.gtf"
FASTA="Mus_musculus.GRCm39.dna.primary_assembly.fa"
OUTDIR="./results"
mkdir -p "$OUTDIR"

# ==== Step 1: 提取 CDS，并提取 transcript_id（兼容 macOS awk） ====
CDS_BED="$OUTDIR/CDS_tid.bed"
awk 'BEGIN{OFS="\t"}
     $3=="CDS"{
         tid=$0; sub(/.*transcript_id "/,"",tid); sub(/".*/,"",tid); if(tid=="") tid=".";
         chrom=$1; if(chrom !~ /^chr/) chrom="chr"chrom;
         start=$4-1; end=$5; strand=$7;
         print chrom,start,end,"CDS",tid,strand
}' "$GTF" > "$CDS_BED"
echo "✅ CDS extracted: $(wc -l < "$CDS_BED") entries"

# ==== Step 2: 提取 UTR，并提取 transcript_id ====
UTR_BED="$OUTDIR/UTR_tid.bed"
awk 'BEGIN{OFS="\t"}
     $3=="three_prime_utr" || $3=="five_prime_utr"{
         tid=$0; sub(/.*transcript_id "/,"",tid); sub(/".*/,"",tid); if(tid=="") tid=".";
         chrom=$1; if(chrom !~ /^chr/) chrom="chr"chrom;
         start=$4-1; end=$5; strand=$7;
         print chrom,start,end,"UTR",tid,strand
}' "$GTF" > "$UTR_BED"
echo "✅ UTR extracted: $(wc -l < "$UTR_BED") entries"

# ==== Step 3: 提取 SINE/B2 元件 ====
SINE_BED="$OUTDIR/SINEB2.bed"
awk 'BEGIN{OFS="\t"} tolower($4) ~ /sine\/b2/ || tolower($4) ~ /^b2_/ {
    print $1,$2,$3,$4,".",$6
}' "$RMSK" > "$SINE_BED"
echo "✅ SINEB2 extracted: $(wc -l < "$SINE_BED") entries"

# ==== Step 4: 找出 SINE 与 CDS 和 UTR 的反链重叠 ====
bedtools intersect -a "$SINE_BED" -b "$CDS_BED" -wa -wb -S > "$OUTDIR/SINE_CDS_opp.tsv"
bedtools intersect -a "$SINE_BED" -b "$UTR_BED" -wa -wb -S > "$OUTDIR/SINE_UTR_opp.tsv"

# ==== Step 5: 保留同时与同一 transcript 的 CDS 和 UTR 重叠的 SINE ====
awk 'BEGIN{OFS="\t"}{s=$1":"$2"-"$3; tid=$11; print s,tid}' "$OUTDIR/SINE_CDS_opp.tsv" | sort -u > "$OUTDIR/_sine_tid_cds.txt"
awk 'BEGIN{OFS="\t"}{s=$1":"$2"-"$3; tid=$11; print s,tid}' "$OUTDIR/SINE_UTR_opp.tsv" | sort -u > "$OUTDIR/_sine_tid_utr.txt"

join -t $'\t' <(sort "$OUTDIR/_sine_tid_cds.txt") <(sort "$OUTDIR/_sine_tid_utr.txt") > "$OUTDIR/_sine_tid_both.txt"

# ==== Step 6: 准备 genome FASTA ====
CHR_FASTA="$OUTDIR/Mus_musculus_chr.fa"
if [ ! -s "$CHR_FASTA" ]; then
  sed -E 's/^>([^[:space:]]+)/>chr\1/' "$FASTA" > "$CHR_FASTA"
fi
command -v samtools >/dev/null 2>&1 && samtools faidx "$CHR_FASTA"

# ==== Step 7: 输出反链 SINE/B2 序列 ====
OPP_FA="$OUTDIR/SINEB2_CDS_UTR_opposite.fa"
> "$OPP_FA"

awk 'NR==FNR{key[$1]=1; next} {s=$1":"$2"-"$3; if(key[s]) print $0}' "$OUTDIR/_sine_tid_both.txt" "$SINE_BED" | \
while read -r chr start end name dot strand; do
  echo ">SINEB2_${chr}:${start}-${end}(${strand})"
  bedtools getfasta -s -fi "$CHR_FASTA" -bed <(echo -e "${chr}\t${start}\t${end}\t.\t.\t${strand}") | tail -n +2
done > "$OPP_FA"

echo "✅ Done! FASTA saved to: $OPP_FA"