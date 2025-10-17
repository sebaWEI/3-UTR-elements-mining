OUTDIR="./SINEB2_stats"
mkdir -p "$OUTDIR"

sort -k1,1 -k2,2n "SINEB2.bed" > "$OUTDIR/SINEB2.sorted.bed"

# 合并（只保留座位信息，名字等可以用 -c -o 保留但非必须）
bedtools merge -i "$OUTDIR/SINEB2.sorted.bed" > "$OUTDIR/SINEB2.merged.bed"

GENOME_FA="Mus_musculus.GRCm39.dna.primary_assembly.fa"

# 生成索引（如果已有 .fai 可跳过）
samtools faidx "$GENOME_FA"

# 基因组总长度
GENOME_BP=$(awk '{sum+=$2} END{print sum+0}' "${GENOME_FA}.fai")

# SINEB2 总碱基数（同上）
SINE_BP=$(awk '{sum+=($3-$2)} END{print sum+0}' "$OUTDIR/SINEB2.merged.bed")

PCT=$(awk -v s="$SINE_BP" -v g="$GENOME_BP" 'BEGIN{ if(g==0){print "NaN"} else{printf "%.6f", s/g*100}}')

echo "SINEB2_bp=${SINE_BP}"
echo "Genome_bp=${GENOME_BP}"
echo "SINEB2_percent=${PCT}%"

# 每染色体 SINEB2 bp
awk '{chr=$1; len=$3-$2; chrlen[chr]+=len} END{for(c in chrlen) print c, chrlen[c]}' "$OUTDIR/SINEB2.merged.bed" | sort -k1,1 > "$OUTDIR/SINEB2_perchr.txt"

# 合并 chrom.sizes 得到百分比（需要 chrom.sizes）
awk 'NR==FNR{a[$1]=$2; next} {chr=$1; sbp=$2; g=a[chr]+0; pct=(g>0? sbp/g*100: 0); printf "%s\t%d\t%d\t%.6f%%\n", chr, g, sbp, pct}' "$CHRSIZES" "$OUTDIR/SINEB2_perchr.txt" > "$OUTDIR/SINEB2_perchr_pct.txt"

# 输出示例文件
echo "Per-chromosome results -> $OUTDIR/SINEB2_perchr_pct.txt"