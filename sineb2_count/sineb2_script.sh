FASTA="Mus_musculus.GRCm39.dna.primary_assembly.fa"
CHR_FASTA="Mus_musculus_chr.fa"
if [ ! -s "$CHR_FASTA" ]; then
  sed -E 's/^>([^[:space:]]+)/>chr\1/' "$FASTA" > "$CHR_FASTA"
fi
command -v samtools >/dev/null 2>&1 && samtools faidx "$CHR_FASTA"

bedtools getfasta -fi "$CHR_FASTA" -bed SINEB2.bed -fo output.fa