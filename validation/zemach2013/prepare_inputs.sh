#!/bin/bash
# Obtain and prepare the input data of the reconstruction (about 2.5 GB of downloads, 8 GB of output).
#
#   prepare_inputs.sh TAIR8_SOURCE_DIR [DATA_DIR]
#
# DATA_DIR defaults to $DZLAB_PROJECT/data (see README.md). TAIR8_SOURCE_DIR receives
# tair8.at.chromosomes.fas and TAIR8_GFF3_genes_transposons.gff, which are downloaded from TAIR if absent.
# It must already hold chrC.fas and chrM.fas of the 2008 TAIR8 archive: no download location for them could be
# verified, so they are identified by SHA-256 only.
# Reads and published files are downloaded (existing files with the right checksum are kept).
# All inputs and outputs are checked against the SHA-256 sums stored in this script.
set -euo pipefail
SRC=${1:?usage: prepare_inputs.sh TAIR8_SOURCE_DIR [DATA_DIR]}
DATA=${2:-${DZLAB_PROJECT:?set DZLAB_PROJECT or give DATA_DIR}/data}
W=$DATA/Zemach2013/WT_roots
R=$DATA/reference
mkdir -p "$W/published" "$R/TAIR8" "$R/TAIR8_with_organelles"

# --- TAIR8 source files (2008 release) ---
mkdir -p "$SRC"
T='https://www.arabidopsis.org/api/download-files/download?filePath=Genes/TAIR8_genome_release'
[ -f "$SRC/tair8.at.chromosomes.fas" ] || curl -fL -o "$SRC/tair8.at.chromosomes.fas" "$T/tair8.at.chromosomes.fas"
[ -f "$SRC/TAIR8_GFF3_genes_transposons.gff" ] || curl -fL -o "$SRC/TAIR8_GFF3_genes_transposons.gff" "$T/tair8_gff3/TAIR8_GFF3_genes_transposons.gff"
for f in chrC.fas chrM.fas; do [ -f "$SRC/$f" ] || { echo "missing $SRC/$f (TAIR8 archive, see README.md)" >&2; exit 1; }; done
( cd "$SRC" && sha256sum -c - <<'SUMS'
393908ba5092031187e86d6da9ca7f3b241cb52f38500dfb0bb049b3a26219fd  tair8.at.chromosomes.fas
b26d5a2817cd2c49b54d78ddd3de873112b5a2f15c61e61859188a4c3fcdc116  TAIR8_GFF3_genes_transposons.gff
52f49bef6a2833b780f2eca315fc19b58af9ba2b55e6aa94aed08ea6c0b90cf5  chrC.fas
b10b93e56a8b7292949729ed901331e0687f41e737687a5c9364b022285bf9f8  chrM.fas
SUMS
)

# --- reads: European Nucleotide Archive, experiment SRX190991 (GEO sample GSM1014124) ---
fetch() {  # URL FILE MD5
    if [ -f "$2" ] && [ "$(md5sum "$2" | cut -d' ' -f1)" = "$3" ]; then return; fi
    curl -fL -C - -o "$2" "$1"
    [ "$(md5sum "$2" | cut -d' ' -f1)" = "$3" ] || { echo "checksum mismatch: $2" >&2; exit 1; }
}
fetch https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR578/SRR578936/SRR578936.fastq.gz "$W/SRR578936.fastq.gz" a7e4198640e9aae61b9f82a2241abcf2
fetch https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR578/SRR578937/SRR578937.fastq.gz "$W/SRR578937.fastq.gz" 3bc42449156ba4f799fc53cb76cbd86f

# --- published single-cytosine files: GEO GSM1014124 (supplementary files) ---
G=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM1014nnn/GSM1014124/suppl
for f in CG:2880ec5f6918758b34d424f859b843d1bc2eabbfc53baf22c1cdbd4a7a3cb44a \
         CHG:6f5b02044124ccc056b215ecd1744fd132ebe81d6e0ff4484c80f2a147373502 \
         CHH:f19a0a2e5076672a067e19f27b97f8126ed0872c42a6a9383946314980c3131b; do
    n=GSM1014124_wt_roots_bs-seq_${f%%:*}_single-c.gff.gz
    [ -f "$W/published/$n" ] || curl -fL -o "$W/published/$n" "$G/$n"
    echo "${f##*:}  $W/published/$n" | sha256sum -c -
done

# --- legacy input: the two runs concatenated, reads renamed @SRRxxxxxx_NNNNNNNNN/1 (counter per run) ---
if [ ! -f "$W/WT_roots_legacy.fastq" ]; then
    for run in SRR578936 SRR578937; do
        zcat "$W/$run.fastq.gz" | awk -v run=$run 'NR%4==1 {printf "@%s_%09d/1\n", run, ++n; next} NR%4==3 {print "+"; next} {print}'
    done > "$W/WT_roots_legacy.fastq.part"
    mv "$W/WT_roots_legacy.fastq.part" "$W/WT_roots_legacy.fastq"
fi

# --- reference: chromosomes renamed chr1-5 (and chrC, chrM); genes and transposons with lower-case sequence names ---
sed 's/^>\([1-5]\) />chr\1 /' "$SRC/tair8.at.chromosomes.fas" > "$R/TAIR8/TAIR8_chr.fa"
cat "$R/TAIR8/TAIR8_chr.fa" <(sed 's/^>Chr/>chr/' "$SRC/chrC.fas") <(sed 's/^>Chr/>chr/' "$SRC/chrM.fas") \
    > "$R/TAIR8_with_organelles/TAIR8_chr_CM.fa"
for t in gene:gene transposable_element:transposable_element transposable_element_gene:transposable_element_gene; do
    awk -F'\t' -v OFS='\t' -v t="${t%%:*}" '$3==t {$1=tolower($1); print}' "$SRC/TAIR8_GFF3_genes_transposons.gff" \
        > "$R/TAIR8/TAIR8_${t##*:}.gff"
done

# --- checksums of the prepared files ---
( cd "$DATA" && sha256sum -c - <<'SUMS'
2013672b0dbd26a228e1f59399627644b2bee6c7bef405c9cc5ab7868f8ef6ff  reference/TAIR8/TAIR8_chr.fa
315d1f4a3443831985bd27d91295b70d3557891d4ea01acad790f367c366d151  reference/TAIR8/TAIR8_gene.gff
13fc69b58e6a128690b2e9d26c000b83fcfadaec23c00963b0b0249afa606fee  reference/TAIR8/TAIR8_transposable_element.gff
c194323d49a675352169747ac23a51c04eaebc7f8c3b52b50a09cab312411788  reference/TAIR8/TAIR8_transposable_element_gene.gff
840d1f3c4b1e8667e73192e5de366e43a64f1662d82d488eeea3ee9154e44b57  reference/TAIR8_with_organelles/TAIR8_chr_CM.fa
ecbd2bda908aae4685b8ca39d5fbf8cbb33b39986a1a8a144575a3a28b8269bb  Zemach2013/WT_roots/WT_roots_legacy.fastq
SUMS
)
