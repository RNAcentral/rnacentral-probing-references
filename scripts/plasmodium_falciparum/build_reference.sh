#!/usr/bin/env bash
# Filter RNAcentral's P. falciparum GFF3 for one release into release<N>/plasmodium_falciparum/reference/.
# Usage, from the repository root: scripts/plasmodium_falciparum/build_reference.sh <release number>
# --no-prefilter: Ensembl Protists records are not on the per-biotype trusted-database lists.
set -euo pipefail
release=$1
sp=plasmodium_falciparum.GCA000002765v3
out=release$release/plasmodium_falciparum
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir -p "$out/reference"
curl -fsSL -o "$tmp/$sp.gff3.gz" "https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/$release.0/genome_coordinates/gff3/$sp.gff3.gz"
python3 scripts/filter_rnacentral_gff3.py --no-prefilter --pirna-max-loci 5 "$tmp/$sp.gff3.gz" "$tmp/filtered.gff3" 2> "$out/filter.log"
python3 scripts/gff3_to_gtf_exons.py --input "$tmp/filtered.gff3" --output "$tmp/filtered.gtf" >> "$out/filter.log"
# rename contigs to the ENA accessions of the pinned genome (pipeline conf/ensembl_genomes.config); sequences are identical
awk -F'\t' -v OFS='\t' 'NR == FNR { if ($0 !~ /^#/) name[$1] = $2; next } /^#/ { print; next } { if (!($1 in name)) { print "unknown contig " $1 > "/dev/stderr"; exit 1 } $1 = name[$1]; print }' \
    scripts/plasmodium_falciparum/contig_names.tsv "$tmp/filtered.gtf" > "$out/reference/$sp.filtered.gtf"
gzip -9 -n -f "$out/reference/$sp.filtered.gtf"
cat "$out/filter.log"
