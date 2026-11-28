#!/usr/bin/env bash
set -euo pipefail

# Run from FigureS with 6,281 bacterial MAGs and the PhyloPhlAn marker database.
# bash 01_build_global_phylogeny.sh [genomes_dir] [databases_dir] [output_dir]
# Use PhyloPhlAn 3.2.1, Prodigal, DIAMOND, MAFFT, trimAl, and FastTreeMP from PATH.

input=$(realpath -e -- "${1:-bacterial_MAG_FNA}")
databases=$(realpath -e -- "${2:-databases}")
output_dir=${3:-.}
threads=16
expected_mags=6281

for program in prodigal phylophlan diamond mafft trimal FastTreeMP; do
    command -v "$program" >/dev/null || { printf 'Missing executable %s\n' "$program" >&2; exit 1; }
done
[[ -s "$databases/phylophlan/phylophlan.faa" ]] || { echo 'PhyloPhlAn marker database missing' >&2; exit 1; }
[[ $(find "$input" -maxdepth 1 -type f -name '*.fa.gz' | wc -l) -eq "$expected_mags" ]] || {
    printf 'Expected %s compressed bacterial MAGs\n' "$expected_mags" >&2
    exit 1
}

mkdir -p -- "$output_dir"
root=$(realpath -e -- "$output_dir")
genomes="$root/genomes"
proteins="$root/proteins"
prodigal_dir="$root/prodigal"
work="$root/phylophlan_work"
output="$root/phylophlan_output"
final="$root/final"
config="$root/config/phylophlan_diamond_mafft_trimal_fasttree.cfg"
mkdir -p -- "$genomes" "$proteins" "$prodigal_dir" "$work" "$output" "$final" "$root/config"

cat > "$config" <<EOF
[db_aa]
program_name = $(command -v diamond)
params = makedb
threads = --threads
input = --in
output = --db
version = version
command_line = #program_name# #params# #threads# #input# #output#

[map_aa]
program_name = $(command -v diamond)
params = blastp --quiet --threads 1 --outfmt 6 --more-sensitive --id 50 --max-hsps 35 -k 0
input = --query
database = --db
output = --out
version = version
command_line = #program_name# #params# #input# #database# #output#

[msa]
program_name = $(command -v mafft)
params = --quiet --anysymbol --thread 1 --auto
version = --version
command_line = #program_name# #params# #input# > #output#
environment = TMPDIR=/tmp

[trim]
program_name = $(command -v trimal)
params = -gappyout
input = -in
output = -out
version = --version
command_line = #program_name# #params# #input# #output#

[tree1]
program_name = $(command -v FastTreeMP)
params = -quiet -pseudo -spr 4 -mlacc 2 -slownni -fastest -no2nd -mlnni 4 -lg
output = -out
command_line = #program_name# #params# #output# #input#
environment = OMP_NUM_THREADS=16
EOF

decompress_one() {
    local src=$1 name dest tmp
    name=$(basename "$src" .gz)
    dest="$genomes/$name"
    if [[ -s "$dest" ]] && grep -qm1 '^>' "$dest"; then
        return
    fi
    tmp="$dest.tmp.$$"
    gzip -cd -- "$src" > "$tmp" && [[ -s "$tmp" ]] && grep -qm1 '^>' "$tmp" && mv -- "$tmp" "$dest"
}

prodigal_one() {
    local genome=$1 id faa gff tmp_faa tmp_gff
    id=$(basename "$genome" .fa)
    faa="$proteins/$id.faa"
    gff="$prodigal_dir/$id.gff"
    if [[ -s "$faa" && -s "$gff" ]] && grep -qm1 '^>' "$faa"; then
        return
    fi
    tmp_faa="$faa.tmp.$$"
    tmp_gff="$gff.tmp.$$"
    prodigal -q -p meta -i "$genome" -a "$tmp_faa" -f gff -o "$tmp_gff" \
        && [[ -s "$tmp_faa" && -s "$tmp_gff" ]] && grep -qm1 '^>' "$tmp_faa" \
        && mv -- "$tmp_faa" "$faa" && mv -- "$tmp_gff" "$gff"
}
export genomes proteins prodigal_dir
export -f decompress_one prodigal_one

find "$input" -maxdepth 1 -type f -name '*.fa.gz' -print0 \
    | sort -z | xargs -0 -P "$threads" -n 1 bash -c 'decompress_one "$1"' _
diff -u <(find "$input" -maxdepth 1 -type f -name '*.fa.gz' -printf '%f\n' | sed 's/\.gz$//' | sort) \
        <(find "$genomes" -maxdepth 1 -type f -name '*.fa' -size +0c -printf '%f\n' | sort)

find "$genomes" -maxdepth 1 -type f -name '*.fa' -print0 \
    | sort -z | xargs -0 -P "$threads" -n 1 bash -c 'prodigal_one "$1"' _
diff -u <(find "$genomes" -maxdepth 1 -type f -name '*.fa' -printf '%f\n' | sed 's/\.fa$/.faa/' | sort) \
        <(find "$proteins" -maxdepth 1 -type f -name '*.faa' -size +0c -printf '%f\n' | sort)
[[ $(find "$prodigal_dir" -maxdepth 1 -type f -name '*.gff' -size +0c | wc -l) -eq "$expected_mags" ]]

phylophlan -i "$proteins" -o gcMeta_6281 -d phylophlan -t a -f "$config" \
    --diversity high --fast --trim gap_trim --nproc "$threads" \
    --min_num_proteins 1 --min_num_markers 1 --databases_folder "$databases" \
    --data_folder "$work" --output_folder "$output" --proteome_extension .faa --verbose

# Save the unrooted FastTree output and its concatenated alignment.
raw_tree="$output/gcMeta_6281/proteins.tre"
alignment="$output/gcMeta_6281/proteins_concatenated.aln"
[[ -s "$raw_tree" && -s "$alignment" ]]
cp -- "$raw_tree" "$final/gcMeta_6281_bacterial_phylogeny.nwk"
cp -- "$alignment" "$final/gcMeta_6281_bacterial_concatenated_alignment.aln"
