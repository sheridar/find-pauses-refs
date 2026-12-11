#! /usr/bin/env bash

# Download the GTF or genome sequence from Ensembl
#
# Usage: download_ensembl.sh gtf|fasta URL OUT [MD5]
#
# * The file is checked using the checksums provided by Ensembl (the
#   CHECKSUMS file in the same directory as the file), and using MD5 (the md5
#   checksum of the compressed file) when it is provided.
# * gtf, the file is decompressed.
# * fasta, the file is decompressed, chr is added to the name of each
#   sequence so the names match the names used for the gene lists (1 > chr1,
#   MT > chrMT, KI270728.1 > chrKI270728.1), and a fasta index (OUT.fai) is
#   created. The index is used as the chromosome sizes file.

set -o pipefail -o nounset -o errexit

type=$1
url=$2
out=$3
md5=${4:-}

mkdir -p "$(dirname "$out")"

# Files are downloaded to a temporary directory next to the output file and
# are only moved into place when all steps have finished
tmp_dir=$(mktemp -d "$(dirname "$out")/download.XXXXXX")

trap 'rm -rf "$tmp_dir"' EXIT

file=$(basename "$url")
gz=$tmp_dir/$file

echo "Downloading $url" >&2

curl -sS -L --fail --retry 3 -o "$gz" "$url"


# Check the file using the Ensembl checksums (sum)
sums=$tmp_dir/CHECKSUMS

if curl -sS -L --fail --retry 3 -o "$sums" "$(dirname "$url")/CHECKSUMS"
then
    expected=$(awk -v file="$file" '$3 == file {print $1 + 0, $2 + 0}' "$sums")
    observed=$(sum "$gz" | awk '{print $1 + 0, $2 + 0}')

    if [[ -z "$expected" ]]
    then
        echo "WARNING: $file is not listed in CHECKSUMS, the download was not checked" >&2

    elif [[ "$expected" != "$observed" ]]
    then
        echo "ERROR: the checksum for $file ($observed) does not match CHECKSUMS ($expected)" >&2
        exit 1

    else
        echo "Checksum ok: $file ($observed)" >&2
    fi
else
    echo "WARNING: CHECKSUMS could not be downloaded, the download was not checked" >&2
fi


if [[ -n "$md5" ]]
then
    observed=$(md5sum "$gz" | cut -d ' ' -f 1)

    if [[ "$observed" != "$md5" ]]
    then
        echo "ERROR: the md5 checksum for $file ($observed) does not match $md5" >&2
        exit 1
    fi

    echo "md5 ok: $file ($observed)" >&2
fi


tmp_out=$tmp_dir/out

if [[ "$type" == 'gtf' ]]
then
    gzip -dc "$gz" \
        > "$tmp_out"

    mv "$tmp_out" "$out"

elif [[ "$type" == 'fasta' ]]
then
    # Add chr to the sequence names
    # * chr is added to the name and to the name in the location that is
    #   included in the description, e.g.
    #   >1 dna:chromosome chromosome:GRCh38:1:1:248956422:1 REF
    #   >chr1 dna:chromosome chromosome:GRCh38:chr1:1:248956422:1 REF
    gzip -dc "$gz" \
        | awk '
            /^>/ {
                name = substr($1, 2)
                $1   = ">chr" name
                n    = split($3, loc, ":")

                if (n >= 3 && loc[3] == name) {
                    loc[3] = "chr" name
                    $3     = loc[1]

                    for (i = 2; i <= n; i++) $3 = $3 ":" loc[i]
                }
            }
            { print }' \
        > "$tmp_out"

    samtools faidx "$tmp_out"

    mv "$tmp_out.fai" "$out.fai"
    mv "$tmp_out" "$out"

else
    echo "ERROR: type must be gtf or fasta, found '$type'" >&2
    exit 1
fi
