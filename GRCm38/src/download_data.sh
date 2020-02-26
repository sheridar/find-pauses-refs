#! /usr/bin/env bash

gen=GRCh38
janus=rmsheridan@67.177.246.139
ref_dir=/ref/gene_lists/$gen/

rsync -uvrm --progress \
    -e "ssh -p 21983" \
    ~/$ref_dir/*klong.bed $janus:~/$ref_dir/

rsync -uvrm --progress \
    -e "ssh -p 21983" \
    ~/$ref_dir/*ksep.bed $janus:~/$ref_dir/

