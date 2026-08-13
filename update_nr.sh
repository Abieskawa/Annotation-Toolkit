#!/bin/bash
set -e

cd ~/output/diamond_nr/nr_update
DATE=$(date +%Y%m%d)

echo "=== [$(date)] Starting nr.gz download ==="
wget -c https://ftp.ncbi.nlm.nih.gov/blast/db/FASTA/nr.gz.md5
wget -c https://ftp.ncbi.nlm.nih.gov/blast/db/FASTA/nr.gz

echo "=== [$(date)] Verifying checksum ==="
md5sum -c nr.gz.md5

echo "=== [$(date)] Downloading taxonomy files ==="
wget -c https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/accession2taxid/prot.accession2taxid.FULL.gz
wget -c https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdmp.zip
unzip -o taxdmp.zip nodes.dmp names.dmp

echo "=== [$(date)] Running diamond makedb ==="
diamond makedb \
  --in nr.gz \
  -d nr_${DATE} \
  --taxonmap prot.accession2taxid.FULL.gz \
  --taxonnodes nodes.dmp \
  --taxonnames names.dmp \
  --threads $(nproc)

echo "=== [$(date)] DONE. New db: nr_${DATE}.dmnd ==="
