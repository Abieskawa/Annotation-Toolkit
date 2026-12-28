#!/bin/bash
set -e
set -o pipefail
cd ~/output/diamond_nr/nr_update

echo "=== [$(date)] Downloading & decompressing nr (BLAST volumes) ===" | tee download_nr.log
update_blastdb.pl --decompress nr 2>&1 | tee -a download_nr.log

MAXVOL=$(grep -oP 'Decompressing nr\.\K[0-9]+' download_nr.log | sort -n | tail -1)
echo "Max volume detected: $MAXVOL" | tee -a download_nr.log

echo "=== [$(date)] Downloading taxonomy files ===" | tee -a download_nr.log
wget -c https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/accession2taxid/prot.accession2taxid.FULL.gz 2>&1 | tee -a download_nr.log
wget -c https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdmp.zip 2>&1 | tee -a download_nr.log
unzip -o taxdmp.zip nodes.dmp names.dmp 2>&1 | tee -a download_nr.log

echo "=== [$(date)] Dumping FASTA from BLAST volumes ===" | tee -a download_nr.log
blastdbcmd -db nr -dbtype prot -entry all -out nr 2>&1 | tee -a download_nr.log

echo "=== [$(date)] Running diamond makedb ===" | tee diamond_makedb.log
diamond makedb \
  --in nr \
  -d nr.000-${MAXVOL} \
  --taxonmap prot.accession2taxid.FULL.gz \
  --taxonnodes nodes.dmp \
  --taxonnames names.dmp \
  --threads $(nproc) 2>&1 | tee -a diamond_makedb.log

echo "=== [$(date)] Cleaning up intermediate files ===" | tee -a diamond_makedb.log
find . -maxdepth 1 -type f \
  ! -name '*.dmnd' \
  ! -name 'diamond_makedb.log' \
  ! -name 'download_nr.log' \
  ! -name "$(basename "$0")" \
  -delete

echo "=== [$(date)] DONE. Final db: nr.000-${MAXVOL}.dmnd ===" | tee -a diamond_makedb.log
