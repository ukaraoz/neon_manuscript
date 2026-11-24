#!/bin/bash
O=/global/cfs/cdirs/m4915/ersynthesis/floodplain_sediment/data/rpsC_graftm_pkg/gtdb_r232
B=https://data.gtdb.ecogenomic.org/releases/release232/232.0/genomic_files_reps
cd $O
for f in ar53_marker_genes_reps_r232.tar.gz bac120_marker_genes_reps_r232.tar.gz; do
  echo "start $f $(date)"
  curl -sfL --retry 5 "$B/$f" | tar xzvf - --wildcards '*TIGR01009*' '*TIGR01008*' > $f.extracted.txt 2> $f.tar.err
  echo "done $f $(date) | pipe status: ${PIPESTATUS[*]} | extracted: $(cat $f.extracted.txt | tr '\n' ' ')"
done
echo "all done $(date)"; find $O -type f -not -name ".*" -printf "%p %s\n"
