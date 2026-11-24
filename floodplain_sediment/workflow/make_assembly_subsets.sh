#!/bin/bash
# Subsets of the 72 keiluweit IMG assemblies: scaffolds >= 2 kb, and IMG proteins on scaffolds >= 1 kb and >= 2 kb.
A=/global/cfs/cdirs/m4915/ersynthesis/floodplain_sediment/data/assemblies
cd $A || exit 1
for d in gte2kb faa_gte1kb faa_gte2kb; do [ -e $d ] && { echo "ABORT $A/$d exists"; exit 1; }; done
mkdir gte2kb faa_gte1kb faa_gte2kb
T=$A/subsets_stats.tsv
printf "taxon_oid\tscaffolds_gte1kb\tscaffolds_gte2kb\tbp_gte2kb\tproteins_all\tproteins_gte1kb\tproteins_gte2kb\n" > $T.partial
echo "start $(date)"
for f in gte1kb/*.a.gte1kb.fna; do oid=$(basename $f .a.gte1kb.fna)
  # 1) scaffolds >= 2000 bp, and a length list of all >= 1 kb scaffolds
  awk -v out=gte2kb/$oid.a.gte2kb.fna -v lens=$oid.lens.tmp '
    function flush(){ if(id!=""){ print id "\t" len > lens; if(len>=2000){ printf "%s\n%s", hdr, seq > out; n2++; b2+=len } } }
    /^>/{ flush(); hdr=$0; id=substr($1,2); seq=""; len=0; next }
    { seq=seq $0 "\n"; len+=length($0) }
    END{ flush(); printf "%d\t%d\n", n2, b2 > "/dev/stderr" }' $f 2> $oid.g2.tmp
  # 2) proteins whose scaffold is >= 1 kb / >= 2 kb
  awk -v o1=faa_gte1kb/$oid.a.gte1kb.faa -v o2=faa_gte2kb/$oid.a.gte2kb.faa '
    NR==FNR{ L[$1]=$2; next }
    /^>/{ n++; h=substr($1,2); k=split(h,a,"_"); s=a[1]; for(i=2;i<=k-2;i++) s=s "_" a[i]; keep1=(s in L); keep2=keep1 && L[s]>=2000; if(keep1)p1++; if(keep2)p2++ }
    { if(keep1) print > o1; if(keep2) print > o2 }
    END{ printf "%d\t%d\t%d\n", n, p1, p2 > "/dev/stderr" }' $oid.lens.tmp faa/$oid.a.faa 2> $oid.p.tmp
  printf "%s\t%s\t%s\t%s\n" $oid "$(wc -l < $oid.lens.tmp)" "$(cat $oid.g2.tmp)" "$(cat $oid.p.tmp)" >> $T.partial
  rm -f $oid.lens.tmp $oid.g2.tmp $oid.p.tmp
  echo "done $oid $(date +%T)"
done
mv $T.partial $T
echo "all done $(date) | gte2kb: $(ls gte2kb | wc -l) | faa_gte1kb: $(ls faa_gte1kb | wc -l) | faa_gte2kb: $(ls faa_gte2kb | wc -l)"
