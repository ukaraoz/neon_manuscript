#!/bin/bash
# Reference set for the rpsC (ribosomal protein uS3) GraftM package, from GTDB r232 species representatives.
# Reconstructed from the commands run on 2026-11-24 (run then as separate steps; the exploratory 97% clustering
# step is omitted here because the final set uses 95%).
#
#   input  : gtdb_r232/ (from fetch_gtdb_rpsC.sh): bac120 TIGR01009.faa (159,641), ar53 TIGR01008.faa (9,168)
#   step 1 : GTDB r232 taxonomy; keep length 150-400 aa and >= 80% coverage of the domain model  -> 165,165
#   step 2 : MMseqs2 easy-cluster at 95% aa identity, 80% coverage                                -> 77,185 clusters
#   step 3 : up to 2 cluster representatives per genus (largest clusters first), plus one fill-in
#            sequence (best model coverage, then longest) for each genus without a representative
#   output : build/rpsC_refs_cap2.faa, .taxonomy.tsv, .selection.tsv                               -> 46,969 seqs
#            (43,289 bacterial, 3,680 archaeal; all 34,928 GTDB r232 genera have their own sequence)
# Next: run_graftm_create.slurm
set -euo pipefail
export PATH=/global/homes/u/ukaraoz/bin/miniconda3/envs/checkm_drep/bin:/global/homes/u/ukaraoz/bin:$PATH
P=/global/cfs/cdirs/m4915/ersynthesis/floodplain_sediment/data/rpsC_graftm_pkg
G=$P/gtdb_r232; H=/global/cfs/cdirs/m4915/ersynthesis/floodplain_sediment/data/rpsC_hmm_compare
T=/global/cfs/cdirs/m4915/ref_data/gtdb/db/release232/taxonomy
B=$P/build; [ -e $B ] && { echo "ABORT $B exists"; exit 1; }; mkdir -p $B; cd $B
echo "mmseqs: $(mmseqs version) | hmmsearch: $(hmmsearch -h | sed -n 2p)"

## step 1: taxonomy + length / model-coverage filter
cp $G/bac120_marker_genes_reps_r232/faa/TIGR01009.faa bac.faa; cp $G/ar53_marker_genes_reps_r232/faa/TIGR01008.faa arc.faa
hmmsearch --cpu 16 -E 1e-5 --domtblout bac.domtbl -o /dev/null $H/TIGR01009.hmm bac.faa
hmmsearch --cpu 16 -E 1e-5 --domtblout arc.domtbl -o /dev/null $H/TIGR01008.hmm arc.faa
cat $T/bac120_taxonomy_r232_reps.tsv $T/ar53_taxonomy_r232_reps.tsv > tax_r232_reps.tsv
python3 - <<'PY'
import collections
def fasta(p):
    s = {}; k = None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"): k = l[1:].split()[0]; s[k] = []
        elif k: s[k].append(l)
    return {k: "".join(v) for k, v in s.items()}
def cov(p, mlen):
    c = collections.defaultdict(set)
    for l in open(p):
        if l.startswith("#"): continue
        f = l.split(); c[f[0]].update(range(int(f[15]), int(f[16]) + 1))
    return {k: len(v) / mlen for k, v in c.items()}
tax = {}
for l in open("tax_r232_reps.tsv"):
    a, t = l.rstrip("\n").split("\t"); tax[a] = "; ".join(x.strip() for x in t.split(";"))
rows = []; counts = collections.Counter()
# model lengths: TIGR01009 212, TIGR01008 195
for dom, fa, dt, mlen in (("Bacteria", "bac.faa", "bac.domtbl", 212), ("Archaea", "arc.faa", "arc.domtbl", 195)):
    seqs = fasta(fa); cv = cov(dt, mlen); counts[f"{dom} input"] += len(seqs)
    for a, s in seqs.items():
        s = s.replace("*", ""); L = len(s); c = cv.get(a, 0.0); t = tax.get(a)
        reason = "no taxonomy" if t is None else ("length <150" if L < 150 else ("length >400" if L > 400 else ("model coverage <0.8" if c < 0.8 else "")))
        if t is not None and not t.startswith("d__" + dom): reason = reason or "domain mismatch"
        counts[f"{dom} " + (reason or "kept")] += 1
        rows.append((a, dom, L, round(c, 3), t or "", reason or "kept", s))
with open("refs_filter_table.tsv", "w") as f:
    f.write("accession\tdomain\tlength\tmodel_coverage\tgtdb_taxonomy\tstatus\n")
    for r in rows: f.write("\t".join(map(str, r[:6])) + "\n")
with open("refs_filtered.faa", "w") as f:
    for r in rows:
        if r[5] == "kept": f.write(f">{r[0]}\n{r[6]}\n")
with open("refs_filtered_taxonomy.tsv", "w") as f:
    for r in rows:
        if r[5] == "kept": f.write(f"{r[0]}\t{r[4]}\n")
for k in sorted(counts): print(f"FILTER {k}: {counts[k]}")
PY
rm -f bac.faa arc.faa

## step 2: 95% aa clustering
mmseqs easy-cluster refs_filtered.faa clu95 tmp_mmseqs95 --min-seq-id 0.95 -c 0.8 --cov-mode 0 --threads 16 -v 1
rm -rf tmp_mmseqs95

## step 3: cap 2 representatives per genus + fill-in for genera without one
python3 - <<'PY'
import collections
tax = dict(l.rstrip("\n").split("\t") for l in open("refs_filtered_taxonomy.tsv"))
info = {}
for i, l in enumerate(open("refs_filter_table.tsv")):
    if i == 0: continue
    f = l.rstrip("\n").split("\t"); info[f[0]] = (float(f[3]), int(f[2]))
seq = {}; k = None
for l in open("refs_filtered.faa"):
    l = l.strip()
    if l.startswith(">"): k = l[1:]; seq[k] = []
    else: seq[k].append(l)
seq = {k: "".join(v) for k, v in seq.items()}
g = lambda a: ";".join(tax[a].split("; ")[:6])
cl = collections.defaultdict(list)
for l in open("clu95_cluster.tsv"):
    r, m = l.split(); cl[r].append(m)
reps_by_gen = collections.defaultdict(list)
for r in cl: reps_by_gen[g(r)].append(r)
for v in reps_by_gen.values(): v.sort(key=lambda r: (-len(cl[r]), r))
chosen = {}
for gen, v in reps_by_gen.items():
    for r in v[:2]: chosen[r] = "cap2_rep"
members_by_gen = collections.defaultdict(list)
for a in tax: members_by_gen[g(a)].append(a)
for gen in set(members_by_gen) - set(reps_by_gen):
    best = max(members_by_gen[gen], key=lambda a: (info[a][0], info[a][1], a)); chosen[best] = "fill_in"
with open("rpsC_refs_cap2.faa", "w") as f:
    for a in sorted(chosen): f.write(f">{a}\n{seq[a]}\n")
with open("rpsC_refs_cap2.taxonomy.tsv", "w") as f:
    for a in sorted(chosen): f.write(f"{a}\t{tax[a]}\n")
with open("rpsC_refs_cap2.selection.tsv", "w") as f:
    f.write("accession\tselection\tgenus\tcluster95_size\tmodel_coverage\tlength\n")
    rep_of = {m: r for r, v in cl.items() for m in v}
    for a in sorted(chosen): f.write(f"{a}\t{chosen[a]}\t{g(a)}\t{len(cl[rep_of[a]])}\t{info[a][0]}\t{info[a][1]}\n")
gens = {g(a) for a in chosen}; allg = set(members_by_gen)
c = collections.Counter(chosen.values()); d = collections.Counter(tax[a].split(";")[0] for a in chosen)
print(f"SELECT {len(chosen)} sequences: {dict(c)} | by domain {dict(d)} | genera with own sequence {len(gens)} of {len(allg)}")
PY
echo "OUT rpsC_refs_cap2.faa: $(grep -c '^>' rpsC_refs_cap2.faa) seqs | taxonomy rows: $(wc -l < rpsC_refs_cap2.taxonomy.tsv)"
