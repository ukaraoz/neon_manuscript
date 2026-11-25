#!/usr/bin/env python3
"""rp16 gene identification with a model-coverage filter.

For each protein file (one per sample), search the recommended HMM of each of the 16 ribosomal proteins
(rp16_hmm_choice.tsv), assign each protein to at most one gene, and flag fragments by model coverage.

Steps
  1. Build one HMM file with the 16 recommended models; each model's NAME is set to its gene (rplB, ..., rpsS).
     Sources: rp_phyloprofiler custom HMMs ("<gene>_rpp") or Pfam models from the rp16 Pfam file ("PFxxxxx").
  2. hmmsearch every sample (-E 1e-3, --domtblout).
  3. A protein is a hit for a gene if its full-sequence score >= that model's cutoff (custom TC or Pfam GA,
     from rp16_hmm_choice.tsv).
  4. A protein that hits several genes is assigned to the gene with the highest full-sequence score
     (the other hits are kept in the table as "lost_to").
  5. Model coverage = model positions covered by the protein's domain hits (union of hmm_from..hmm_to) divided by the
     model's full-length span (median positions covered by full-length Hug et al. reference proteins; capped at 1).
     The protein passes if coverage >= --min-cov (default 0.5). Fragments below it are kept in the hits table, flagged.

Outputs (in --out)
  rp16_selected.hmm             the 16 models used, named by gene
  hmmsearch/<sample>.domtbl     raw hmmsearch output
  rp16_hits.tsv                 one row per assigned protein: sample, protein, scaffold, gene, protein_len, score,
                                cutoff, model_cov, pass_cov, other genes it also hit
  rp16_counts.tsv               genes x samples: number of proteins passing the coverage filter
  rp16_counts_all.tsv           same, before the coverage filter
  faa/<gene>.faa                passing proteins of each gene, all samples; header >sample|protein
  run_info.txt                  parameters, tool versions, models

Usage
  rp16_identify.py --choice rp16_hmm_choice.tsv --faa-dir DIR [--suffix .a.gte1kb.faa] --out OUTDIR
                   [--min-cov 0.5] [--jobs 16] [--cpu 4] [--samples s1,s2]
"""
import argparse, collections, concurrent.futures as cf, csv, datetime, glob, os, re, subprocess, sys

RPP = "/global/homes/u/ukaraoz/bin/rp_phyloprofiler/data/hmm"
R16_PFAM = "/global/cfs/cdirs/m3260/refdata/rp16_hmms/rp16.pfam.hmm"

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--choice", required=True, help="rp16_hmm_choice.tsv")
ap.add_argument("--faa-dir", required=True)
ap.add_argument("--suffix", default=".a.gte1kb.faa")
ap.add_argument("--out", required=True)
ap.add_argument("--min-cov", type=float, default=0.5)
ap.add_argument("--jobs", type=int, default=16, help="samples searched in parallel")
ap.add_argument("--cpu", type=int, default=4, help="hmmsearch threads per sample")
ap.add_argument("--samples", default="", help="comma-separated subset of sample names")
a = ap.parse_args()

def sh(cmd): return subprocess.run(cmd, shell=True, check=True, text=True, capture_output=True).stdout

os.makedirs(os.path.join(a.out, "hmmsearch"), exist_ok=True); os.makedirs(os.path.join(a.out, "faa"), exist_ok=True)

# ---- 1. models ----
choice = [r for r in csv.DictReader((l for l in open(a.choice) if not l.startswith("#")), delimiter="\t")]
assert len(choice) == 16, f"expected 16 genes in {a.choice}, found {len(choice)}"
models = {}   # gene -> (model id, cutoff, length)
parts = []
for r in choice:
    g, m = r["gene"], r["recommended_model"].split()[0]
    cutoff = float(r["cutoff"].split()[1])
    if m.endswith("_rpp"):
        src = os.path.join(RPP, f"{g}.hmm"); txt = open(src).read()
    elif m.startswith("PF"):
        acc = sh(f"grep '^ACC' {R16_PFAM} | awk '{{print $2}}' | grep '^{m}\\.'").split()[0]
        txt = sh(f"hmmfetch {R16_PFAM} {acc}")
    else:
        sys.exit(f"don't know where to find model {m} for {g}")
    assert len(re.findall(r"^NAME", txt, re.M)) == 1, f"{m}: expected one model"
    txt = re.sub(r"^NAME\s+\S+", f"NAME  {g}", txt, count=1, flags=re.M)
    leng = int(re.search(r"^LENG\s+(\d+)", txt, re.M).group(1))
    models[g] = (m, cutoff, leng); parts.append(txt if txt.endswith("\n") else txt + "\n")
hmm = os.path.join(a.out, "rp16_selected.hmm")
open(hmm, "w").write("".join(parts))

# full-length span of each model: several custom HMMs have many more match states than the protein has residues
# (rpsQ: 259 states for an ~85-aa protein), so coverage is measured against the number of model positions that
# full-length reference proteins (Hug et al. 2016 sequences, rp16_hmms/<gene>/<gene>_Hugetal.faa) actually cover:
# the median over references scoring above the cutoff. Genes without references (rpsJ) use the model length.
os.makedirs(os.path.join(a.out, "span"), exist_ok=True)
span = {}
for g, (m, cutoff, leng) in models.items():
    ref = os.path.join(os.path.dirname(R16_PFAM), g, f"{g}_Hugetal.faa")
    if not os.path.exists(ref):
        span[g] = (leng, "model length (no reference sequences)"); continue
    one = os.path.join(a.out, "span", f"{g}.hmm"); dt = os.path.join(a.out, "span", f"{g}.domtbl")
    sh(f"hmmfetch {hmm} {g} > {one} && hmmsearch --cpu {a.cpu} -E 1e-3 --domtblout {dt} -o /dev/null {one} {ref}")
    cov = collections.defaultdict(set); sc = {}
    for l in open(dt):
        if l.startswith("#"): continue
        f = l.split(); sc[f[0]] = float(f[7]); cov[f[0]].update(range(int(f[15]), int(f[16]) + 1))
    c = sorted(len(cov[t]) for t in sc if sc[t] >= cutoff)
    span[g] = (c[len(c) // 2], f"median over {len(c)} reference proteins") if c else (leng, "model length (no reference passed)")
for g in models: print(f"  {g:5s} model length {models[g][2]:4d}  full-length span {span[g][0]:4d}  ({span[g][1]})")

# ---- 2. search ----
files = sorted(glob.glob(os.path.join(a.faa_dir, "*" + a.suffix)))
samples = {os.path.basename(f)[: -len(a.suffix)]: f for f in files}
if a.samples: samples = {s: samples[s] for s in a.samples.split(",")}
print(f"{datetime.datetime.now():%F %T} {len(samples)} samples, 16 models, min model coverage {a.min_cov}", flush=True)

def search(s):
    out = os.path.join(a.out, "hmmsearch", f"{s}.domtbl")
    if not (os.path.exists(out) and open(out).read().rstrip().endswith("[ok]")):
        sh(f"hmmsearch --cpu {a.cpu} -E 1e-3 --domtblout {out}.tmp -o /dev/null {hmm} {samples[s]} && mv {out}.tmp {out}")
    return s

with cf.ThreadPoolExecutor(a.jobs) as ex:
    for i, s in enumerate(ex.map(search, samples), 1):
        if i % 8 == 0 or i == len(samples): print(f"{datetime.datetime.now():%F %T} searched {i}/{len(samples)}", flush=True)

# ---- 3-5. assign, coverage, outputs ----
hits_out = open(os.path.join(a.out, "rp16_hits.tsv"), "w")
hits_out.write("sample\tprotein\tscaffold\tgene\tmodel\tprotein_len\tscore\tcutoff\tmodel_cov\tpass_cov\talso_hit\n")
genes = [r["gene"] for r in choice]
n_pass = collections.defaultdict(collections.Counter); n_all = collections.defaultdict(collections.Counter)
keep = collections.defaultdict(set)   # sample -> proteins passing, for FASTA
assigned = {}                          # (sample, protein) -> gene
for s in samples:
    score = collections.defaultdict(dict); plen = {}; segs = collections.defaultdict(lambda: collections.defaultdict(set))
    for l in open(os.path.join(a.out, "hmmsearch", f"{s}.domtbl")):
        if l.startswith("#"): continue
        f = l.split(); t, g = f[0], f[3]
        plen[t] = int(f[2]); score[t][g] = float(f[7]); segs[t][g].update(range(int(f[15]), int(f[16]) + 1))
    for t, sc in score.items():
        passing = {g: v for g, v in sc.items() if v >= models[g][1]}
        if not passing: continue
        g = max(passing, key=passing.get)
        cov = min(1.0, len(segs[t][g]) / span[g][0]); ok = cov >= a.min_cov
        scaffold = "_".join(t.split("_")[:-2]) if t.count("_") >= 3 else t
        also = ",".join(f"{h}:{v:.1f}" for h, v in sorted(passing.items(), key=lambda x: -x[1]) if h != g)
        hits_out.write(f"{s}\t{t}\t{scaffold}\t{g}\t{models[g][0]}\t{plen[t]}\t{sc[g]:.1f}\t{models[g][1]}\t{cov:.2f}\t{int(ok)}\t{also}\n")
        n_all[g][s] += 1
        if ok: n_pass[g][s] += 1; keep[s].add(t); assigned[(s, t)] = g
hits_out.close()

for name, tab in (("rp16_counts.tsv", n_pass), ("rp16_counts_all.tsv", n_all)):
    with open(os.path.join(a.out, name), "w") as fh:
        fh.write("gene\t" + "\t".join(samples) + "\n")
        for g in genes: fh.write(g + "\t" + "\t".join(str(tab[g][s]) for s in samples) + "\n")

fa = {g: open(os.path.join(a.out, "faa", f"{g}.faa"), "w") for g in genes}
for s, f in samples.items():
    if not keep[s]: continue
    name = None; seq = []
    def flush():
        if name in keep[s]: fa[assigned[(s, name)]].write(f">{s}|{name}\n" + "".join(seq).replace("*", "") + "\n")
    for l in open(f):
        if l.startswith(">"):
            flush(); name = l[1:].split()[0]; seq = []
        else: seq.append(l.strip())
    flush()
for h in fa.values(): h.close()

with open(os.path.join(a.out, "run_info.txt"), "w") as fh:
    fh.write(f"date\t{datetime.datetime.now():%F %T}\nchoice\t{os.path.abspath(a.choice)}\nfaa_dir\t{a.faa_dir}\nsuffix\t{a.suffix}\n"
             f"samples\t{len(samples)}\nmin_cov\t{a.min_cov}\nhmmsearch\t{sh('hmmsearch -h | sed -n 2p').strip()}\n")
    for g in genes: fh.write(f"model\t{g}\t{models[g][0]}\tcutoff {models[g][1]}\tlength {models[g][2]}\tspan {span[g][0]} ({span[g][1]})\n")

tot_all = sum(sum(c.values()) for c in n_all.values()); tot_pass = sum(sum(c.values()) for c in n_pass.values())
print(f"{datetime.datetime.now():%F %T} done: {tot_all} rp16 proteins assigned, {tot_pass} pass model coverage >= {a.min_cov}")
for g in genes:
    print(f"  {g:5s} {models[g][0]:28s} assigned {sum(n_all[g].values()):6d}  pass {sum(n_pass[g].values()):6d}")
