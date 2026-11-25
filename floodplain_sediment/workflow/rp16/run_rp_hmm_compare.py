"""For each rp16 gene, collect the candidate HMMs listed in rp16_genes.tsv, run them on the test protein sets and compare
their calls with compare_rp_hmms.py.

Usage: run_rp_hmm_compare.py rp16_genes.tsv outdir gene[,gene...]|all
Models per gene (when available):
  rpp            custom HMM in rp_phyloprofiler/data/hmm (trusted cutoff)
  TIGR*          TIGRFAM bacterial and archaeal/eukaryotic models (trusted cutoff)
  PF*            Pfam model (gathering cutoff; domain-only for rplB, rplE, rpsC)
  K*             KOfam profile (ko_list threshold; full or domain score)
  graftm_ACE     search HMM of the ACE GraftM package (no cutoff: E <= 1e-5, GraftM's default)
Test protein sets: IMG proteins on scaffolds >= 1 kb of 3300044761 and 3300034151."""
import csv, os, subprocess, sys, glob, re, urllib.request, tarfile, io

genes_tsv, outdir, which = sys.argv[1:4]
RPP = "/global/homes/u/ukaraoz/bin/rp_phyloprofiler/data/hmm"
R16 = "/global/cfs/cdirs/m3260/refdata/rp16_hmms"
KOF = "/global/cfs/cdirs/m4915/ref_data/kegg/kegg_2022_microtrait/kofam/profiles"
FAA = "/global/cfs/cdirs/m4915/ersynthesis/floodplain_sediment/data/assemblies/faa_gte1kb"
ACE = "https://data.ace.uq.edu.au/public/graftm/7/"
SAMPLES = ["3300044761", "3300034151"]
COMPARE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "compare_rp_hmms.py")
PART = {"rplB", "rplE", "rpsC"}   # genes whose Pfam model covers one domain only

rows = [r for r in csv.DictReader((l for l in open(genes_tsv) if not l.startswith("#")), delimiter="\t")]
if which != "all": rows = [r for r in rows if r["gene"] in which.split(",")]

def run(cmd, **kw): return subprocess.run(cmd, shell=True, check=True, text=True, capture_output=True, **kw).stdout
def field(hmm, key):
    for l in open(hmm):
        if l.startswith(key + " "): return l.split()[1].rstrip(";")
    return None

for r in rows:
    g = r["gene"]; d = os.path.join(outdir, g); os.makedirs(d, exist_ok=True); os.chdir(d)
    models = []   # name, cutoff_type, cutoff, length, scope
    if r["rpp_hmm"] != "-":
        run(f"cp {RPP}/{r['rpp_hmm']} {g}_rpp.hmm"); models.append([f"{g}_rpp", "full", r["rpp_tc"], field(f"{g}_rpp.hmm", "LENG"), "whole"])
    for col in ("tigrfam_bact", "tigrfam_arch_euk"):
        if r[col] != "-":
            run(f"hmmfetch {R16}/rp16.TIGRFAM.hmm {r[col]} > {r[col]}.hmm")
            models.append([r[col], "full", r[col + "_tc"], field(f"{r[col]}.hmm", "LENG"), "whole"])
    if r["pfam"] != "-":
        acc = r["pfam"].split()[0]
        full_acc = run(f"grep '^ACC' {R16}/rp16.pfam.hmm | awk '{{print $2}}' | grep '^{acc}\\.'").split()[0]
        run(f"hmmfetch {R16}/rp16.pfam.hmm {full_acc} > {acc}.hmm")
        models.append([acc, "full", r["pfam_ga"], field(f"{acc}.hmm", "LENG"), "part" if g in PART else "whole"])
    if r["kofam"] != "-":
        ko = r["kofam"]; run(f"cp {KOF}/{ko}.hmm {ko}.hmm")
        models.append([ko, r["kofam_score_type"], r["kofam_threshold"], field(f"{ko}.hmm", "LENG"), "whole"])
    pkg = r["graftm_package"]
    if pkg.startswith("7."):
        if not os.path.exists("graftm_ACE.hmm"):
            data = urllib.request.urlopen(ACE + pkg + ".tar.gz", timeout=300).read()
            with tarfile.open(fileobj=io.BytesIO(data)) as tf:
                tf.extractall("graftm_ACE_pkg")
            import json
            cj = glob.glob("graftm_ACE_pkg/**/CONTENTS.json", recursive=True)[0]
            c = json.load(open(cj)); h = os.path.join(os.path.dirname(cj), c["search_hmms"][0])
            run(f"cp {h} graftm_ACE.hmm")
        models.append(["graftm_ACE", "evalue", "1e-5", field("graftm_ACE.hmm", "LENG"), "whole"])
    with open("models.tsv", "w") as f:
        for m in models: f.write("\t".join(map(str, m)) + "\n")
    for s in SAMPLES:
        for m in models:
            n = m[0]
            if not os.path.exists(f"{s}.{n}.domtbl"):
                run(f"hmmsearch --cpu 8 -E 1e-3 --tblout {s}.{n}.tbl --domtblout {s}.{n}.domtbl -o /dev/null {n if n != f'{g}_rpp' else g + '_rpp'}.hmm {FAA}/{s}.a.gte1kb.faa")
    rep = run(f"python3 {COMPARE} models.tsv {' '.join(SAMPLES)}")
    open("report.txt", "w").write(rep)
    print(f"##### {g} ({r['protein']}): models " + ", ".join(f"{m[0]} [{m[1]} {m[2]}]" for m in models)); print(rep, flush=True)
