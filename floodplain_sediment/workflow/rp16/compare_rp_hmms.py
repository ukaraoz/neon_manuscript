"""Compare HMMs for one ribosomal protein on the same protein sets.

Usage: compare_rp_hmms.py models.tsv sample1 [sample2 ...]
models.tsv columns: name, cutoff_type, cutoff, model_length, scope
  cutoff_type: full   = full-sequence score >= cutoff (TIGRFAM TC, Pfam GA, KOfam "full", custom TC)
               domain = best single-domain score >= cutoff (KOfam "domain")
               evalue = full-sequence E-value <= cutoff (models without a cutoff, e.g. GraftM ACE HMMs)
  scope: whole (model spans the protein) or part (domain-only model, e.g. Pfam N/C-terminal)
Expects <sample>.<name>.tbl and <sample>.<name>.domtbl (one hmmsearch per model) in the working directory.

A called protein is "complete" if some whole-protein model covers >= 80% of its own length on it.
Writes called_proteins.tsv and summary.tsv (one row per sample x model), prints a readable report."""
import sys, collections

models = [l.rstrip("\n").split("\t") for l in open(sys.argv[1]) if l.strip() and not l.startswith("#")]
names = [m[0] for m in models]
whole = [m[0] for m in models if m[4] == "whole"]
COMPLETE = 0.8

prot = open("called_proteins.tsv", "w")
prot.write("sample\tprotein\tprotein_len\tcomplete\tcalled_by\t" + "\t".join(f"score_{n}" for n in names) + "\t" +
           "\t".join(f"hmmcov_{n}" for n in names) + "\n")
summ = open("summary.tsv", "w")
summ.write("sample\tmodel\tcutoff_type\tcutoff\tcalled\tcalled_complete\tcalled_fragment\tunion_complete\tunion_fragment\t"
           "missed_complete\tmedian_len_called\tonly_this_model\n")

for s in sys.argv[2:]:
    full = collections.defaultdict(dict); ev = collections.defaultdict(dict); dom = collections.defaultdict(dict)
    cov = collections.defaultdict(dict); plen = {}
    for name, ctype, cut, mlen, scope in models:
        for l in open(f"{s}.{name}.tbl"):
            if l.startswith("#"): continue
            f = l.split(); full[f[0]][name] = float(f[5]); ev[f[0]][name] = float(f[4])
        segs = collections.defaultdict(set)
        for l in open(f"{s}.{name}.domtbl"):
            if l.startswith("#"): continue
            f = l.split(); t = f[0]; plen[t] = int(f[2])
            dom[t][name] = max(dom[t].get(name, -1e9), float(f[13]))
            segs[t].update(range(int(f[15]), int(f[16]) + 1))
        for t, v in segs.items(): cov[t][name] = len(v) / int(mlen)

    def called(t, m):
        name, ctype, cut, _, _ = m
        if name not in full[t]: return False
        if ctype == "full": return full[t][name] >= float(cut)
        if ctype == "domain": return dom[t].get(name, -1e9) >= float(cut)
        return ev[t][name] <= float(cut)

    calls = {t: [m[0] for m in models if called(t, m)] for t in full}
    calls = {t: v for t, v in calls.items() if v}
    complete = {t: any(cov[t].get(n, 0) >= COMPLETE for n in whole) for t in calls}
    uc = sum(complete.values()); uf = len(calls) - uc

    print(f"\n=== {s}: {len(calls)} proteins called by >= 1 model ({uc} complete, {uf} fragments)")
    print(f"  {'model':26s} {'called':>7s} {'complete':>9s} {'fragment':>9s} {'missed complete':>16s} {'only this':>10s}  median len")
    for n, ctype, cut, mlen, scope in models:
        hit = [t for t in calls if n in calls[t]]
        hc = sum(1 for t in hit if complete[t]); hf = len(hit) - hc
        only = sum(1 for t in hit if calls[t] == [n])
        L = sorted(plen[t] for t in hit); med = L[len(L) // 2] if L else 0
        print(f"  {n:26s} {len(hit):7d} {hc:9d} {hf:9d} {uc - hc:16d} {only:10d}  {med}" + ("   (domain-only model)" if scope == "part" else ""))
        summ.write(f"{s}\t{n}\t{ctype}\t{cut}\t{len(hit)}\t{hc}\t{hf}\t{uc}\t{uf}\t{uc - hc}\t{med}\t{only}\n")
    combo = collections.Counter("+".join(v) for t, v in calls.items() if complete[t])
    print("  complete proteins, called-by combinations:")
    for k, v in combo.most_common(8): print(f"    {v:4d}  {k}")
    for t, v in sorted(calls.items()):
        prot.write(f"{s}\t{t}\t{plen.get(t, '')}\t{int(complete[t])}\t{'+'.join(v)}\t" +
                   "\t".join(f"{full[t].get(n, '')}" for n in names) + "\t" + "\t".join(f"{cov[t].get(n, 0):.2f}" for n in names) + "\n")
prot.close(); summ.close()
