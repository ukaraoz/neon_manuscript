import sys, collections
CUT = {"rpS3_Diamond2019": 40.0, "TIGR01009": 114.5, "TIGR01008": 150.25, "K02982": 106.57}
MODELS = list(CUT); SHORT = {"rpS3_Diamond2019": "D", "TIGR01009": "T9", "TIGR01008": "T8", "K02982": "K"}
LEN = {"rpS3_Diamond2019": 231, "TIGR01009": 212, "TIGR01008": 195, "K02982": 284}
rows = []
for oid in sys.argv[1:]:
    sc = collections.defaultdict(dict); cov = collections.defaultdict(dict); plen = {}
    for l in open(f"{oid}.tbl"):
        if l.startswith("#"): continue
        f = l.split(); sc[f[0]][f[2]] = float(f[5])
    for l in open(f"{oid}.domtbl"):
        if l.startswith("#"): continue
        f = l.split(); t, q = f[0], f[3]; plen[t] = int(f[2]); hf, ht = int(f[15]), int(f[16])
        cov[t].setdefault(q, set()).update(range(hf, ht + 1))
    called = {t: {m for m in MODELS if sc[t].get(m, -1e9) >= CUT[m]} for t in sc}
    combos = collections.Counter("+".join(SHORT[m] for m in MODELS if m in c) or "none (below all cutoffs)" for c in called.values())
    print(f"\n######## {oid}: proteins with any hit E<=1e-3: {len(sc)}")
    for m in MODELS:
        s = [sc[t][m] for t in sc if m in sc[t]]; n = sum(1 for t in sc if m in called[t])
        print(f"  {m:18s} cutoff {CUT[m]:7.2f}: called {n:4d} | reported {len(s):4d}, scores {min(s) if s else 0:.0f}-{max(s) if s else 0:.0f}")
    print("  call combinations (D=Diamond2019, T9=TIGR01009, T8=TIGR01008, K=K02982):")
    for k, v in combos.most_common(): print(f"    {k:28s} {v}")
    anyc = [t for t in sc if called[t]]
    for t in anyc:
        best = max(sc[t], key=lambda m: sc[t][m] / LEN[m])
        rows.append([oid, t, plen.get(t, ""), "+".join(SHORT[m] for m in MODELS if m in called[t])] +
                    [f"{sc[t].get(m, ''):}" for m in MODELS] + [f"{len(cov[t].get(m, ())) / LEN[m]:.2f}" if m in cov[t] else "" for m in MODELS])
    # proteins called by D only or K only: show score context
    for lab in ("D", "K", "D+K", "D+T8+K", "D+T8"):
        ex = [r for r in rows if r[0] == oid and r[3] == lab][:4]
        for r in ex: print(f"    e.g. {lab:7s} {r[1]} len={r[2]} scores D/T9/T8/K={r[4]}/{r[5]}/{r[6]}/{r[7]} modelcov D/T9/T8/K={r[8]}/{r[9]}/{r[10]}/{r[11]}")
with open("called_proteins.tsv", "w") as f:
    f.write("\t".join(["sample", "protein", "protein_len", "called_by"] + [f"score_{m}" for m in MODELS] + [f"hmmcov_{m}" for m in MODELS]) + "\n")
    for r in rows: f.write("\t".join(map(str, r)) + "\n")
lens = collections.defaultdict(list)
for r in rows: lens[r[3]].append(int(r[2]))
print("\nprotein length by call combination (median, min-max):")
for k, v in sorted(lens.items(), key=lambda x: -len(x[1])): v.sort(); print(f"  {k:12s} n={len(v):4d} median {v[len(v)//2]} range {v[0]}-{v[-1]}")
