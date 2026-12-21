#!/usr/bin/env python3
"""Helpers for the CuMMO (pmoA/amoA) reference set and tree placement, steps 06 and 07.

Subcommands (all take the YAML config first):
  cfg       <config> <key.path>                     print a config value (paths resolved as in lib.R)
  resolve   <config> [set] [new|all]                <set>.tsv -> <set>_resolved.tsv (pinned assembly or GenBank accessions);
                                                    set: refs (default, the reference genomes) or refs_amplicons;
                                                    new (default): resolve only rows not yet pinned; all: redo every row
  extract   <config> <domtblout> <out_prefix>       HMM hits -> <out_prefix>.hits.tsv (best CuMMO model per protein)
  refset    <config> <hits.tsv> <proteins.faa> [set]   reference hits -> cummo_<refs|amplicons>_{A,B,C}.faa, _meta.tsv,
                                                    _taxon.tsv, _used.tsv
  select    <config> <out.tsv>                      tree targets + called controls -> genome list with role
  queryset  <config> <hits.tsv> <proteins.faa> <genomes.tsv> <out_dir>   query hits -> query_{A,B,C}.faa, query_meta.tsv
  mask      <aln> <trimal_colnumbering> <prefix> <out>   cut the query sequences of <aln> to trimAl's kept columns
  model     <iqtree_report>                         IQ-TREE best-fit model -> RAxML-NG model string
  summarize <config> <work_dir>                     gappa per-query results -> cummo_placements.tsv, cummo_genome_calls.tsv
"""
import csv, gzip, json, os, re, subprocess, sys
from collections import defaultdict

SUBUNITS = ("A", "B", "C")
CALL = {"PMO": "PMO", "AMO": "AMO", "OUTGROUP": "AMO", "HMO": "neither", "OTHER": "neither", "CONTEXT": "unresolved",
        "UNKNOWN": "unresolved",  # UNKNOWN: a coherent CuMMO clade whose substrate is unknown
        "PXMO": "pXMO"}  # pXMO (pxmABC): extra copy in methanotrophs, function unknown; not used for a genome's AMO/PMO call


def gene_order(labels_subunits):
    """CuMMO operon type from gene order. labels end in <contig>_<n> (prodigal/record order along the contig).
    Genes within 3 positions on one contig form a cluster. An adjacent A-C pair means pmo/amo-type (xmoCAB, or BAC on
    the minus strand); an adjacent B-C pair means pxm-type (pxmABC / CBA); A-B alone fits both. Returns label -> type
    ("xmoCAB", "pxmABC" or "")."""
    loc = defaultdict(list)
    for lab, sub in labels_subunits:
        m = re.match(r"(.*)_(\d+)$", lab)
        if m: loc[m.group(1)].append((int(m.group(2)), sub, lab))
    out = {}
    for genes in loc.values():
        genes.sort(); clusters = [[genes[0]]]
        for g in genes[1:]:
            (clusters[-1].append(g) if g[0] - clusters[-1][-1][0] <= 3 else clusters.append([g]))
        for c in clusters:
            pairs = {frozenset((a[1], b[1])) for a, b in zip(c, c[1:])}
            t = "pxmABC" if frozenset("BC") in pairs and frozenset("AC") not in pairs else \
                ("xmoCAB" if frozenset("AC") in pairs else "")
            for g in c: out[g[2]] = t
    return out


# ---- config (same path rules as lib.R read_config) -----------------------------------------------------------------
def read_config(path):
    import yaml
    cfg = yaml.safe_load(open(path))
    base = os.path.dirname(os.path.abspath(path))
    def res(x, key):
        if isinstance(x, dict): return {k: res(v, k) for k, v in x.items()}
        if isinstance(x, list): return [res(v, key) for v in x]
        if isinstance(x, str) and re.search(r"(_file|_files|_dir)$", key) and not x.startswith(("/", "~")):
            return os.path.normpath(os.path.join(base, x))
        return x
    return {k: res(v, k) for k, v in cfg.items()}

def get(cfg, keypath, default=None):
    v = cfg
    for k in keypath.split("."):
        if not isinstance(v, dict) or v.get(k) is None: return default
        v = v[k]
    return v

def tsv_read(path):
    with open(path) as f: return list(csv.DictReader(f, delimiter="\t"))

def tsv_write(path, rows, cols):
    with open(path, "w") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n"); w.writeheader(); w.writerows(rows)

def safe(s): return re.sub(r"[^A-Za-z0-9._-]", "_", s)

def fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, seq = None, []
    with op(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name: yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else: seq.append(line.strip())
    if name: yield name, "".join(seq)


# ---- resolve: refs.tsv -> refs_resolved.tsv ------------------------------------------------------------------------
LEVEL = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}

def g(d, *keys):  # nested get, camelCase or snake_case
    for k in keys:
        if not isinstance(d, dict): return None
        d = d.get(k, d.get(re.sub(r"([A-Z])", lambda m: "_" + m.group(1).lower(), k)))
    return d

def ncbi_records(query):
    out = subprocess.run(["datasets", "summary", "genome", "taxon", query, "--as-json-lines", "--assembly-version", "latest"],
                         capture_output=True, text=True)
    if out.returncode: return []
    return [json.loads(l) for l in out.stdout.splitlines() if l.strip()]

def ncbi_resolve(query, n):
    recs = ncbi_records(query); filt = None
    if not recs:  # strain-level names: query the genus, keep records whose organism/strain contains the other words
        words = query.split(); recs = ncbi_records(words[0] if words[0] != "Candidatus" else " ".join(words[:2]))
        filt = [w for w in words[1:] if w not in ("sp.", "str.", "Candidatus")]
    rows = []
    for r in recs:
        org = g(r, "organism", "organismName") or ""
        strain = g(r, "organism", "infraspecificNames", "strain") or ""
        if filt and not all(w.lower() in (org + " " + strain).lower() for w in filt): continue
        acc = r.get("accession", "")
        rows.append(dict(accession=acc, organism=(org + (" " + strain if strain and strain not in org else "")).strip(),
                         rank=(0 if (g(r, "assemblyInfo", "refseqCategory") or "").startswith("reference") else 1,
                               0 if acc.startswith("GCF_") else 1, LEVEL.get(g(r, "assemblyInfo", "assemblyLevel"), 4),
                               -int(g(r, "assemblyStats", "contigN50") or 0))))
    rows.sort(key=lambda x: x["rank"])
    seen, out = set(), []
    for r in rows:  # GCA/GCF pairs of one assembly: keep the first
        k = r["accession"][4:].split(".")[0]
        if k not in seen: seen.add(k); out.append(r)
    return out[:n]

def gtdb_resolve(taxon, n, tax_dir):
    reps = set()
    for f in os.listdir(tax_dir):
        if f.endswith("_reps.tsv"): reps |= {l.split("\t")[0] for l in open(os.path.join(tax_dir, f))}
    hits = [l.rstrip("\n").split("\t") for l in open(os.path.join(tax_dir, "gtdb_taxonomy.tsv"))
            if re.search(r"(^|;)" + re.escape(taxon) + r"(;|$)", l.split("\t")[1].strip())]
    hits.sort(key=lambda x: (x[0] not in reps, x[0]))
    return [dict(accession=a[3:], organism=lin.split(";")[-1]) for a, lin in hits[:n]]

def genbank_resolve(query):  # comma-separated nucleotide accessions (records with annotated CDS, e.g. an operon)
    import urllib.request
    accs = [a.strip() for a in query.split(",") if a.strip()]
    import time, urllib.error
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&retmode=json&id=" + ",".join(accs))
    for attempt in range(5):  # E-utilities allow 3 requests/s without an API key; back off on 429
        time.sleep(0.5 + 2 * attempt)
        try: res = json.load(urllib.request.urlopen(url, timeout=60))["result"]; break
        except urllib.error.HTTPError as e:
            if e.code != 429 or attempt == 4: raise
    title = {}
    for k, v in res.items():
        if k == "uids": continue
        title[v["accessionversion"]] = title[v.get("caption", "")] = v.get("title", "")
    return [dict(accession=a, organism=title.get(a, a)[:100]) for a in accs]

def out_prefix(refset): return "cummo_" + ("refs" if refset == "refs" else refset.replace("refs_", ""))

def cmd_resolve(cfg, refset="refs", mode="new"):
    """mode 'new': keep the pinned rows of <set>_resolved.tsv and resolve only ref_ids not in it (rows removed from
    <set>.tsv are dropped); mode 'all': resolve every row again."""
    c = cfg["cummo_tree"]; refs = tsv_read(os.path.join(c["refs_dir"], refset + ".tsv")); out = []
    res_file = os.path.join(c["refs_dir"], refset + "_resolved.tsv")
    old = defaultdict(list)
    if mode == "new" and os.path.exists(res_file) and os.path.getsize(res_file):
        for r in tsv_read(res_file): old[r["ref_id"]].append(r)
    oversample = int(c.get("gtdb_oversample", 4))
    for r in refs:
        n = int(r["max_genomes"])
        if r["ref_id"] in old: out.extend(old[r["ref_id"]]); continue
        if r["source"] == "assembly": got = [dict(accession=r["query"], organism=r["ref_id"])]
        elif r["source"] == "ncbi_taxon": got = ncbi_resolve(r["query"], n)
        elif r["source"] == "genbank": got = genbank_resolve(r["query"])
        elif r["source"] == "gtdb_taxon":  # genomes listed: max_candidates if set, else max_genomes x gtdb_oversample
            got = gtdb_resolve(r["query"], int(r.get("max_candidates") or n * oversample), c["gtdb_taxonomy_dir"])
        else: sys.exit(f"unknown source {r['source']} for {r['ref_id']}")
        print(f"{r['ref_id']}: {len(got)} genome(s)" + ("" if got else "  <-- NOT RESOLVED"), file=sys.stderr)
        for i, x in enumerate(got, 1):
            out.append(dict(ref_id=r["ref_id"], order=i, accession=x["accession"], organism=x["organism"], group=r["group"],
                            clade=r["clade"], max_genomes=n, needs_hit="yes" if r["source"] == "gtdb_taxon" else "no"))
    tsv_write(res_file, out,
              ["ref_id", "order", "accession", "organism", "group", "clade", "max_genomes", "needs_hit"])


# ---- extract: domtblout -> best CuMMO model per protein ------------------------------------------------------------
def cmd_extract(cfg, domtbl, prefix):
    c = cfg["cummo_tree"]; ev = float(c.get("evalue", 1e-10)); mincov = float(c.get("min_hmm_cov", 0.4))
    sub = {r["model"]: r["subunit"] for r in tsv_read(os.path.join(c["refs_dir"], "cummo_models.tsv"))}
    dom = defaultdict(lambda: dict(cov=set()))
    for l in open(domtbl):
        if l.startswith("#"): continue
        f = l.split()
        t, model, qlen, e, score, ie = f[0], f[3], int(f[5]), float(f[6]), float(f[7]), float(f[12])
        d = dom[(t, model)]; d.update(qlen=qlen, e=e, score=score, tlen=int(f[2]))
        if ie <= 1e-3: d["cov"].update(range(int(f[15]), int(f[16]) + 1))
    best = {}
    for (t, model), d in dom.items():
        cov = len(d["cov"]) / d["qlen"]
        if model not in sub or d["e"] > ev or cov < mincov: continue
        if t not in best or d["score"] > best[t]["score"]:
            best[t] = dict(label=t, subunit=sub[model], model=model, evalue=d["e"], score=d["score"],
                           hmm_cov=round(cov, 3), length=d["tlen"])
    tsv_write(prefix + ".hits.tsv", sorted(best.values(), key=lambda x: x["label"]),
              ["label", "subunit", "model", "evalue", "score", "hmm_cov", "length"])
    print(f"{len(best)} CuMMO proteins: " + ", ".join(f"{s}={sum(b['subunit'] == s for b in best.values())}" for s in SUBUNITS),
          file=sys.stderr)


# ---- refset: reference hits -> committed reference files -----------------------------------------------------------
def cmd_refset(cfg, hits_file, faa, refset="refs"):
    c = cfg["cummo_tree"]; d = c["refs_dir"]; op = out_prefix(refset)
    res = tsv_read(os.path.join(d, refset + "_resolved.tsv")); hits = tsv_read(hits_file)
    by_genome = defaultdict(list)
    for h in hits: by_genome[h["label"].split("__")[2]].append(h)  # label REF__<ref_id>__<acc>__<protein>
    keep, meta, used = {}, [], []
    taken = defaultdict(int)
    for r in sorted(res, key=lambda x: (x["ref_id"], int(x["order"]))):
        hs = [h for h in by_genome.get(safe(r["accession"]), []) if h["label"].split("__")[1] == r["ref_id"]]
        if not hs:
            if r["needs_hit"] == "no": print(f"warning: {r['ref_id']} {r['accession']} has no CuMMO hit", file=sys.stderr)
            continue
        if taken[r["ref_id"]] >= int(r["max_genomes"]): continue
        taken[r["ref_id"]] += 1
        used.append(dict(r, **{f"n_{s}": sum(h["subunit"] == s for h in hs) for s in SUBUNITS}))
        order = gene_order([(h["label"], h["subunit"]) for h in hs])
        for h in hs:
            keep[h["label"]] = h["subunit"]
            grp, cl = r["group"], r["clade"]
            if grp == "PMO" and order.get(h["label"]) == "pxmABC": grp, cl = "PXMO", "pXMO"   # pxm copy in a methanotroph
            meta.append(dict(h, ref_id=r["ref_id"], accession=r["accession"], organism=r["organism"], group=grp,
                             clade=cl, taxopath=f"CuMMO;{grp};{cl}", gene_order=order.get(h["label"], "")))
    seqs = {s: [] for s in SUBUNITS}
    for name, seq in fasta(faa):
        if name in keep: seqs[keep[name]].append(f">{name}\n{seq.rstrip('*')}\n")
    for s in SUBUNITS: open(os.path.join(d, f"{op}_{s}.faa"), "w").writelines(seqs[s])
    tsv_write(os.path.join(d, f"{op}_meta.tsv"), meta,
              ["label", "subunit", "ref_id", "accession", "organism", "group", "clade", "taxopath", "gene_order", "model",
               "evalue", "score", "hmm_cov", "length"])
    tsv_write(os.path.join(d, f"{op}_used.tsv"), used,
              ["ref_id", "accession", "organism", "group", "clade", "n_A", "n_B", "n_C"])
    open(os.path.join(d, f"{op}_taxon.tsv"), "w").writelines(f"{m['label']}\t{m['taxopath']}\n" for m in meta)
    for r in tsv_read(os.path.join(d, refset + ".tsv")):
        if not taken[r["ref_id"]]: print(f"warning: no reference genome with CuMMO hits for {r['ref_id']}", file=sys.stderr)
    print(f"{len(used)} reference genomes; proteins " + ", ".join(f"{s}={len(seqs[s])}" for s in SUBUNITS), file=sys.stderr)


# ---- select: genomes to place --------------------------------------------------------------------------------------
def cmd_select(cfg, out):
    t = cfg["trait_matrix"]["out_dir"]; c = cfg["cummo_tree"]; cap = int(c.get("controls_per_family", 5))
    rows = [dict(id=r["id"], role="target", classification=r["classification"])
            for r in tsv_read(os.path.join(t, "pmoA_tree_targets.txt"))]
    targets = {r["id"] for r in rows}
    amopmo = tsv_read(os.path.join(t, "bin2amopmo.txt")); cols = list(amopmo[0].keys()); amo, pmo = cols[2], cols[3]
    fam = defaultdict(list)
    for r in amopmo:
        if r["pmo-amo_OR"] == "1" and r[amo] != "NA" and r["id"] not in targets:
            fam[";".join(r["classification"].split(";")[:5])].append(r)
    for f, rs in sorted(fam.items()):
        for r in sorted(rs, key=lambda x: x["id"])[:cap]:
            rows.append(dict(id=r["id"], role=f"control_AMO{r[amo]}_PMO{r[pmo]}", classification=r["classification"]))
    tsv_write(out, rows, ["id", "role", "classification"])
    print(f"{len(targets)} targets, {len(rows) - len(targets)} controls", file=sys.stderr)


# ---- queryset: query hits -> query fasta per subunit ---------------------------------------------------------------
def cmd_queryset(cfg, hits_file, faa, genomes_file, out_dir):
    hits = {h["label"]: h for h in tsv_read(hits_file)}
    role = {safe(r["id"]): r for r in tsv_read(genomes_file)}
    seqs = {s: [] for s in SUBUNITS}; meta = []
    for name, seq in fasta(faa):
        if name in hits:
            h = hits[name]; gid = name.split("__")[1]
            seqs[h["subunit"]].append(f">{name}\n{seq.rstrip('*')}\n")
            meta.append(dict(h, genome=role[gid]["id"], role=role[gid]["role"], classification=role[gid]["classification"]))
    for s in SUBUNITS: open(os.path.join(out_dir, f"query_{s}.faa"), "w").writelines(seqs[s])
    tsv_write(os.path.join(out_dir, "query_meta.tsv"), meta,
              ["label", "genome", "role", "classification", "subunit", "model", "evalue", "score", "hmm_cov", "length"])
    print("query proteins " + ", ".join(f"{s}={len(seqs[s])}" for s in SUBUNITS), file=sys.stderr)


# ---- mask / model --------------------------------------------------------------------------------------------------
def cmd_mask(aln, colfile, prefix, out):
    cols = [int(x) for x in open(colfile).read().split("\t", 1)[1].replace(",", " ").split()]
    with open(out, "w") as f:
        for name, seq in fasta(aln):
            if name.startswith(prefix): f.write(f">{name}\n{''.join(seq[i] for i in cols)}\n")

def cmd_model(report):
    m = re.search(r"Best-fit model according to \w+: (\S+)", open(report).read())
    if not m: sys.exit("no best-fit model in " + report)
    parts = m.group(1).split("+")
    conv = {"F": "FC", "I": "IO"}
    print("+".join([parts[0]] + [conv.get(p, p) for p in parts[1:]]))


# ---- summarize -----------------------------------------------------------------------------------------------------
def cmd_summarize(cfg, work):
    c = cfg["cummo_tree"]; minlwr = float(c.get("min_alwr", 0.7))
    meta = {m["label"]: m for m in tsv_read(os.path.join(work, "query_meta.tsv"))}
    by_gen = defaultdict(list)
    for m in meta.values(): by_gen[m["genome"]].append((m["label"], m["subunit"]))
    order = {}
    for v in by_gen.values(): order.update(gene_order(v))
    place = []
    for s in SUBUNITS:
        f = os.path.join(work, s, "assign", "per_query.tsv")
        if not os.path.exists(f): continue
        best = {}
        for r in tsv_read(f):
            path = r["taxopath"].split(";"); alwr = float(r["aLWR"])
            for depth in (2, 3):  # group level, clade level
                if len(path) == depth:
                    k = (r["name"], depth)
                    if k not in best or alwr > best[k][1]: best[k] = (";".join(path), alwr)
        for name in {k[0] for k in best}:
            grp, galwr = best.get((name, 2), ("", 0.0)); cl, clwr = best.get((name, 3), ("", 0.0))
            group = grp.split(";")[1] if grp else ""
            call = CALL.get(group, "unresolved") if galwr >= minlwr else "unresolved"
            place.append(dict(meta[name], group=group, group_aLWR=round(galwr, 3), clade=cl.split(";")[-1] if cl else "",
                              clade_aLWR=round(clwr, 3), call=call, gene_order=order.get(name, "")))
    place.sort(key=lambda x: (x["genome"], x["subunit"], x["label"]))
    tsv_write(os.path.join(work, "cummo_placements.tsv"), place,
              ["genome", "role", "classification", "subunit", "label", "length", "hmm_cov", "gene_order", "group",
               "group_aLWR", "clade", "clade_aLWR", "call"])
    per = defaultdict(list)
    for p in place: per[p["genome"]].append(p)
    calls = []
    for gid, ps in sorted(per.items()):
        row = dict(genome=gid, role=ps[0]["role"], classification=ps[0]["classification"])
        for s in SUBUNITS:
            row[s] = ",".join(sorted({f"{p['clade'] or p['group']}({p['group_aLWR']})" for p in ps if p["subunit"] == s}))
        resolved = [p for p in ps if p["call"] not in ("unresolved", "pXMO")]   # pXMO copies do not decide the call
        basis = next((s for s in SUBUNITS if any(p["subunit"] == s for p in resolved)), None)
        found = sorted({p["call"] for p in resolved if p["subunit"] == basis}) if basis else []
        row["basis"] = basis or ""
        row["call"] = found[0] if len(found) == 1 else ("mixed:" + "/".join(found) if found else
                                                        ("pXMO only" if any(p["call"] == "pXMO" for p in ps) else "unresolved"))
        row["note"] = "" if basis == "A" else ("pmoC only, weak" if basis == "C" else (f"based on subunit {basis}" if basis else ""))
        calls.append(row)
    tsv_write(os.path.join(work, "cummo_genome_calls.tsv"), calls,
              ["genome", "role", "classification", "A", "B", "C", "basis", "call", "note"])
    print(f"{len(place)} placed proteins, {len(calls)} genomes", file=sys.stderr)


if __name__ == "__main__":
    a = sys.argv[1:]
    if not a: sys.exit(__doc__)
    cmd = a[0]
    if cmd == "mask": cmd_mask(*a[1:5])
    elif cmd == "model": cmd_model(a[1])
    else:
        cfg = read_config(a[1])
        if cmd == "cfg":
            v = get(cfg, a[2]); print(" ".join(map(str, v)) if isinstance(v, list) else ("" if v is None else v))
        elif cmd == "resolve": cmd_resolve(cfg, *a[2:4])
        elif cmd == "extract": cmd_extract(cfg, a[2], a[3])
        elif cmd == "refset": cmd_refset(cfg, a[2], a[3], *a[4:5])
        elif cmd == "select": cmd_select(cfg, a[2])
        elif cmd == "queryset": cmd_queryset(cfg, a[2], a[3], a[4], a[5])
        elif cmd == "summarize": cmd_summarize(cfg, a[2])
        else: sys.exit(__doc__)
