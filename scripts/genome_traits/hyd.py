#!/usr/bin/env python3
"""Helpers for the [NiFe]-hydrogenase subgroup tree, steps 08 and 09 (config section hyd_tree; another section, e.g.
hyd4_tree for the group 4 tree, with the environment variable HYD_SECTION).

Subcommands (all take the YAML config first):
  refset    <config>                                hyd_refs.tsv + nife_lsu_greening2016.tsv (+ ncbi_protein rows) ->
                                                    hyd_refs.faa, hyd_refs_meta.tsv, hyd_refs_taxon.tsv
  genomes   <config> <out.tsv>                      NEON genomes with a [NiFe] group 1 or 2a/2d/2e HMM hit (step 3)
  extract   <config> <domtblout> <proteins.faa> <genomes.tsv> <out_dir>
                                                    best [NiFe] model per protein -> query.faa, query_meta.tsv
  neighbors <config> <proteins.faa> <query_meta.tsv> <out_dir>   genes within hyd_tree.neighbor_window of each query
                                                    large subunit -> neighbors.faa, query_context.tsv (genes on contig)
  neighborhood <config> <markers.domtblout> <work_dir>   marker hits (KOfam thresholds) -> neighborhood.tsv
  summarize <config> <work_dir>                     gappa per-query results -> hyd_placements.tsv, hyd_genome_calls.tsv
  loo_prep  <ref.trim.aln> <taxon.tsv> <out_dir>    leave-one-out inputs per reference: <label>.ref.aln (without it),
                                                    <label>.query.aln (it), <label>.taxon.tsv (without it)
  loo_summary <out_dir> <taxon.tsv> <min_alwr> <out.tsv>   per reference: own subgroup vs placed subgroup
Reference labels: REF__<ref_id>; query labels: Q__<genome>__<protein>. Taxopath: HydNiFe;group<N>;<subgroup>.
Shared helpers (config, TSV, FASTA, mask, model) come from cummo.py.
"""
import os, re, sys, subprocess
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cummo import read_config, get, tsv_read, tsv_write, safe, fasta, cmd_mask, cmd_model  # noqa: E402
SEC = os.environ.get("HYD_SECTION", "hyd_tree")   # config section

SUBGROUP_ROLE = {  # HydDB 2016 (Sondergaard et al., Sci Rep 6:34212, Table 1), group 1 subgroups
    "1a": "periplasmic; anaerobic respiration (sulfate, metal, organohalide)",
    "1b": "prototypical; anaerobic respiration", "1c": "Hyb-type; anaerobic respiration",
    "1d": "oxygen-tolerant; aerobic respiration (low-affinity H2 uptake)", "1e": "Isp-type; sulfur respiration",
    "1f": "oxygen-protecting; unresolved role", "1g": "Crenarchaeota-type; sulfur respiration",
    "1h": "Actinobacteria-type; aerobic respiration, atmospheric (high-affinity) H2 oxidation",
    "1i": "Coriobacteria-type (putative)", "1j": "Archaeoglobi-type; sulfate respiration",
    "1k": "methanophenazine-reducing; methanogenic respiration",
    "2a": "Cyanobacteria-type; aerobic H2 uptake (incl. Mycobacterium Huc)", "2b": "H2 sensing",
    "2c": "putative sensor", "2d": "Aquificae-type; unresolved role", "2e": "Metallosphaera-type (putative)"}


def cmd_refset(cfg):
    c = cfg[SEC]; d = c["refs_dir"]
    refs = tsv_read(os.path.join(d, "hyd_refs.tsv"))
    src = {r["accession"]: r for r in tsv_read(c.get("source_file") or os.path.join(d, "nife_lsu_greening2016.tsv"))}
    ncbi = [r["accession"] for r in refs if r["source"] == "ncbi_protein"]
    fetched = {}
    if ncbi:  # extra references by NCBI protein accession (E-utilities)
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&rettype=fasta&retmode=text&id=" + ",".join(ncbi)
        out = subprocess.run(["curl", "-sf", "--max-time", "120", url], capture_output=True, text=True).stdout
        tmp = os.path.join(d, ".ncbi.faa"); open(tmp, "w").write(out)
        for name, seq in fasta(tmp): fetched[name.split()[0]] = seq
        os.remove(tmp)
    uni = [r["accession"] for r in refs if r["source"] == "uniprot"]
    for i in range(0, len(uni), 100):  # extra references by UniProt accession (REST API)
        q = "+OR+".join(f"accession:{a}" for a in uni[i:i + 100])
        url = f"https://rest.uniprot.org/uniprotkb/stream?format=fasta&query={q}"
        out = subprocess.run(["curl", "-sf", "--max-time", "120", url], capture_output=True, text=True).stdout
        tmp = os.path.join(d, ".uniprot.faa"); open(tmp, "w").write(out)
        for name, seq in fasta(tmp): fetched[name.split("|")[1] if "|" in name else name.split()[0]] = seq
        os.remove(tmp)
    seqs, meta = [], []
    refs = [r for r in refs if r.get("status", "keep") != "drop"]   # dropped after the leave-one-out check (step 8b)
    for r in refs:
        s = fetched.get(r["accession"]) if r["source"] in ("ncbi_protein", "uniprot") else src.get(r["accession"], {}).get("sequence")
        if not s: print(f"warning: no sequence for {r['ref_id']} ({r['accession']})", file=sys.stderr); continue
        s = s.upper().replace("U", "C")   # selenocysteine ([NiFeSe] variants, e.g. group 1a) as Cys: aligners and
                                          # IQ-TREE/EPA-ng accept only the 20 standard residues (+ X)
        lab = f"REF__{safe(r['ref_id'])}"
        path = f"HydNiFe;group{r['group']};{r['subgroup']}"
        seqs.append(f">{lab}\n{s}\n")
        meta.append(dict(label=lab, ref_id=r["ref_id"], accession=r["accession"], subgroup=r["subgroup"], group=r["group"],
                         role=r["role"], organism=r["organism"], phylum=r["phylum"], order=r["order"], taxopath=path,
                         length=len(s)))
    open(os.path.join(d, "hyd_refs.faa"), "w").writelines(seqs)
    tsv_write(os.path.join(d, "hyd_refs_meta.tsv"), meta,
              ["label", "ref_id", "accession", "subgroup", "group", "role", "organism", "phylum", "order", "taxopath", "length"])
    open(os.path.join(d, "hyd_refs_taxon.tsv"), "w").writelines(f"{m['label']}\t{m['taxopath']}\n" for m in meta)
    n = defaultdict(int)
    for m in meta: n[m["subgroup"]] += 1
    print(f"{len(meta)} reference sequences: " + " ".join(f"{k}={v}" for k, v in sorted(n.items())), file=sys.stderr)


def taxonomy(cfg):
    t = cfg["trait_matrix"]; idc = t.get("taxonomy_id_col") or "user_genome"
    cc = t.get("taxonomy_classification_col") or "classification"; out = {}
    for f in t["taxonomy_files"]:
        for r in tsv_read(f): out[r[idc]] = r[cc]
    return out


def cmd_genomes(cfg, out):
    c = cfg[SEC]; cols = [f"Hydrogenases__{m}__{m}" for m in c["query_models"]]
    tax = taxonomy(cfg); rows = []
    for r in tsv_read(cfg["additional_hmms"]["out_file"]):
        if any(float(r.get(k) or 0) > 0 for k in cols):
            rows.append(dict(id=r["id"], classification=tax.get(r["id"], ""), **{k.split("__")[1]: r[k] for k in cols}))
    tsv_write(out, rows, ["id", "classification"] + [k.split("__")[1] for k in cols])
    print(f"{len(rows)} genomes with a hit to {', '.join(c['query_models'])}", file=sys.stderr)


def cmd_extract(cfg, domtbl, faa, genomes_file, out_dir):
    c = cfg[SEC]; mincov = float(c.get("min_hmm_cov", 0.5)); keep_models = set(c["query_models"])
    dom = defaultdict(lambda: dict(cov=set()))
    for l in open(domtbl):
        if l.startswith("#"): continue
        f = l.split()
        t, model, qlen, score, ie = f[0], f[3], int(f[5]), float(f[7]), float(f[12])
        d = dom[(t, model)]; d.update(qlen=qlen, score=score, tlen=int(f[2]))
        if ie <= 1e-3: d["cov"].update(range(int(f[15]), int(f[16]) + 1))
    best = {}
    for (t, model), d in dom.items():   # best-scoring [NiFe] model per protein (all [NiFe] models compete)
        if t not in best or d["score"] > best[t]["score"]:
            best[t] = dict(label=t, model=model, score=d["score"], hmm_cov=round(len(d["cov"]) / d["qlen"], 3), length=d["tlen"])
    hits = {t: b for t, b in best.items() if b["model"] in keep_models and b["hmm_cov"] >= mincov}
    gen = {safe(r["id"]): r for r in tsv_read(genomes_file)}
    meta, seqs = [], []
    for name, seq in fasta(faa):
        if name not in hits: continue
        gid = name.split("__")[1]; g = gen.get(gid, {})
        seqs.append(f">{name}\n{seq.rstrip('*')}\n")
        meta.append(dict(hits[name], genome=g.get("id", gid), classification=g.get("classification", "")))
    open(os.path.join(out_dir, "query.faa"), "w").writelines(seqs)
    tsv_write(os.path.join(out_dir, "query_meta.tsv"), meta,
              ["label", "genome", "classification", "model", "score", "hmm_cov", "length"])
    print(f"{len(meta)} query proteins (best model in {sorted(keep_models)}, HMM coverage >= {mincov}) from "
          f"{len({m['genome'] for m in meta})} genomes", file=sys.stderr)


def gene_pos(label):   # Q__<genome>__<contig>_<n> -> (genome, contig, n)
    _, gid, prot = label.split("__", 2)
    m = re.match(r"(.*)_(\d+)$", prot)
    return (gid, m.group(1), int(m.group(2))) if m else (gid, prot, -1)


def cmd_neighbors(cfg, faa, meta_file, out):
    w = int(cfg[SEC].get("neighbor_window", 5))
    hits = {m["label"]: gene_pos(m["label"]) for m in tsv_read(meta_file)}
    want = defaultdict(list)   # (genome, contig) -> [(lsu label, n)]
    for lab, (g, c, n) in hits.items(): want[(g, c)].append((lab, n))
    n_on_contig = defaultdict(int); keep = []
    for name, seq in fasta(faa):
        g, c, n = gene_pos(name)
        if (g, c) not in want: continue
        n_on_contig[(g, c)] = max(n_on_contig[(g, c)], n)
        if name not in hits and any(abs(n - k) <= w for _, k in want[(g, c)]): keep.append(f">{name}\n{seq}\n")
    open(os.path.join(out, "neighbors.faa"), "w").writelines(keep)
    rows = [dict(label=lab, genome=g, contig=c, gene=n, genes_on_contig=n_on_contig[(g, c)],
                 edge=int(n <= w or n_on_contig[(g, c)] - n < w)) for lab, (g, c, n) in hits.items()]
    tsv_write(os.path.join(out, "query_context.tsv"), rows, ["label", "genome", "contig", "gene", "genes_on_contig", "edge"])
    print(f"{len(keep)} neighbour proteins (+/-{w} genes) of {len(hits)} large subunits", file=sys.stderr)


def cmd_neighborhood(cfg, domtbl, work):
    c = cfg[SEC]; w = int(c.get("neighbor_window", 5))
    thr = {}
    for l in open(c["kofam_ko_list"]):
        f = l.rstrip("\n").split("\t")
        if f[0] in sum(c["marker_kos"].values(), []) and f[1] != "-": thr[f[0]] = (float(f[1]), f[2])
    ko2m = {k: m for m, ks in c["marker_kos"].items() for k in ks}
    found = defaultdict(set)   # (genome, contig) -> {(marker, n)}
    for l in open(domtbl):
        if l.startswith("#"): continue
        f = l.split(); t, ko, full, dom = f[0], f[3], float(f[7]), float(f[13])
        if ko not in thr: continue
        t_, typ = thr[ko]
        if (full if typ == "full" else dom) < t_: continue
        g, cn, n = gene_pos(t); found[(g, cn)].add((ko2m[ko], n))
    rows = []
    for r in tsv_read(os.path.join(work, "query_context.tsv")):
        n = int(r["gene"]); near = {m for m, k in found[(r["genome"], r["contig"])] if abs(k - n) <= w}
        rows.append(dict(label=r["label"], edge=r["edge"], **{f"{m}_nearby": int(m in near) for m in c["marker_kos"]}))
    tsv_write(os.path.join(work, "neighborhood.tsv"), rows, ["label", "edge"] + [f"{m}_nearby" for m in c["marker_kos"]])
    print(f"neighbourhood: " + ", ".join(f"{m} near {sum(r[f'{m}_nearby'] for r in rows)}" for m in c["marker_kos"]) +
          f" of {len(rows)} large subunits", file=sys.stderr)


# Orders whose cultured members are all obligate aerobes (GTDB names; used only for a flag): Terriglobales (Terriglobus,
# Granulicella, Edaphobacter, Acidobacterium), Bryobacterales (Bryobacter, Solibacter), Pyrinomonadales (Pyrinomonas,
# Blastocatella), Mycobacteriales, Streptomycetales, Streptosporangiales, Pseudonocardiales, Solirubrobacterales,
# Chthoniobacterales (Chthoniobacter), Isosphaerales (Isosphaera, Singulisphaera).
AEROBIC_ORDERS = {"Terriglobales", "Bryobacterales", "Pyrinomonadales", "Mycobacteriales", "Streptomycetales",
                  "Streptosporangiales", "Pseudonocardiales", "Solirubrobacterales", "Chthoniobacterales", "Isosphaerales"}
ANAEROBIC_SUBGROUPS = ("1a", "1b", "1c", "1e", "1i", "1j", "1k")   # anaerobic respiratory group 1 (1g excluded)


def cmd_summarize(cfg, work):
    c = cfg[SEC]; minlwr = float(c.get("min_alwr", 0.7))
    meta = {m["label"]: m for m in tsv_read(os.path.join(work, "query_meta.tsv"))}
    best = {}
    for r in tsv_read(os.path.join(work, "assign", "per_query.tsv")):
        path = r["taxopath"].split(";"); depth = len(path); a = float(r["aLWR"])
        if depth in (2, 3):
            k = (r["name"], depth)
            if k not in best or a > best[k][1]: best[k] = (path[-1], a)
    nb_f = os.path.join(work, "neighborhood.tsv")
    nb = {r["label"]: r for r in tsv_read(nb_f)} if os.path.exists(nb_f) else {}
    place = []
    for name in sorted({k[0] for k in best}):
        grp, ga = best.get((name, 2), ("", 0.0)); sub, sa = best.get((name, 3), ("", 0.0))
        tree_call = sub if sa >= minlwr else (f"{grp} (subgroup unresolved)" if ga >= minlwr else "unresolved")
        # second line of evidence: 1d (membrane-bound, O2-tolerant) needs its b-type cytochrome (HyaC/HoxZ, K03620)
        # within the neighbour window; a large subunit near a contig end cannot be checked
        n = nb.get(name, {}); cytb = n.get("cytb_nearby", ""); edge = n.get("edge", "")
        if tree_call == "1d" and n:
            second = "agree" if cytb == "1" else ("unavailable (contig edge)" if edge == "1" else "disagree")
        else: second = "n/a"
        call = f"{grp} (subgroup unresolved: 1d without cytochrome b)" if second == "disagree" else tree_call
        place.append(dict(meta[name], group=grp.replace("group", ""), group_aLWR=round(ga, 3), subgroup=sub,
                          subgroup_aLWR=round(sa, 3), tree_call=tree_call, cytb_nearby=cytb,
                          ssu_nearby=n.get("ssu_nearby", ""), contig_edge=edge, second_line=second, call=call))
    tsv_write(os.path.join(work, "hyd_placements.tsv"), place,
              ["genome", "classification", "label", "model", "score", "hmm_cov", "length", "group", "group_aLWR",
               "subgroup", "subgroup_aLWR", "tree_call", "cytb_nearby", "ssu_nearby", "contig_edge", "second_line", "call"])
    per = defaultdict(list)
    for p in place: per[p["genome"]].append(p)
    calls = []
    for gid, ps in sorted(per.items()):
        subs = sorted({p["call"] for p in ps if len(p["call"]) == 2})   # confident subgroup calls (e.g. 1h)
        tsubs = sorted({p["tree_call"] for p in ps if len(p["tree_call"]) == 2})
        order = (ps[0]["classification"].split(";") + [""] * 4)[3].replace("o__", "")
        anaer = [s for s in subs if s in ANAEROBIC_SUBGROUPS]
        sl = sorted({f"{p['tree_call']}:{p['second_line']}" for p in ps if p["second_line"] != "n/a"})
        calls.append(dict(genome=gid, classification=ps[0]["classification"], n_proteins=len(ps),
                          subgroups=";".join(subs), tree_subgroups=";".join(tsubs),
                          placements=";".join(sorted(f"{p['subgroup'] or p['group']}({p['subgroup_aLWR']})" for p in ps)),
                          second_line=";".join(sl), second_line_disagree=int(any(p["second_line"] == "disagree" for p in ps)),
                          has_1h=int("1h" in subs), has_1d=int("1d" in subs), has_2a=int("2a" in subs),
                          has_anaerobic_1=int(bool(anaer)),
                          oxygen_flag=(f"anaerobic subgroup ({','.join(anaer)}) in aerobic lineage ({order})"
                                       if anaer and order in AEROBIC_ORDERS else ""),
                          unresolved=int(any(len(p["call"]) != 2 for p in ps))))
    tsv_write(os.path.join(work, "hyd_genome_calls.tsv"), calls,
              ["genome", "classification", "n_proteins", "subgroups", "tree_subgroups", "placements", "second_line",
               "second_line_disagree", "has_1h", "has_1d", "has_2a", "has_anaerobic_1", "oxygen_flag", "unresolved"])
    print(f"{len(place)} placed proteins, {len(calls)} genomes; with 1h: {sum(c['has_1h'] for c in calls)}",
          file=sys.stderr)


def cmd_loo_prep(aln, taxon, out):
    os.makedirs(out, exist_ok=True)
    seqs = list(fasta(aln)); tax = [l for l in open(taxon) if l.strip()]
    for name, _ in seqs:
        with open(os.path.join(out, f"{name}.ref.aln"), "w") as f:
            f.writelines(f">{n}\n{s}\n" for n, s in seqs if n != name)
        with open(os.path.join(out, f"{name}.query.aln"), "w") as f:
            f.writelines(f">{n}\n{s}\n" for n, s in seqs if n == name)
        with open(os.path.join(out, f"{name}.taxon.tsv"), "w") as f:
            f.writelines(l for l in tax if l.split("\t")[0] != name)
    open(os.path.join(out, "labels.txt"), "w").writelines(f"{n}\n" for n, _ in seqs)


def cmd_loo_summary(out, taxon, minlwr, out_tsv):
    own = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1].split(";")[-1] for l in open(taxon) if l.strip()}
    rows = []
    for name in [l.strip() for l in open(os.path.join(out, "labels.txt")) if l.strip()]:
        f = os.path.join(out, name, "per_query.tsv"); best = ("", 0.0)
        if os.path.exists(f):
            for r in tsv_read(f):
                p = r["taxopath"].split(";")
                if len(p) == 3 and float(r["aLWR"]) > best[1]: best = (p[-1], float(r["aLWR"]))
        res = "ok" if best[0] == own[name] and best[1] >= float(minlwr) else \
              ("wrong" if best[1] >= float(minlwr) else ("weak_own" if best[0] == own[name] else "weak_other"))
        rows.append(dict(label=name, subgroup=own[name], placed=best[0], aLWR=round(best[1], 3), result=res))
    tsv_write(out_tsv, rows, ["label", "subgroup", "placed", "aLWR", "result"])
    from collections import Counter
    print("leave-one-out: " + ", ".join(f"{k} {v}" for k, v in Counter(r["result"] for r in rows).items()), file=sys.stderr)


if __name__ == "__main__":
    a = sys.argv[1:]
    if not a: sys.exit(__doc__)
    cmd = a[0]
    if cmd == "mask": cmd_mask(*a[1:5])
    elif cmd == "loo_prep": cmd_loo_prep(*a[1:4])
    elif cmd == "loo_summary": cmd_loo_summary(*a[1:5])
    elif cmd == "model": cmd_model(a[1])
    else:
        cfg = read_config(a[1])
        if cmd == "cfg":
            v = get(cfg, a[2]); print(" ".join(map(str, v)) if isinstance(v, list) else ("" if v is None else v))
        elif cmd == "refset": cmd_refset(cfg)
        elif cmd == "genomes": cmd_genomes(cfg, a[2])
        elif cmd == "extract": cmd_extract(cfg, a[2], a[3], a[4], a[5])
        elif cmd == "summarize": cmd_summarize(cfg, a[2])
        elif cmd == "neighbors": cmd_neighbors(cfg, a[2], a[3], a[4])
        elif cmd == "neighborhood": cmd_neighborhood(cfg, a[2], a[3])
        else: sys.exit(__doc__)
