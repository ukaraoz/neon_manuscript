#!/usr/bin/env python3
"""Helpers for the DsrAB type tree, steps 10 and 11 (config section dsr_tree): oxidative (reverse Dsr, sulfur
oxidizers) vs reductive (sulfate/sulfite reducers, disproportionators) DsrA and DsrB.

Subcommands (all take the YAML config first, except mask/model/loo_*):
  resolve   <config> [new|all]                     dsr_refs.tsv -> dsr_refs_resolved.tsv (cummo.py resolve; pinned
                                                    assemblies; gtdb_taxon rows list candidates, kept only with a hit)
  refset    <config> <domtblout> <proteins.faa>     reference DsrA/DsrB hits -> dsr_refs_{A,B}.faa, dsr_refs_meta.tsv,
                                                    dsr_refs_{A,B}_taxon.tsv, dsr_refs_used.tsv (A = DsrA, B = DsrB)
  genomes   <config> <out.tsv>                      NEON genomes with a microtrait dsrA or dsrB hit (hmm_matrix.txt)
  extract   <config> <domtblout> <proteins.faa> <genomes.tsv> <out_dir>   query DsrA/DsrB -> query_{A,B}.faa, query_meta.tsv
  neighborhood <config> <mt.domtblout> <ko.domtblout> <work_dir>   Dsr pathway genes near each query (neighbors.faa from
                                                    hyd.py neighbors) -> neighborhood.tsv
  summarize <config> <work_dir>                     gappa per-query results (A/, B/) -> dsr_placements.tsv, dsr_genome_calls.tsv
  loo_summary <loo_dir> <taxon.tsv> <min_alwr> <out.tsv>   leave-one-out per reference: type and lineage placed
  mask / model                                      as cummo.py
Labels: REF__<ref_id>__<accession>__<protein>, Q__<genome>__<protein>. Taxopath: Dsr;<type>;<lineage>, type =
oxidative | reductive | reductive_archaeal (Muller et al. 2015 ISME J; Diao et al. 2023 FEMS Microbiol Rev).
"""
import os, re, sys
from collections import defaultdict, Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cummo import read_config, get, tsv_read, tsv_write, safe, fasta, cmd_mask, cmd_model, cmd_resolve  # noqa: E402
import hyd  # noqa: E402

SUB = {"dsrA": "A", "dsrB": "B"}


def as_cummo(cfg):   # cummo.py resolve reads the 'cummo_tree' section: hand it dsr_tree's settings
    c = dict(cfg["dsr_tree"]); c.setdefault("gtdb_taxonomy_dir", cfg["cummo_tree"]["gtdb_taxonomy_dir"])
    return dict(cfg, cummo_tree=c)


def best_hits(domtbl, mincov):   # best model per protein (models compete), HMM coverage of that model
    dom = defaultdict(lambda: dict(cov=set()))
    for l in open(domtbl):
        if l.startswith("#"): continue
        f = l.split()
        t, model, qlen, score, ie = f[0], f[3], int(f[5]), float(f[7]), float(f[12])
        d = dom[(t, model)]; d.update(qlen=qlen, score=score, tlen=int(f[2]))
        if ie <= 1e-3: d["cov"].update(range(int(f[15]), int(f[16]) + 1))
    best = {}
    for (t, model), d in dom.items():
        if model not in SUB: continue
        if t not in best or d["score"] > best[t]["score"]:
            best[t] = dict(label=t, subunit=SUB[model], model=model, score=d["score"],
                           hmm_cov=round(len(d["cov"]) / d["qlen"], 3), length=d["tlen"])
    return {t: b for t, b in best.items() if b["hmm_cov"] >= mincov}


def cmd_refset(cfg, domtbl, faa):
    c = cfg["dsr_tree"]; d = c["refs_dir"]; hits = best_hits(domtbl, float(c.get("min_hmm_cov", 0.5)))
    res = tsv_read(os.path.join(d, "dsr_refs_resolved.tsv"))
    by_acc = defaultdict(list)
    for h in hits.values(): by_acc[(h["label"].split("__")[1], h["label"].split("__")[2])].append(h)
    taken = defaultdict(int); keep = {}; meta = []; used = []
    for r in sorted(res, key=lambda x: (x["ref_id"], int(x["order"]))):
        hs = by_acc.get((r["ref_id"], safe(r["accession"])), [])
        if not hs:
            if r["needs_hit"] == "no": print(f"warning: {r['ref_id']} {r['accession']} has no DsrA/DsrB hit", file=sys.stderr)
            continue
        if taken[r["ref_id"]] >= int(r["max_genomes"]): continue
        taken[r["ref_id"]] += 1
        used.append(dict(r, n_A=sum(h["subunit"] == "A" for h in hs), n_B=sum(h["subunit"] == "B" for h in hs)))
        for h in hs:
            keep[h["label"]] = h["subunit"]
            meta.append(dict(h, ref_id=r["ref_id"], accession=r["accession"], organism=r["organism"], type=r["group"],
                             lineage=r["clade"], taxopath=f"Dsr;{r['group']};{r['clade']}"))
    seqs = {"A": [], "B": []}
    for name, seq in fasta(faa):
        if name in keep: seqs[keep[name]].append(f">{name}\n{seq.rstrip('*')}\n")
    for s in "AB":
        open(os.path.join(d, f"dsr_refs_{s}.faa"), "w").writelines(seqs[s])
        open(os.path.join(d, f"dsr_refs_{s}_taxon.tsv"), "w").writelines(
            f"{m['label']}\t{m['taxopath']}\n" for m in meta if m["subunit"] == s)
    tsv_write(os.path.join(d, "dsr_refs_meta.tsv"), meta,
              ["label", "subunit", "ref_id", "accession", "organism", "type", "lineage", "taxopath", "model", "score",
               "hmm_cov", "length"])
    tsv_write(os.path.join(d, "dsr_refs_used.tsv"), used,
              ["ref_id", "accession", "organism", "group", "clade", "n_A", "n_B"])
    for r in tsv_read(os.path.join(d, "dsr_refs.tsv")):
        if not taken[r["ref_id"]]: print(f"warning: no reference genome with DsrAB for {r['ref_id']}", file=sys.stderr)
    print(f"{len(used)} reference genomes; DsrA {len(seqs['A'])}, DsrB {len(seqs['B'])}; by type: " +
          ", ".join(f"{k} {v}" for k, v in Counter(u["group"] for u in used).items()), file=sys.stderr)


def cmd_genomes(cfg, out):
    tax = hyd.taxonomy(cfg); rows = []
    for r in tsv_read(os.path.join(cfg["microtrait"]["tables_dir"], "hmm_matrix.txt")):
        if float(r.get("dsrA") or 0) > 0 or float(r.get("dsrB") or 0) > 0:
            rows.append(dict(id=r["id"], classification=tax.get(r["id"], ""), dsrA=r["dsrA"], dsrB=r["dsrB"],
                             dsrD=r.get("dsrD", ""), dsrE=r.get("dsrE", ""), dsrF=r.get("dsrF", ""), dsrH=r.get("dsrH", "")))
    tsv_write(out, rows, ["id", "classification", "dsrA", "dsrB", "dsrD", "dsrE", "dsrF", "dsrH"])
    print(f"{len(rows)} genomes with a microtrait dsrA or dsrB hit", file=sys.stderr)


def cmd_extract(cfg, domtbl, faa, genomes_file, out_dir):
    hits = best_hits(domtbl, float(cfg["dsr_tree"].get("min_hmm_cov", 0.5)))
    gen = {safe(r["id"]): r for r in tsv_read(genomes_file)}
    meta, seqs = [], {"A": [], "B": []}
    for name, seq in fasta(faa):
        if name not in hits: continue
        gid = name.split("__")[1]; g = gen.get(gid, {}); h = hits[name]
        seqs[h["subunit"]].append(f">{name}\n{seq.rstrip('*')}\n")
        meta.append(dict(h, genome=g.get("id", gid), classification=g.get("classification", "")))
    for s in "AB": open(os.path.join(out_dir, f"query_{s}.faa"), "w").writelines(seqs[s])
    tsv_write(os.path.join(out_dir, "query_meta.tsv"), meta,
              ["label", "genome", "classification", "subunit", "model", "score", "hmm_cov", "length"])
    print(f"query proteins: DsrA {len(seqs['A'])}, DsrB {len(seqs['B'])} from {len({m['genome'] for m in meta})} genomes",
          file=sys.stderr)


def cmd_neighborhood(cfg, mt_dt, ko_dt, work):
    """Dsr pathway genes within neighbor_window of each query DsrA/DsrB: microtrait models (trusted cutoffs: dsrD, and
    dsrE/F/H, which are TusD/C/B-like) and KOfam models (ko_list thresholds: dsrC K23077, dsrMKJOP K27187-91, dsrL K27196)."""
    c = cfg["dsr_tree"]; w = int(c.get("neighbor_window", 10))
    thr = {}
    kos = {k: m for m, ks in c["marker_kos"].items() for k in ks}
    for l in open(c["kofam_ko_list"]):
        f = l.rstrip("\n").split("\t")
        if f[0] in kos and f[1] != "-": thr[f[0]] = (float(f[1]), f[2])
    found = defaultdict(set)   # (genome, contig) -> {(marker, n)}
    for l in open(mt_dt):      # already filtered by --cut_tc
        if l.startswith("#"): continue
        f = l.split(); g, cn, n = hyd.gene_pos(f[0]); found[(g, cn)].add((f[3], n))
    for l in open(ko_dt):
        if l.startswith("#"): continue
        f = l.split(); ko = f[3]
        if ko not in thr: continue
        t_, typ = thr[ko]
        if (float(f[7]) if typ == "full" else float(f[13])) < t_: continue
        g, cn, n = hyd.gene_pos(f[0]); found[(g, cn)].add((kos[ko], n))
    markers = list(c["marker_mt"]) + list(c["marker_kos"])
    rows = []
    for r in tsv_read(os.path.join(work, "query_context.tsv")):
        n = int(r["gene"]); near = {m for m, k in found[(r["genome"], r["contig"])] if abs(k - n) <= w}
        rows.append(dict(label=r["label"], edge=r["edge"], **{f"{m}_nearby": int(m in near) for m in markers}))
    tsv_write(os.path.join(work, "neighborhood.tsv"), rows, ["label", "edge"] + [f"{m}_nearby" for m in markers])
    print("neighbourhood: " + ", ".join(f"{m} {sum(r[f'{m}_nearby'] for r in rows)}" for m in markers) +
          f" of {len(rows)} DsrA/DsrB", file=sys.stderr)


def cmd_summarize(cfg, work):
    c = cfg["dsr_tree"]; minlwr = float(c.get("min_alwr", 0.7))
    meta = {m["label"]: m for m in tsv_read(os.path.join(work, "query_meta.tsv"))}
    nb_f = os.path.join(work, "neighborhood.tsv")
    nb = {r["label"]: r for r in tsv_read(nb_f)} if os.path.exists(nb_f) else {}
    markers = list(c["marker_mt"]) + list(c["marker_kos"])
    place = []
    for s in "AB":
        f = os.path.join(work, s, "assign", "per_query.tsv")
        if not os.path.exists(f): continue
        best = {}
        for r in tsv_read(f):
            p = r["taxopath"].split(";"); a = float(r["aLWR"])
            if len(p) in (2, 3):
                k = (r["name"], len(p))
                if k not in best or a > best[k][1]: best[k] = (p[-1], a)
        for name in sorted({k[0] for k in best}):
            typ, ta = best.get((name, 2), ("", 0.0)); lin, la = best.get((name, 3), ("", 0.0))
            call = typ if ta >= minlwr else "unresolved"
            n = nb.get(name, {})
            place.append(dict(meta[name], type=typ, type_aLWR=round(ta, 3), lineage=lin, lineage_aLWR=round(la, 3),
                              call=call, contig_edge=n.get("edge", ""),
                              **{f"{m}_nearby": n.get(f"{m}_nearby", "") for m in markers}))
    tsv_write(os.path.join(work, "dsr_placements.tsv"), place,
              ["genome", "classification", "label", "subunit", "model", "score", "hmm_cov", "length", "type", "type_aLWR",
               "lineage", "lineage_aLWR", "call", "contig_edge"] + [f"{m}_nearby" for m in markers])
    per = defaultdict(list)
    for p in place: per[p["genome"]].append(p)
    rows = []
    for gid, ps in sorted(per.items()):
        conf = [p for p in ps if p["call"] != "unresolved"]
        basis = next((s for s in "AB" if any(p["subunit"] == s for p in conf)), "")
        kinds = sorted({p["call"].replace("reductive_archaeal", "reductive") for p in conf})
        call = kinds[0] if len(kinds) == 1 else ("mixed" if kinds else "unresolved")
        alwr = max([p["type_aLWR"] for p in conf if p["subunit"] == basis], default=0)
        sup = sorted({m for p in ps for m in markers if p.get(f"{m}_nearby") == "1"})
        rows.append(dict(genome=gid, classification=ps[0]["classification"], n_proteins=len(ps), call=call, basis=basis,
                         aLWR=alwr, placements=";".join(sorted(f"{p['subunit']}:{p['lineage'] or p['type']}({p['type_aLWR']})"
                                                               for p in ps)),
                         supporting_genes=",".join(sup), dsrL_nearby=int("dsrL" in sup), dsrD_nearby=int("dsrD" in sup),
                         dsrEFH_nearby=int(any(m in sup for m in ("dsrE", "dsrF", "dsrH")))))
    tsv_write(os.path.join(work, "dsr_genome_calls.tsv"), rows,
              ["genome", "classification", "n_proteins", "call", "basis", "aLWR", "placements", "supporting_genes",
               "dsrL_nearby", "dsrD_nearby", "dsrEFH_nearby"])
    print(f"{len(place)} placed proteins, {len(rows)} genomes: " +
          ", ".join(f"{k} {v}" for k, v in Counter(r["call"] for r in rows).items()), file=sys.stderr)


def cmd_loo_summary(out, taxon, minlwr, out_tsv):
    own = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1].split(";") for l in open(taxon) if l.strip()}
    rows = []
    for name in [l.strip() for l in open(os.path.join(out, "labels.txt")) if l.strip()]:
        f = os.path.join(out, name, "per_query.tsv"); bt, bl = ("", 0.0), ("", 0.0)
        if os.path.exists(f):
            for r in tsv_read(f):
                p = r["taxopath"].split(";"); a = float(r["aLWR"])
                if len(p) == 2 and a > bt[1]: bt = (p[1], a)
                if len(p) == 3 and a > bl[1]: bl = (p[2], a)
        ot, ol = own[name][1], own[name][2]
        res = "ok" if bt[0] == ot and bt[1] >= float(minlwr) else \
              ("wrong_type" if bt[1] >= float(minlwr) else ("weak_own" if bt[0] == ot else "weak_other"))
        rows.append(dict(label=name, type=ot, lineage=ol, placed_type=bt[0], type_aLWR=round(bt[1], 3),
                         placed_lineage=bl[0], lineage_aLWR=round(bl[1], 3), result=res,
                         lineage_ok=int(bl[0] == ol and bl[1] >= float(minlwr))))
    tsv_write(out_tsv, rows, ["label", "type", "lineage", "placed_type", "type_aLWR", "placed_lineage", "lineage_aLWR",
                              "result", "lineage_ok"])
    print("leave-one-out: " + ", ".join(f"{k} {v}" for k, v in Counter(r["result"] for r in rows).items()) +
          f"; lineage ok {sum(r['lineage_ok'] for r in rows)}/{len(rows)}", file=sys.stderr)


if __name__ == "__main__":
    a = sys.argv[1:]
    if not a: sys.exit(__doc__)
    cmd = a[0]
    if cmd == "mask": cmd_mask(*a[1:5])
    elif cmd == "model": cmd_model(a[1])
    elif cmd == "loo_prep": hyd.cmd_loo_prep(*a[1:4])
    elif cmd == "loo_summary": cmd_loo_summary(*a[1:5])
    else:
        cfg = read_config(a[1])
        if cmd == "cfg":
            v = get(cfg, a[2]); print(" ".join(map(str, v)) if isinstance(v, list) else ("" if v is None else v))
        elif cmd == "resolve": cmd_resolve(as_cummo(cfg), "dsr_refs", *(a[2:3] or ["new"]))
        elif cmd == "refset": cmd_refset(cfg, a[2], a[3])
        elif cmd == "genomes": cmd_genomes(cfg, a[2])
        elif cmd == "extract": cmd_extract(cfg, a[2], a[3], a[4], a[5])
        elif cmd == "neighbors": hyd.cmd_neighbors(dict(cfg, hyd_tree=cfg["dsr_tree"]), a[2], a[3], a[4])
        elif cmd == "neighborhood": cmd_neighborhood(cfg, a[2], a[3], a[4])
        elif cmd == "summarize": cmd_summarize(cfg, a[2])
        else: sys.exit(__doc__)
