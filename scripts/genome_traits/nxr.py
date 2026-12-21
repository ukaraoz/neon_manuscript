#!/usr/bin/env python3
"""Helpers for the NxrA tree, steps 14 and 15 (config section nxr_tree): nitrite oxidoreductase (NxrA) vs NarG and other
members of the DMSO reductase family, by placement on a tree of typed reference proteins.

Subcommands (all take the YAML config first, except mask/model):
  refs      <config> <uniprot.faa>                  UniProt FASTA of nxr_refs.tsv accessions -> nxr_refs.faa,
                                                    nxr_refs_taxon.tsv (Nxr;<group>;<clade>), nxr_refs_meta.tsv
  queries   <config> <out_dir>                      NEON proteins hitting the query models in step 2's domtblouts (HMM
                                                    coverage >= min_hmm_cov) -> query.faa, query_meta.tsv
  summarize <config> <work_dir>                     gappa per-query results -> nxr_placements.tsv, nxr_genome_calls.tsv
  mask / model                                      as cummo.py
Labels: REF__<ref_id>__<accession>, Q__<genome>__<protein>. Groups: nxr_periplasmic (Nitrospira incl. comammox,
Nitrospina), nxr_nitrotoga, nxr_cytoplasmic (Nitrobacter, Nitrococcus, Nitrolancea), anammox_nxr, narG, other_typeII,
outgroup. A genome is a nitrite oxidizer if a protein is placed in an nxr_* group with aLWR >= min_alwr (or the
group's own cutoff in group_min_alwr).
"""
import os, sys, glob
from collections import defaultdict, Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cummo import read_config, get, tsv_read, tsv_write, safe, fasta, cmd_mask, cmd_model  # noqa: E402
import hyd  # noqa: E402

NOB = ("nxr_periplasmic", "nxr_nitrotoga", "nxr_cytoplasmic")


def cmd_refs(cfg, faa):
    c = cfg["nxr_tree"]; d = c["refs_dir"]
    want = {}
    for r in tsv_read(os.path.join(d, "nxr_refs.tsv")):
        for a in r["accessions"].split(","): want[a.strip()] = r
    seqs, meta, got = [], [], set()
    for line_name, seq in fasta(faa):          # UniProt headers: sp|P09152|NARG_ECOLI or tr|...|...
        acc = line_name.split("|")[1] if "|" in line_name else line_name
        if acc not in want or acc in got: continue
        r = want[acc]; got.add(acc); lab = f"REF__{r['ref_id']}__{acc}"
        seqs.append(f">{lab}\n{seq}\n")
        meta.append(dict(label=lab, accession=acc, uniprot_id=line_name, ref_id=r["ref_id"], group=r["group"],
                         clade=r["clade"], taxopath=f"Nxr;{r['group']};{r['clade']}", length=len(seq)))
    miss = sorted(set(want) - got)
    if miss: sys.exit(f"error: not in UniProt FASTA: {', '.join(miss)}")
    open(os.path.join(d, "nxr_refs.faa"), "w").writelines(seqs)
    open(os.path.join(d, "nxr_refs_taxon.tsv"), "w").writelines(f"{m['label']}\t{m['taxopath']}\n" for m in meta)
    tsv_write(os.path.join(d, "nxr_refs_meta.tsv"), meta,
              ["label", "accession", "uniprot_id", "ref_id", "group", "clade", "taxopath", "length"])
    print(f"{len(meta)} reference proteins: " + ", ".join(f"{k} {v}" for k, v in Counter(m["group"] for m in meta).items()),
          file=sys.stderr)


def cmd_queries(cfg, out_dir):
    c = cfg["nxr_tree"]; a = cfg["additional_hmms"]; models = set(c["models"]); mincov = float(c.get("min_hmm_cov", 0.5))
    tax = hyd.taxonomy(cfg); per = cfg["microtrait"]["per_genome_dir"]; suf = a["domtblout_suffix"]
    seqs, meta = [], []
    for f in sorted(glob.glob(os.path.join(a["domtblout_dir"], "*" + suf))):
        gid = os.path.basename(f)[: -len(suf)]
        dom = defaultdict(lambda: dict(cov=set(), models=set()))
        for l in open(f):                       # step 2 ran with --cut_tc: every line passed its trusted cutoff
            if l.startswith("#"): continue
            x = l.split()
            if x[3] not in models: continue
            d = dom[x[0]]; d["models"].add(x[3]); d["tlen"] = int(x[2])
            d.setdefault("qlen", {})[x[3]] = int(x[5]); d.setdefault("pos", defaultdict(set))[x[3]].update(range(int(x[15]), int(x[16]) + 1))
        keep = {}
        for p, d in dom.items():
            cov = max(len(d["pos"][m]) / d["qlen"][m] for m in d["models"])
            if cov >= mincov: keep[p] = dict(models=",".join(sorted(d["models"])), hmm_cov=round(cov, 3), length=d["tlen"])
        if not keep: continue
        for name, seq in fasta(os.path.join(per, f"{gid}.prodigal.faa")):
            if name in keep:
                lab = f"Q__{safe(gid)}__{safe(name)}"
                seqs.append(f">{lab}\n{seq.rstrip('*')}\n")
                meta.append(dict(label=lab, genome=gid, protein=name, classification=tax.get(gid, ""), **keep[name]))
    open(os.path.join(out_dir, "query.faa"), "w").writelines(seqs)
    tsv_write(os.path.join(out_dir, "query_meta.tsv"), meta, ["label", "genome", "protein", "classification", "models", "hmm_cov", "length"])
    print(f"query proteins: {len(meta)} from {len({m['genome'] for m in meta})} genomes", file=sys.stderr)


def cmd_summarize(cfg, work):
    minlwr = float(cfg["nxr_tree"].get("min_alwr", 0.7))
    # per-group cutoffs that override min_alwr (nxr_periplasmic: 0.5 admits Nitrospirales NS-4, 2026-12-18)
    grp_min = {k: float(v) for k, v in (cfg["nxr_tree"].get("group_min_alwr") or {}).items()}
    meta = {m["label"]: m for m in tsv_read(os.path.join(work, "query_meta.tsv"))}
    best = {}
    for r in tsv_read(os.path.join(work, "assign", "per_query.tsv")):
        p = r["taxopath"].split(";"); a = float(r["aLWR"])
        if len(p) in (2, 3):
            k = (r["name"], len(p))
            if k not in best or a > best[k][1]: best[k] = (p[-1], a)
    place = []
    for name in sorted({k[0] for k in best}):
        grp, ga = best.get((name, 2), ("", 0.0)); cl, ca = best.get((name, 3), ("", 0.0))
        place.append(dict(meta[name], group=grp, group_aLWR=round(ga, 3), clade=cl, clade_aLWR=round(ca, 3),
                          call=grp if ga >= grp_min.get(grp, minlwr) else "unresolved"))
    tsv_write(os.path.join(work, "nxr_placements.tsv"), place,
              ["genome", "classification", "label", "models", "hmm_cov", "length", "group", "group_aLWR", "clade",
               "clade_aLWR", "call"])
    per = defaultdict(list)
    for p in place: per[p["genome"]].append(p)
    rows = []
    for gid, ps in sorted(per.items()):
        nob = [p for p in ps if p["call"] in NOB]
        rows.append(dict(genome=gid, classification=ps[0]["classification"], n_proteins=len(ps), n_nxr=len(nob),
                         nxr=int(bool(nob)), nxr_clades=",".join(sorted({p["clade"] for p in nob})),
                         calls=";".join(sorted(f"{p['call']}:{p['clade']}({p['group_aLWR']})" for p in ps))))
    tsv_write(os.path.join(work, "nxr_genome_calls.tsv"), rows,
              ["genome", "classification", "n_proteins", "n_nxr", "nxr", "nxr_clades", "calls"])
    print(f"{len(place)} placed proteins: " + ", ".join(f"{k} {v}" for k, v in Counter(p["call"] for p in place).items()) +
          f"; {sum(r['nxr'] for r in rows)} genomes with NXR", file=sys.stderr)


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
        elif cmd == "refs": cmd_refs(cfg, a[2])
        elif cmd == "queries": cmd_queries(cfg, a[2])
        elif cmd == "summarize": cmd_summarize(cfg, a[2])
        else: sys.exit(__doc__)
