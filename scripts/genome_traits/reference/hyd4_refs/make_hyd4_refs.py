#!/usr/bin/env python3
"""Reference list for the [NiFe] group 4 tree (hyd4_tree, steps 8/8b/9 with HYD_SECTION=hyd4_tree) -> hyd_refs.tsv.
Group 4 large subunits (4a-4f) and a few of groups 3a-3d from Greening et al. 2016 ISME J Table S1
(../hyd_refs/nife_lsu_greening2016.tsv): up to N_PER per subgroup, spread over phyla and orders (round robin over
orders, longest-named first for reproducibility). Plus UniProt proteins: group 4h/4i (Eha/Ehb large subunits of
methanogens), and the related non-hydrogenases that the group 4 HMM can also hit, which carry no H2-evolving
[NiFe] site: complex I NuoD/Nqo4 (incl. NuoCD fusions, ~530-600 aa) and archaeal FpoD (group complexI, the root), and
MbxL (Mbx, NADP-reducing Mrp-linked complex of Thermococcales; group mbx).
Usage: python3 make_hyd4_refs.py   (writes hyd_refs.tsv here)"""
import csv, os
from collections import defaultdict
HERE = os.path.dirname(os.path.abspath(__file__))
N_PER = {"4a": 18, "4b": 15, "4c": 12, "4d": 15, "4e": 18, "4f": 12, "3a": 4, "3b": 4, "3c": 4, "3d": 4}
UNIPROT = [  # accession, subgroup, group, organism, phylum, note
    ("Q9UXP4", "4h", "4", "Methanothermobacter thermautotrophicus", "Euryarchaeota", "EhaO, Eha large subunit"),
    ("D9PVZ5", "4h", "4", "Methanothermobacter marburgensis", "Euryarchaeota", "EhaO, Eha large subunit"),
    ("D9PYA7", "4i", "4", "Methanothermobacter marburgensis", "Euryarchaeota", "EhbN, Ehb large subunit"),
    ("P33599", "NuoD", "complexI", "Escherichia coli K-12", "Pseudomonadota", "NuoCD fusion"),
    ("Q6MIR5", "NuoD", "complexI", "Bdellovibrio bacteriovorus", "Bdellovibrionota", "NuoCD fusion"),
    ("Q5LH50", "NuoD", "complexI", "Bacteroides fragilis", "Bacteroidota", "NuoCD fusion"),
    ("B4U8I3", "NuoD", "complexI", "Hydrogenobaculum sp. Y04AAS1", "Aquificota", "NuoCD fusion"),
    ("A0RMD1", "NuoD", "complexI", "Campylobacter fetus", "Campylobacterota", "NuoCD fusion"),
    ("A0A7G8BLP7", "NuoD", "complexI", "Alloacidobacterium dinghuense", "Acidobacteriota", "NuoCD fusion"),
    ("A1B495", "NuoD", "complexI", "Paracoccus denitrificans", "Pseudomonadota", "NuoD"),
    ("Q56220", "NuoD", "complexI", "Thermus thermophilus", "Deinococcota", "Nqo4"),
    ("P9WJH4", "NuoD", "complexI", "Mycobacterium tuberculosis", "Actinomycetota", "NuoD"),
    ("Q0RRW5", "NuoD", "complexI", "Frankia alni", "Actinomycetota", "NuoD"),
    ("Q1AVI6", "NuoD", "complexI", "Rubrobacter xylanophilus", "Actinomycetota", "NuoD"),
    ("Q8KEC0", "NuoD", "complexI", "Chlorobaculum tepidum", "Chlorobiota", "NuoD"),
    ("A6H1R1", "NuoD", "complexI", "Flavobacterium psychrophilum", "Bacteroidota", "NuoD"),
    ("Q3ZXR8", "NuoD", "complexI", "Dehalococcoides mccartyi", "Chloroflexota", "NuoD"),
    ("Q74GA5", "NuoD", "complexI", "Geobacter sulfurreducens", "Desulfobacterota", "NuoD"),
    ("Q5KUJ8", "NuoD", "complexI", "Geobacillus kaustophilus", "Bacillota", "NuoD"),
    ("Q6MDR3", "NuoD", "complexI", "Protochlamydia amoebophila", "Chlamydiota", "NuoD"),
    ("I3ZF66", "NuoD", "complexI", "Terriglobus roseus", "Acidobacteriota", "NuoD"),
    ("E8UZH8", "NuoD", "complexI", "Terriglobus saanensis", "Acidobacteriota", "NuoD"),
    ("B2ULZ0", "NuoD", "complexI", "Akkermansia muciniphila", "Verrucomicrobiota", "NuoD"),
    ("B3DXN7", "NuoD", "complexI", "Methylacidiphilum infernorum", "Verrucomicrobiota", "NuoD"),
    ("A0A2U8E222", "NuoD", "complexI", "Ereboglobus luteus", "Verrucomicrobiota", "NuoD"),
    ("A0A2K5AP99", "NuoD", "complexI", "Candidatus Nitrosocaldus cavascurensis", "Thermoproteota", "NuoD"),
    ("A0A2H1EFN9", "NuoD", "complexI", "Nitrosotalea sinensis", "Thermoproteota", "NuoD"),
    ("A0A557SVQ1", "NuoD", "complexI", "Candidatus Nitrosocosmicus arcticus", "Thermoproteota", "NuoD"),
    ("V6AUP4", "NuoD", "complexI", "Candidatus Nitrosotenuis uzonensis", "Thermoproteota", "NuoD"),
    ("F1SVE4", "FpoD", "complexI", "Methanosarcina mazei", "Euryarchaeota", "FpoD (F420H2 dehydrogenase)"),
    ("F4BTJ7", "FpoD", "complexI", "Methanothrix soehngenii", "Euryarchaeota", "FpoD (F420H2 dehydrogenase)"),
    ("C5A4Q4", "MbxL", "mbx", "Thermococcus gammatolerans", "Euryarchaeota", "MbxL"),
    ("C5ZZX4", "MbxL", "mbx", "Thermococcus sibiricus", "Euryarchaeota", "MbxL"),
    ("I0A2Y2", "MbxL", "mbx", "Fervidicoccus fontis", "Thermoproteota", "MbxL-like (UniProt search hit)"),
    ("A3DM94", "MbxL", "mbx", "Staphylothermus marinus", "Thermoproteota", "MbxL-like (UniProt search hit)"),
]
src = list(csv.DictReader(open(os.path.join(HERE, "..", "hyd_refs", "nife_lsu_greening2016.tsv")), delimiter="\t"))
rows = []
for sg, n in N_PER.items():
    by_order = defaultdict(list)
    for r in sorted((r for r in src if r["subgroup"] == sg), key=lambda r: r["accession"]):
        by_order[(r["phylum"], r["order"])].append(r)
    picked, keys = [], sorted(by_order, key=lambda k: (-len(by_order[k]), k))
    while len(picked) < n and any(by_order.values()):
        for k in keys:
            if by_order[k] and len(picked) < n: picked.append(by_order[k].pop(0))
    for r in picked:
        acc = r["accession"]
        rows.append(dict(ref_id=f"nife{sg}_{acc.split('.')[0]}", source="greening2016_tableS1", accession=acc, subgroup=sg,
                         group=sg[0], role=f"group{sg[0]}", organism=r["organism"], phylum=r["phylum"], order=r["order"],
                         length=r["length"], note=f"Greening et al. 2016 ISME J Table S1, Group {sg}", status="keep",
                         curation_reason=""))
for acc, sg, grp, org, phy, note in UNIPROT:
    rows.append(dict(ref_id=f"{sg}_{acc}", source="uniprot", accession=acc, subgroup=sg, group=grp, role=grp, organism=org,
                     phylum=phy, order="", length="", note=note, status="keep", curation_reason=""))
cols = ["ref_id", "source", "accession", "subgroup", "group", "role", "organism", "phylum", "order", "length", "note",
        "status", "curation_reason"]
with open(os.path.join(HERE, "hyd_refs.tsv"), "w") as f:
    f.write("\t".join(cols) + "\n")
    for r in rows: f.write("\t".join(str(r[c]) for c in cols) + "\n")
n = defaultdict(int)
for r in rows: n[r["subgroup"]] += 1
print(len(rows), "references:", " ".join(f"{k}={v}" for k, v in sorted(n.items())))
