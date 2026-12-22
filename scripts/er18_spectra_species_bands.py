#!/usr/bin/env python3
"""Which NEON AOP 2018 hyperspectral bands separate plant species, genera and PFTs in Nicola Falco's reference pixels?

Input: data/ER18/raw/neon_classes_reference_hyper_lidar.csv: 3,932 reference pixels at 711 sites (the 438 ER18 sites
  and extra reference sites), 314 bands 474-2487 nm (reflectance x 10,000; water bands removed), the canopy height
  (chm_2018) and the class labels of the vegetation classification (ESS-DIVE 1602034): Genus (genus, or the general
  "Meadow"/"Shrub" classes), Species, PFT (Tree, Shrub, Meadow), Class_PFT (5 map classes: aspen, conifers, Salix,
  other shrubs, meadow).
Levels classified:
  PFT (3)            Tree, Shrub, Meadow
  Map PFT (5)        Class_PFT: aspen 41, conifers 45, Salix 51, other shrubs 50, meadow 60
  Genus (23)         Genus as labelled (incl. the general Meadow and Shrub classes)
  Tree species (4)   Picea, Abies, Pinus, Populus (tree pixels only)
Model: random forest (500 trees, sqrt(bands) per split, balanced class weights), pixels weighted by 1 / pixels of their
  site so every site counts once. Cross-validation: 5-fold stratified by class and grouped by site (a site's pixels are
  never split between training and test), 2 repeats.
Accuracy: balanced accuracy (mean recall over classes) at pixel and site level (site = majority vote of its pixels).
Band importance:
  window importance  permutation importance on the held-out folds: the bands of one ~30 nm window (6 adjacent bands)
                     are permuted together (adjacent bands are nearly collinear; permuting one band alone hides its
                     information in its neighbours); importance = drop in balanced accuracy, mean over folds, repeats and
                     5 permutations
  band separability  per band, the ANOVA F ratio of the site-mean reflectances among classes (between-class over
                     within-class variance; model-free, no CV)
  "+ CHM": the same models with canopy height added (window importance includes CHM)
Output: results/plant_grouping/spectral_bands/
  accuracy.tsv, window_importance.tsv, band_separability.tsv, confusion.tsv, run.source.json
Usage: python scripts/er18_spectra_species_bands.py [--cores N]
"""
import argparse, hashlib, json, os, platform, time
import numpy as np
import pandas as pd
import sklearn
from joblib import Parallel, delayed
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import balanced_accuracy_score
from sklearn.model_selection import StratifiedGroupKFold

REPO = os.environ.get("NEON_REPO", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SP_FILE = "data/ER18/raw/neon_classes_reference_hyper_lidar.csv"
ap = argparse.ArgumentParser()
ap.add_argument("--cores", type=int, default=8)
ap.add_argument("--reps", type=int, default=2)
ap.add_argument("--nperm", type=int, default=5)
a = ap.parse_args()
od = os.path.join(REPO, "results/plant_grouping/spectral_bands"); os.makedirs(od, exist_ok=True)

hdr = pd.read_csv(os.path.join(REPO, SP_FILE), nrows=0).columns
bands = [c for c in hdr if c.startswith("w_")]; assert len(bands) == 314
d = pd.read_csv(os.path.join(REPO, SP_FILE), dtype={"SampleSiteCode": str})
wl = np.array([float(b[2:].replace("_", ".")) for b in bands])
R = d[bands].to_numpy(float) / 10000.0
chm = d["chm_2018"].to_numpy(float)
site = d["SampleSiteCode"].to_numpy()
w_site = 1.0 / d.groupby("SampleSiteCode")["SampleSiteCode"].transform("size").to_numpy()
cls_pft = {41: "Aspen", 45: "Conifers", 51: "Salix", 50: "Other shrubs", 60: "Meadow"}
LEVELS = {"PFT (3)": (d["PFT"].to_numpy(), np.ones(len(d), bool)),
          "Map PFT (5)": (d["Class_PFT"].map(cls_pft).to_numpy(), np.ones(len(d), bool)),
          "Genus (23)": (d["Genus"].to_numpy(), np.ones(len(d), bool)),
          "Tree species (4)": (d["Genus"].to_numpy(), (d["PFT"] == "Tree").to_numpy())}
# windows of 6 adjacent bands within each contiguous range (the water gaps are not bridged)
seg = np.concatenate([[0], np.cumsum(np.diff(wl) > 10)])
WIN = []
for s in np.unique(seg):
    ix = np.where(seg == s)[0]
    WIN += [ix[i:i + 6] for i in range(0, len(ix), 6)]
WIN = [w if len(w) >= 3 or not WIN else w for w in WIN]
print(f"{len(d)} pixels, {len(np.unique(site))} sites, {len(WIN)} windows", flush=True)


def run(level, feats, rep, k, tr, te):
    y, m = LEVELS[level]
    X = R if feats == "spectra" else np.c_[R, chm]
    X, yy, ww, ss = X[m], y[m], w_site[m], site[m]
    rf = RandomForestClassifier(n_estimators=500, max_features="sqrt", class_weight="balanced", n_jobs=1,
                                random_state=100 * rep + k).fit(X[tr], yy[tr], sample_weight=ww[tr])
    p = rf.predict(X[te]); base = balanced_accuracy_score(yy[te], p)
    rng = np.random.default_rng(100 * rep + k)
    groups = [(f"{wl[w[0]]:.0f}-{wl[w[-1]]:.0f}", w) for w in WIN] + ([("CHM", np.array([X.shape[1] - 1]))] if feats != "spectra" else [])
    imp = []
    for name, cols in groups:
        drops = []
        for _ in range(a.nperm):
            Xp = X[te].copy(); perm = rng.permutation(len(te)); Xp[:, cols] = Xp[perm][:, cols]
            drops.append(base - balanced_accuracy_score(yy[te], rf.predict(Xp)))
        imp.append(dict(level=level, features=feats, rep=rep, fold=k, window=name,
                        lo_nm=wl[cols[0]] if name != "CHM" else np.nan, hi_nm=wl[cols[-1]] if name != "CHM" else np.nan,
                        drop=np.mean(drops)))
    return dict(level=level, features=feats, rep=rep, fold=k, te=te, pred=p, base=base), imp


tasks = []
for level, (y, m) in LEVELS.items():
    yy, ss = y[m], site[m]
    for rep in range(a.reps):
        cv = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=rep + 1)
        for k, (tr, te) in enumerate(cv.split(np.zeros(len(yy)), yy, ss)):
            for feats in ["spectra", "spectra + CHM"]:
                tasks.append((level, feats, rep, k, tr, te))
print(f"{len(tasks)} fits on {a.cores} cores", flush=True)
t0 = time.time()
res = Parallel(n_jobs=a.cores, verbose=5)(delayed(run)(*t) for t in tasks)
print(f"done in {(time.time() - t0) / 60:.1f} min", flush=True)

acc, conf, imps = [], [], []
for level, (y, m) in LEVELS.items():
    yy, ss = y[m], site[m]
    for feats in ["spectra", "spectra + CHM"]:
        for rep in range(a.reps):
            P = np.empty(len(yy), dtype=object)
            for r, _ in res:
                if r["level"] == level and r["features"] == feats and r["rep"] == rep:
                    P[r["te"]] = r["pred"]
            px = balanced_accuracy_score(yy, P)
            sv = pd.DataFrame(dict(site=ss, y=yy, p=P)).groupby("site").agg(y=("y", "first"),
                                                                           p=("p", lambda s: s.value_counts().index[0]))
            acc.append(dict(level=level, features=feats, rep=rep, classes=len(np.unique(yy)), pixels=len(yy),
                            sites=len(sv), bal_acc_pixel=px, bal_acc_site=balanced_accuracy_score(sv["y"], sv["p"]),
                            chance=1 / len(np.unique(yy))))
            if rep == 0:
                ct = pd.crosstab(sv["y"], sv["p"]).stack().reset_index(); ct.columns = ["observed", "predicted", "sites"]
                conf.append(ct.assign(level=level, features=feats))
    for r, imp in res:
        if r["level"] == level:
            imps += imp
pd.DataFrame(acc).groupby(["level", "features", "classes", "pixels", "sites", "chance"], sort=False)[
    ["bal_acc_pixel", "bal_acc_site"]].mean().reset_index().to_csv(os.path.join(od, "accuracy.tsv"), sep="\t", index=False)
pd.concat(conf).to_csv(os.path.join(od, "confusion.tsv"), sep="\t", index=False)
ii = pd.DataFrame(imps).groupby(["level", "features", "window", "lo_nm", "hi_nm"], sort=False, dropna=False)["drop"].agg(
    ["mean", "std"]).reset_index().rename(columns={"mean": "importance", "std": "sd"})
ii.to_csv(os.path.join(od, "window_importance.tsv"), sep="\t", index=False)

# per-band ANOVA F of site-mean reflectance among classes
srows = []
for level, (y, m) in LEVELS.items():
    sm = pd.DataFrame(R[m], columns=wl).assign(site=site[m], y=y[m]).groupby("site").agg(
        {**{c: "mean" for c in wl}, "y": "first"})
    for c in wl:
        g = [v.to_numpy() for _, v in sm.groupby("y")[c]]
        k, n = len(g), sum(len(v) for v in g); mu = sm[c].mean()
        bss = sum(len(v) * (v.mean() - mu) ** 2 for v in g); wss = sum(((v - v.mean()) ** 2).sum() for v in g)
        srows.append(dict(level=level, wavelength_nm=c, F=(bss / (k - 1)) / (wss / (n - k)), eta2=bss / (bss + wss)))
pd.DataFrame(srows).to_csv(os.path.join(od, "band_separability.tsv"), sep="\t", index=False)

md5 = hashlib.md5(open(os.path.join(REPO, SP_FILE), "rb").read()).hexdigest()
json.dump(dict(built_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), host=platform.node(), input={SP_FILE: md5},
               reps=a.reps, nperm=a.nperm, windows=len(WIN), cores=a.cores, minutes=round((time.time() - t0) / 60, 1),
               python=platform.python_version(), sklearn=sklearn.__version__),
          open(os.path.join(od, "run.source.json"), "w"), indent=2)
print("done:", od)
