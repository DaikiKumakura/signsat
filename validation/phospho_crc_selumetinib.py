"""Second phospho dataset following docs/phospho_protocol_3.md: van Bentum et al. 2025 (PXD050961), selumetinib, HCT116/DLD-1/Caco2.

Run: python -X utf8 validation/phospho_crc_selumetinib.py
"""
import random
import re
import sys
from collections import deque

import numpy as np
import pandas as pd
from scipy import stats

import signsat as ss
from signsat.graph import Graph
from signsat.sources import signor_pkn

sys.stdout.reconfigure(encoding="utf-8")
SEED = 20261130
K = 15
N_NULL = 2000
PRIMARY_L = 3
OUT = "validation/phospho_crc_selumetinib"
D = "data/raw/ph_pmc12106795/x/41467_2025_59404_MOESM"
LINES = {"HCT116": (12, "H"), "DLD-1": (13, "D"), "Caco2": (14, "C")}
BLOCK = {0: "DMSO_BSA", 1: "MEKi_BSA", 2: "DMSO_GF", 3: "MEKi_GF"}
NAMES, STS = ["MAP2K1", "MAP2K2"], (-1, -1)

# ---------------------------------------------------------------- site annotation (protocol 1)
ann = pd.read_csv(D + "15_ESM.csv")
ann["key"] = ann["Modified sequence"].str.strip("_")
ann = ann[ann["Modified sequence"].str.count(r"Phospho \(STY\)") == 1].copy()
parts = ann.c_psite_id.str.extract(r"^([STY])_(\d+)$")
ann["site"] = parts[0] + parts[1]
ann = ann.dropna(subset=["site"])
n_sites = ann.drop_duplicates(["key", "geneid", "site"]).groupby("key").size()
amap = ann[ann.key.isin(n_sites[n_sites == 1].index)].drop_duplicates("key").set_index("key")[["geneid", "site"]]
print("annotated single-phospho sequences with a unique site:", len(amap), flush=True)


def conv(s):
    s = re.sub(r"\(SILAC-[KR]-H\)", "", s)
    s = s.replace("(UniMod:1)", "(Acetyl (N-term))").replace("(UniMod:21)", "(Phospho (STY))").replace("(UniMod:35)", "(Oxidation (M))")
    return re.sub(r"\d+$", "", s)


def load_line(fid, pre):
    d = pd.read_csv(f"{D}{fid}_ESM.csv", low_memory=False)
    cols = [c for c in d.columns if c.startswith(pre) and c[1:].isdigit()]
    d["key"] = d["Modified.sequence"].map(conv)
    d = d[d.key.str.count(r"Phospho \(STY\)") == 1]
    d = d[d.key.isin(amap.index)].copy()
    d["gene"] = d.key.map(amap.geneid)
    d["site"] = d.key.map(amap.site)
    grp = d.groupby(["gene", "site"])[cols].mean()
    groups = {}
    for c in cols:
        groups.setdefault(BLOCK[(int(c[1:]) - 1) // 3], []).append(c)
    return grp, groups


def units(grp, groups, cond):
    ctrl = grp[groups["DMSO_" + cond]].mean(axis=1, skipna=True)
    return pd.DataFrame({c: grp[c] - ctrl for c in groups["MEKi_" + cond]})


# ---------------------------------------------------------------- PKN, kinases, substrates
es = pd.read_csv("data/raw/omnipath_enzsub.tsv", sep="\t")
es = es[es.modification == "phosphorylation"][["enzyme_genesymbol", "substrate_genesymbol", "residue_type", "residue_offset"]].drop_duplicates()
es["site"] = es.residue_type + es.residue_offset.astype(str)
KIN = set(pd.read_csv("data/raw/kinasecom.tsv", sep="\t").genesymbol)
es = es[es.enzyme_genesymbol.isin(KIN)]
df, _ = signor_pkn("data/raw/signor_release.tsv")
P = ss.read_pkn(df)
G = Graph.from_pkn(P)
roots_all = set(G.structural_roots())
fwd = G.forward_reachable(sorted(roots_all))
usable = {g for g in G.nodes if fwd[G.index[g]] and G.index[g] not in roots_all}
rng = random.Random(SEED)
OWN = {"MAP2K1", "MAP2K2"}


def scores(U, method):
    """U: sites x units dataframe (index gene, site). Kinase x unit, only kinases defined in all units."""
    ux = U.reset_index().merge(es, left_on=["gene", "site"], right_on=["substrate_genesymbol", "site"], how="inner")
    out = {}
    for k, g in ux.groupby("enzyme_genesymbol"):
        row = {}
        for u in U.columns:
            v = g[u].dropna().to_numpy()
            allv = U[u].dropna().to_numpy()
            if len(v) < 3:
                row[u] = np.nan
            elif method == "C":
                row[u] = float(v.mean())
            else:
                row[u] = float((v.mean() - allv.mean()) * np.sqrt(len(v)) / allv.std(ddof=1))
        if not np.isnan(list(row.values())).any():
            out[k] = row
    return pd.DataFrame(out).T[list(U.columns)] if out else pd.DataFrame()


def reach_depth(names, sts, L):
    seen, dq = {}, deque()
    for r, st in zip(names, sts):
        seen[(G.index[r], st)] = 0
        dq.append((G.index[r], st))
    while dq:
        u, zu = dq.popleft()
        dd = seen[(u, zu)]
        if L is not None and dd >= L:
            continue
        for k in G.out_edges[u]:
            v = (int(G.dst[k]), int(G.sign[k]) * zu)
            if v not in seen:
                seen[v] = dd + 1
                dq.append(v)
    return set(seen)


def cnt(seen, obs):
    return sum((G.index[t], y) in seen for t, y in obs.items())


def reach_n(node, tfs):
    r = G.forward_reachable([G.index[node]])
    return int(sum(r[G.index[t]] for t in tfs))


rows, passed = [], []
for line, (fid, pre) in LINES.items():
    grp, groups = load_line(fid, pre)
    print(f"\n#### {line}: sites {len(grp)}; samples {({k: len(v) for k, v in groups.items()})}", flush=True)
    Ub = units(grp, groups, "BSA")
    act = [("MAPK1", "T185"), ("MAPK1", "Y187"), ("MAPK3", "T202"), ("MAPK3", "Y204")]
    vals0 = [g for g, sname in act if (g, sname) in Ub.index and Ub.loc[(g, sname)].notna().any()]
    print(f"original gate (A1: not evaluable if 0): activation-loop sites quantified = {len(vals0)}", flush=True)
    erk = es[es.enzyme_genesymbol.isin(["MAPK1", "MAPK3"])][["substrate_genesymbol", "site"]].drop_duplicates()
    ex = Ub.reset_index().merge(erk, left_on=["gene", "site"], right_on=["substrate_genesymbol", "site"], how="inner")
    ex = ex.drop_duplicates(["gene", "site"])
    site_change = ex[list(Ub.columns)].mean(axis=1, skipna=True).dropna()
    med = float(site_change.median()) if len(site_change) else float("nan")
    print(f"gate A1: ERK substrate sites quantified {len(site_change)}, median change {med:.4f}", flush=True)
    if len(site_change) < 5 or not med < 0:
        print("  gate FAILED for this cell line: excluded", flush=True)
        rows.append({"line": line, "cond": "gate failed", "n_erk_sites": len(site_change), "median_erk_change": med})
        continue
    rows.append({"line": line, "cond": "gate passed", "n_erk_sites": len(site_change), "median_erk_change": med})
    passed.append(line)
    for cond in ("BSA", "GF"):
        U = units(grp, groups, cond)
        for method in ("B", "C"):
            if cond == "GF" and method == "C":
                continue
            sc = scores(U, method)
            if len(sc) < 5:
                print(f"  {cond} {method}: too few kinases ({len(sc)})", flush=True)
                continue
            tt = stats.ttest_1samp(sc, 0, axis=1)
            rank = pd.Series(np.abs(tt.statistic), index=sc.index).dropna().sort_values(ascending=False)
            top = [g for g in rank.index if g in usable and g not in OWN][:K]
            obs_u = {u: {g: int(np.sign(sc.loc[g, u])) for g in top if sc.loc[g, u] != 0} for u in sc.columns}
            h_reach = float(np.mean([reach_n(n, top) for n in NAMES]))
            pool = [g for g in G.nodes if g not in top and g not in OWN and len(G.out_edges[G.index[g]]) >= 2]
            rc = {g: reach_n(g, top) for g in pool}
            nulls, tries = [], 0
            while len(nulls) < N_NULL and tries < 400000:
                tries += 1
                a, b = rng.sample(pool, 2)
                if 0.5 * h_reach <= (rc[a] + rc[b]) / 2 <= 2 * h_reach:
                    nulls.append((a, b))
            print(f"  {cond} {method}: kinases defined {len(sc)}, observed {len(top)} {top}; reach {h_reach:.1f}; null {len(nulls)}", flush=True)
            for L in (PRIMARY_L, 2, 4, None):
                hm, hp = reach_depth(NAMES, STS, L), reach_depth(NAMES, tuple(-s for s in STS), L)
                nul = {n: reach_depth(list(n), (-1, -1), L) for n in set(nulls)}
                tm = sum(cnt(hm, obs_u[u]) for u in obs_u)
                tp = sum(cnt(hp, obs_u[u]) for u in obs_u)
                nl = np.array([sum(cnt(nul[n], obs_u[u]) for u in obs_u) for n in nulls])
                rows.append({"line": line, "cond": cond, "method": method, "L": "inf" if L is None else L, "units": len(obs_u),
                             "observed_total": sum(len(v) for v in obs_u.values()), "H(-1)": tm, "H(+1)": tp,
                             "null_median": float(np.median(nl)), "null_max": int(nl.max()), "null_n": len(nl),
                             "p_ge_H(-1)": float((nl >= tm).mean()), "p_ge_H(+1)": float((nl >= tp).mean())})
                print("   ", rows[-1], flush=True)
res = pd.DataFrame(rows)
res.to_csv(OUT + "_results.csv", index=False)
print("\ncell lines passing the gate:", passed)
met = []
for line in passed:
    r = res[(res.line == line) & (res.cond == "BSA") & (res.method == "B") & (res.L == PRIMARY_L)]
    if len(r):
        r = r.iloc[0]
        ok = bool(r["p_ge_H(-1)"] < 0.05 and r["p_ge_H(+1)"] >= 0.05)
        met.append(ok)
        print(f"PRIMARY {line}: p(MEK-1)={r['p_ge_H(-1)']} p(MEK+1)={r['p_ge_H(+1)']} -> {'MET' if ok else 'not met'}")
print(f"\ncriterion met in {sum(met)} of {len(passed)} cell lines (needed >= 2):", "CONSISTENT" if sum(met) >= 2 else "NOT established")
