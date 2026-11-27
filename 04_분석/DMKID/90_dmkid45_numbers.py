#!/usr/bin/env python3
# 90_dmkid45_numbers.py - part of the analysis code for: Who gets the annual kidney test? Glucose awareness, ongoing treatment, and living alone
# in the geography of albuminuria testing among Korean adults with diabetes. MIT License. Code only; no data are included.

import os, json, glob
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "results_std3"); PAN = os.path.join(os.path.dirname(os.path.dirname(HERE)), "02_패널")
rd = lambda f: pd.read_csv(os.path.join(RES, f)) if os.path.exists(os.path.join(RES, f)) else None
J = {"_meta": {"dummy": False, "source": "results_std3 (81fh_dmkid45.R)", "built_by": "90_dmkid45_numbers.py"}}
def rec(df, cols=None):
    df = df.copy(); out = []
    for _, r in df.iterrows():
        o = {}
        for k, v in r.items():
            if cols and k not in cols: continue
            if isinstance(v, (np.bool_, bool)): o[k] = bool(v)
            elif isinstance(v, (np.integer,)): o[k] = int(v)
            elif isinstance(v, (np.floating, float)): o[k] = None if pd.isna(v) else float(v)
            else: o[k] = None if (isinstance(v, float) and pd.isna(v)) else v
        out.append(o)
    return out

FO = pd.read_csv(os.path.join(PAN, "DMKID_fh_outcomes.csv"), encoding="utf-8-sig")
P = pd.read_csv(os.path.join(HERE, "panel_DMKID_std3.csv"), encoding="utf-8-sig")
med = FO.groupby("year").SR.median(); pw = FO.groupby("year").apply(lambda d: np.average(d.SR, weights=d.population))
J["data"] = dict(n_cells=int(len(FO)), n_regions=int(FO.fbd_region.nunique()), n_years=int(FO.year.nunique()), year0=int(FO.year.min()), year1=int(FO.year.max()),
                 SR_min=float(FO.SR.min()), SR_max=float(FO.SR.max()), SR_median=float(FO.SR.median()), N_median=float(FO.N.median()), N_min=int(FO.N.min()), N_max=int(FO.N.max()),
                 N_total=int(FO.N.sum()), se_substituted=int((FO.SE_src == "CR_SE").sum()), SR_median_by_year={str(k): float(v) for k, v in med.items()},
                 SR_popw_by_year={str(k): float(v) for k, v in pw.items()}, eye_SR_median=float(FO.eye_SR.median()), corr_kidney_eye=float(FO.SR.corr(FO.eye_SR)))
dm = FO.groupby("fbd_region").SR.mean(); J["data"].update(district_mean_p10=float(dm.quantile(.1)), district_mean_p90=float(dm.quantile(.9)), district_mean_min=float(dm.min()), district_mean_max=float(dm.max()))
FILL = pd.read_csv(os.path.join(HERE, "gate", "tables", "G00_fill_cells.csv"), encoding="utf-8-sig"); J["data"]["filled_cells"] = {k: int(v) for k, v in FILL.groupby("var").size().items()}
META = pd.read_csv(os.path.join(HERE, "panel_META_DMKID_std3.csv"), encoding="utf-8-sig")
J["vif"] = {r.variable: dict(vif=float(r.vif_final), role=r.role) for r in META.itertuples() if pd.notna(r.vif_final) and r.vif_final < 1e6}

WIN = {"W1": (2011, 2015), "W2": (2016, 2019), "W3": (2020, 2024)}
M = META[(META.role.isin(["forced", "candidate"]))].variable.tolist()
t1 = {}
for w, (a, b) in WIN.items():
    d = P[(P.year >= a) & (P.year <= b)]; f = FO[(FO.year >= a) & (FO.year <= b)]
    t1[w] = dict(n_cells=int(len(d)), SR_median=float(f.SR.median()), SR_p10=float(f.SR.quantile(.1)), SR_p90=float(f.SR.quantile(.9)), N_median=float(f.N.median()), CR_median=float(f.CR.median()), CR_p10=float(f.CR.quantile(.1)), CR_p90=float(f.CR.quantile(.9)),
                 covariates={v: dict(mean=float(d[v + "_raw"].mean()), sd=float(d[v + "_raw"].std())) for v in M})
J["table1"] = t1

S0 = rd("S0_screen.csv"); J["screen"] = {k: v for k, v in rec(S0)[0].items() if k != "track"}
S2 = rd("S2_setcompare.csv"); J["setcompare"] = rec(S2)
S3 = rd("S3_main_OR.csv"); J["main"] = rec(S3)
J["hypothesis"] = rec(S3[S3.role == "hypothesis"]); J["forced"] = rec(S3[S3.role == "forced"])
J["negcontrol"] = rec(rd("S3_negcontrol.csv"))
J["fit"] = rec(rd("S3_main_fit.csv"))[0]; J["varpart"] = {r["component"]: r for r in rec(rd("S3_varpart.csv"))}
J["vs_forced"] = rec(rd("S3_vs_forced_only.csv"))[0]
hy = rd("S3_main_hyper.csv"); J["hyper"] = {r["hyperpar"]: dict(mean=r["mean"], lo=r["X0.025quant"], hi=r["X0.975quant"]) for r in rec(hy)}
sp = rd("S3_spatial_OR.csv"); J["spatial"] = dict(n_hot=int((sp["class"] == "hotspot").sum()), n_cold=int((sp["class"] == "coldspot").sum()), OR_p10=float(sp.OR.quantile(.1)), OR_p90=float(sp.OR.quantile(.9)),
                                              hot_by_sido=sp[sp["class"] == "hotspot"].sido.value_counts().to_dict(), cold_by_sido=sp[sp["class"] == "coldspot"].sido.value_counts().to_dict())
ye = rd("S3_year_effect.csv"); J["year_effect"] = rec(ye)

HYP = S3[S3.role == "hypothesis"]["cov"].tolist(); main = S3.set_index("cov")
def same(o, v):
    if o is None or pd.isna(o.get("OR", np.nan)): return None
    return bool(o["cred"]) and np.sign(np.log(o["OR"])) == np.sign(np.log(main.loc[v, "OR"]))
ALT = {}
def addalt(name, df, filt=None, covcol="cov"):
    if df is None: return
    d = df if filt is None else df[filt(df)]
    for v in HYP:
        x = d[d[covcol] == v]
        if len(x) == 1: ALT.setdefault(v, {})[name] = dict(OR=float(x.OR.iloc[0]), lo=float(x.lo.iloc[0]), hi=float(x.hi.iloc[0]), cred=bool(x.cred.iloc[0]))
S7 = rd("S7_multiverse_summary.csv")
if S7 is not None: J["multiverse"] = rec(S7); J["multiverse_n_specs"] = int(rd("S7_multiverse_specs.csv").shape[0])
S8 = rd("S8_KH.csv")
if S8 is not None:
    for m in ("KH_II", "KH_III", "KH_IV"): addalt(m, S8, lambda d, m=m: d.model == m)
    J["kh_waic"] = {m: float(S8[S8.model == m].WAIC.iloc[0]) for m in S8.model.unique()}
S9 = rd("S9_between_within.csv")
if S9 is not None: J["between_within"] = rec(S9)
S10 = rd("S10_lag.csv")
if S10 is not None:
    for L_ in (1, 2): addalt(f"lag{L_}", S10, lambda d, L_=L_: d.lag == L_)
S11 = rd("S11_leave_one_sido.csv")
if S11 is not None:
    J["loo_sido"] = {v: dict(n=int((S11["cov"] == v).sum()), n_cred_same=int(sum(same(r, v) for r in rec(S11[S11["cov"] == v]))), OR_min=float(S11[S11["cov"] == v].OR.min()), OR_max=float(S11[S11["cov"] == v].OR.max())) for v in HYP}
S12 = rd("S12_likelihood.csv")
if S12 is not None:
    for lk in S12.likelihood.unique(): addalt(f"lik_{lk}", S12, lambda d, lk=lk: d.likelihood == lk)
S13 = rd("S13_graph_prior.csv")
if S13 is not None:
    for vt in S13.variant.unique(): addalt(vt, S13, lambda d, vt=vt: d.variant == vt)
S16 = rd("S16_RSR.csv")
if S16 is not None and "cov" in S16.columns: J["rsr"] = rec(S16[S16["cov"].isin(HYP)])
S18 = rd("S18_influence.csv")
if S18 is not None: addalt("influence", S18); J["influence_variant"] = str(S18.variant.iloc[0])
S19 = rd("S19_step2013.csv")
if S19 is not None:
    for vt in S19.variant.unique(): addalt(vt, S19, lambda d, vt=vt: d.variant == vt)
S20 = rd("S20_sensitivity_extra.csv")
if S20 is not None:
    for a in S20.added.unique(): addalt(f"plus_{a}", S20, lambda d, a=a: d.added == a)
S4 = rd("S4_window_OR.csv")
if S4 is not None: J["windows"] = rec(S4[S4["cov"].isin(HYP)])
S4i = rd("S4_interaction.csv")
if S4i is not None: J["window_interaction"] = rec(S4i)
S5 = rd("S5_covid.csv")
if S5 is not None: J["covid"] = rec(S5)
S6 = rd("S6_moran_year.csv")
if S6 is not None: J["moran_year"] = rec(S6); J["kendallW"] = float(rd("S6_kendallW.csv").kendall_W.iloc[0])
S14 = rd("S14_eye_OR.csv")
if S14 is not None: J["eye"] = rec(S14[S14["cov"].isin(HYP)]); J["eye_summary"] = rec(rd("S14_eye_summary.csv"))[0]
S17 = rd("S17_region_slopes.csv")
if S17 is not None and "cov" in S17.columns: J["region_slopes"] = rec(S17)
S21 = rd("S21_drop_living_alone.csv")
if S21 is not None: J["drop_living_alone"] = rec(S21[S21.role == "hypothesis"])
J["n_hyp"] = int(len(HYP)); J["expected_chance"] = float(len(HYP) * 0.05)
S44 = rd("S44_reverse_posthoc.csv")
if S44 is not None: J["reverse_posthoc"] = rec(S44)

mv = {r["cov"]: r for r in J.get("multiverse", [])}
for h in J["hypothesis"]:
    v = h["cov"]; alts = ALT.get(v, {}); n_alt = len(alts); n_same = sum(1 for a in alts.values() if a["cred"] and np.sign(np.log(a["OR"])) == np.sign(np.log(h["OR"])))
    h["n_alt"] = n_alt; h["n_alt_cred_same"] = n_same; h["alt"] = alts
    kh_ok = all(k in alts and alts[k]["cred"] and np.sign(np.log(alts[k]["OR"])) == np.sign(np.log(h["OR"])) for k in ("KH_II", "KH_IV"))
    m = mv.get(v); mv_ok = bool(m and m["cred_frac"] >= 0.75 and m["sign_agree"] >= 0.95)
    h["mv_cred_frac"] = m["cred_frac"] if m else None; h["mv_sign_agree"] = m["sign_agree"] if m else None
    h["verdict"] = ("robust" if (h["cred"] and kh_ok and mv_ok) else "supported" if (h["cred"] and n_alt and n_same > n_alt / 2) else "fragile" if h["cred"] else "not_supported")
J["verdict_counts"] = pd.Series([h["verdict"] for h in J["hypothesis"]]).value_counts().to_dict()
json.dump(J, open(os.path.join(HERE, "numbers_dmkid45.json"), "w"), ensure_ascii=False, indent=1, default=str)
print("numbers_dmkid45.json", {h["cov"]: (round(h["OR"], 3), h["verdict"], f'{h["n_alt_cred_same"]}/{h["n_alt"]}', h["mv_cred_frac"]) for h in J["hypothesis"]})
