#!/usr/bin/env python3
# 99DK45_build_pool_fh.py - part of the analysis code for: Who gets the annual kidney test? Glucose awareness, ongoing treatment, and living alone
# in the geography of albuminuria testing among Korean adults with diabetes. MIT License. Code only; no data are included.

import os, hashlib, sqlite3, unicodedata
import numpy as np, pandas as pd
NFC = lambda s: unicodedata.normalize("NFC", str(s))
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); PAN = os.path.join(ROOT, "02_패널"); GT = os.path.join(ROOT, "04_분석", "DMKID", "gate")
DB = os.environ["DMKID_DB"]
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest(); h0 = sha(DB); m0 = os.stat(DB).st_mtime
con = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)

T = "kchs__DT_DIA_KIDNEY__"
O = pd.read_sql(f'select year, fbd_region, population, "{T}SR" SR, "{T}SR_SE" SR_SE, "{T}N" N, "{T}CR" CR, "{T}CR_SE" CR_SE from region_year where year between 2011 and 2024', con)
O["fbd_region"] = O.fbd_region.map(NFC); O = O.sort_values(["year", "fbd_region"]).reset_index(drop=True)
assert len(O) == 229 * 14 and O.fbd_region.nunique() == 229 and not O.duplicated(["year", "fbd_region"]).any()
assert O[["SR", "N", "CR", "CR_SE"]].notna().all().all() and (O.SR > 0).all() and (O.SR < 100).all() and (O.CR > 0).all() and (O.CR < 100).all()
sub = O.SR_SE.isna(); O.loc[sub, ["year", "fbd_region", "SR", "CR", "CR_SE"]].assign(rule="SR_SE missing -> CR_SE of the same cell").to_csv(os.path.join(GT, "tables", "G00_se_substitute_cells.csv"), index=False, encoding="utf-8-sig")
O["SE_src"] = np.where(sub, "CR_SE", "SR_SE"); O["SE_used"] = O.SR_SE.where(~sub, O.CR_SE)
n0 = int((O.SE_used <= 0).sum()); O["SE_used"] = O.SE_used.clip(lower=0.05); O["CRSE_used"] = O.CR_SE.clip(lower=0.05)
p = O.SR / 100; O["y_logit"] = np.log(p / (1 - p)); O["v_logit"] = (O.SE_used / 100) ** 2 / (p * (1 - p)) ** 2
pc = O.CR / 100; O["y_logit_cr"] = np.log(pc / (1 - pc)); O["v_logit_cr"] = (O.CRSE_used / 100) ** 2 / (pc * (1 - pc)) ** 2
O["n_eff"] = np.maximum(np.round(p * (1 - p) / (O.SE_used / 100) ** 2), 10); O["y_eff"] = np.round(p * O.n_eff)

TE = "kchs__DT_DIA_EYE__"; E_ = pd.read_sql(f'select year, fbd_region, "{TE}SR" eye_SR, "{TE}SR_SE" eye_SE, "{TE}CR_SE" eye_CRSE from region_year where year between 2011 and 2024', con); E_["fbd_region"] = E_.fbd_region.map(NFC)
O = O.merge(E_, on=["year", "fbd_region"], how="left", validate="one_to_one"); assert O.eye_SR.notna().all() and (O.eye_SR > 0).all() and (O.eye_SR < 100).all()
O["eye_SE_used"] = O.eye_SE.fillna(O.eye_CRSE).clip(lower=0.05); pe = O.eye_SR / 100; O["y_logit_eye"] = np.log(pe / (1 - pe)); O["v_logit_eye"] = (O.eye_SE_used / 100) ** 2 / (pe * (1 - pe)) ** 2
print(f"[99DK45] eye-exam outcome SR {O.eye_SR.min():.1f}–{O.eye_SR.max():.1f} · SE substituted {int(O.eye_SE.isna().sum())}cells · cell correlation with kidney test {O.SR.corr(O.eye_SR):.3f}")
O.to_csv(os.path.join(PAN, "DMKID_fh_outcomes.csv"), index=False, encoding="utf-8-sig")
print(f"[99DK45] outcome {len(O)}행 · SR {O.SR.min():.1f}–{O.SR.max():.1f} · SE substituted {int(sub.sum())}cells · SE<=0 {n0}cells · N median {O.N.median():.0f} · n_eff median {O.n_eff.median():.0f}")

KCHS = {"walking_rate": "DT_H_EX_WALK", "moderate_pa_rate": "DT_H_EX_PHY", "glucose_awareness_rate": "DT_117075_DIA_AWAR", "dm_treatment_rate": "DT_DIA_TREAT",
        "dm_diagnosis_rate": "DT_DIA_DOCTOR", "obesity_rate": "DT_H_OBE_OBE", "smoking_rate": "DT_H_SM", "high_risk_drinking": "DT_H_DR_HIGH", "public_health_use_rate": "DT_NECE_CLINIC"}
R = pd.read_sql("select year, fbd_region, " + ", ".join(f'"kchs__{v}__SR" as {k}' for k, v in KCHS.items()) + " from region_year where year between 2011 and 2024", con); R["fbd_region"] = R.fbd_region.map(NFC)
P = O[["year", "fbd_region", "population", "SR"]].rename(columns={"SR": "dmkid_SR"}).merge(R, on=["year", "fbd_region"], how="left", validate="one_to_one")
DPV = {"urban_population_share": "urban_population_share", "physicians_per_1000": "physicians_per_1000", "sex_ratio": "sex_ratio", "fiscal_independence": "fiscal_independence", "pop80_share": "pop80_share",
       "public_sport_fac_per100k": "public_sports_facilities_per_100k", "im_specialists_per100k": "im_specialists_per_100k", "screening_uptake": "screening_uptake",
       "tertiary_educated_share": "tertiary_educated_share", "basic_livelihood_rate": "basic_livelihood_rate", "living_alone_elderly": "older_single_household_share",
       "clinics_per100k": "clinics_per_100k", "hit_and_run_rate": "hit_and_run_rate", "traffic_culture_index": "traffic_culture_index", "fires_per_10000": "fires_per_10000"}
D = pd.read_sql("select tag, year, fbd_region, " + ",".join(f'"{v}_raw"' for v in DPV.values()) + " from disease_panel where year between 2011 and 2024", con); D["fbd_region"] = D.fbd_region.map(NFC)
log = []
for k, v in DPV.items():
    c = v + "_raw"; ok = D.groupby("tag")[c].apply(lambda s: s.notna().sum() == 3206); tags = [t for t in ok[ok].index if not (k == "public_sport_fac_per100k" and t == "BRCA")]
    assert tags, (k, "no tag with complete 229x14 values")
    W = D[D.tag.isin(tags)].pivot_table(index=["year", "fbd_region"], columns="tag", values=c); spread = float((W.max(1) - W.min(1)).abs().max()); assert spread < 1e-9, (k, spread)
    P = P.merge(W.iloc[:, 0].rename(k).reset_index(), on=["year", "fbd_region"], how="left", validate="one_to_one"); log.append((k, c, len(tags), tags[0], spread))
miss = P.isna().sum(); print("[99DK45] source missing cells:", miss[miss > 0].to_dict())

P = P.sort_values(["fbd_region", "year"]).reset_index(drop=True); FILL = []
for c in [k for k, v in miss.items() if v > 0]:
    m = P[c].isna(); P[c] = P.groupby("fbd_region")[c].transform(lambda s: s.interpolate(method="linear", limit_area="inside")); assert P[c].notna().all(), c
    FILL.append(P.loc[m, ["year", "fbd_region", c]].rename(columns={c: "value_filled"}).assign(var=c, rule="year not published -> linear interpolation within district"))
pd.concat(FILL).to_csv(os.path.join(GT, "tables", "G00_fill_cells.csv"), index=False, encoding="utf-8-sig"); print("[99DK45] interpolated cells", sum(len(f) for f in FILL))
P = P.sort_values(["year", "fbd_region"]).reset_index(drop=True)
assert P.groupby("fbd_region").year.nunique().eq(14).all() and len(P) == 3206
P.to_csv(os.path.join(PAN, "EXT_canonical_pool_DMKID45_261127.csv"), index=False, encoding="utf-8-sig")
con.close(); h1 = sha(DB); m1 = os.stat(DB).st_mtime
open(os.path.join(GT, "G00_base_hash.txt"), "w").write(f"reference SQLite\nbefore sha256={h0} mtime={m0}\nafter sha256={h1} mtime={m1}\nidentical={h0 == h1 and m0 == m1}\n" +
    "KCHS rates = region_year kchs__<table>__SR: " + ", ".join(f"{k}<-{v}" for k, v in KCHS.items()) + "\n" + "\n".join(f"{a}<-{b} tags {c} (representative {d}) max difference between tags {e}" for a, b, c, d, e in log) + "\n")
print("[99DK45] pool", P.shape, "reference file hash unchanged:", h0 == h1 and m0 == m1)
print(P.drop(columns=["year", "fbd_region"]).describe().T[["count", "min", "50%", "max"]].round(2).to_string())
