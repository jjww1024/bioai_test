# -*- coding: utf-8 -*-
"""도킹 점수의 크기 편향 보정 — 41번 결론을 다시 세운다.

41번에서 나온 두 결과:
  1단계  HSD17B13 실측 활성 60종 대 비활성 60종   친화도 AUC 0.780  p=6.2e-08
         -> '도킹 해석 가능' 판정
  2단계  cand_top 중앙 -8.64  대  random_np 중앙 -8.67  p=0.49
         -> '유사도 순위와 도킹 불일치' 판정

그런데 친화도와 중원자수의 Spearman rho가 -0.715 (p=5.4e-48)였다.
도킹 점수 분산의 절반이 분자 크기로 설명된다. Vina/smina 계열 점수함수의
알려진 편향이고, 이 프로젝트도 과거(12~15번)에 Ligand Efficiency 보정으로
같은 문제를 다룬 적이 있다.

세트별 크기가 실제로 달랐다:
  cand_top        중원자 21  MW 286
  random_np       중원자 26  MW 358
  hsd13_active    중원자 31  MW 451
  hsd13_inactive  중원자 29  MW 433

즉 1단계의 '통과'는 활성이 비활성보다 약간 크다는 사실에 일부 기인하고,
2단계의 '불일치'는 후보가 무작위 천연물보다 작다는 사실에 가려진 것이다.
두 판정 모두 보정 없이는 신뢰할 수 없다.

보정 세 가지를 각각 적용하고 결론이 일치하는지 본다 — 하나만 쓰면
그 지표의 편향에 다시 걸린다:

  (A) Ligand Efficiency   LE = -affinity / 중원자수
      작은 분자가 유리한 반대 방향 편향이 있다. 후보가 더 작으므로
      LE 단독으로는 후보에게 부당하게 유리하다.

  (B) 크기 회귀 잔차       affinity ~ 중원자수 선형회귀의 잔차
      '같은 크기 대비 예상보다 잘 붙는가'. 양방향 편향이 모두 제거된다.
      회귀는 random_np(배경)에서만 적합해, 후보 분포가 기준선을 끌고 가지
      않게 한다.

  (C) 크기 구간 일치 비교   중원자수 구간을 나눠 구간 내에서만 비교
      회귀의 선형 가정에도 의존하지 않는 가장 보수적인 방법.

출력: data/reports/261201_docking_corrected.csv
"""
import sys
try:
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
except Exception:
    pass

import os
import glob
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen
from sklearn.metrics import roc_auc_score
from scipy.stats import spearmanr, mannwhitneyu

RDLogger.DisableLog("rdApp.*")

SCORES = "data/reports/261201_docking_scores.csv"
CANDS = "data/screening/261130_hsd17b_candidates.csv"
WORK = "data/interim/docking_261201"
OUT = "data/reports/261201_docking_corrected.csv"

# ---- 점수 + 물성 ------------------------------------------------------------------
d = pd.read_csv(SCORES)
props = {}
for f in glob.glob(f"{WORK}/ligands_*.sdf"):
    for m in Chem.SDMolSupplier(f, removeHs=False):
        if m is None:
            continue
        mm = Chem.RemoveHs(m)
        props[m.GetProp("_Name")] = dict(
            heavy=mm.GetNumHeavyAtoms(), mw=Descriptors.MolWt(mm),
            logp=Crippen.MolLogP(mm), tpsa=Descriptors.TPSA(mm),
            rings=Descriptors.RingCount(mm))
pr = pd.DataFrame(props).T.rename_axis("id").reset_index()
d = d.merge(pr, on="id", how="left").dropna(subset=["heavy"])
d["heavy"] = d.heavy.astype(float)
d["LE"] = -d.affinity / d.heavy

# 유사도 순위 복원 (smina가 입력 SD 속성을 보존하지 않는다)
cd = pd.read_csv(CANDS)[["id", "rank", "sim_hsd17b", "np_classifier_class", "name"]]
cd["id"] = cd.id.astype(str)
d["id"] = d.id.astype(str)
d = d.merge(cd, on="id", how="left")

print("=" * 78)
print(f"도킹 점수 {len(d)}종  |  크기 편향 진단")
print("=" * 78)
for c in ("heavy", "mw", "logp", "tpsa", "rings"):
    r, p = spearmanr(d[c].astype(float), d.affinity)
    print(f"  친화도 vs {c:6s}  Spearman rho {r:+.3f}  p={p:.2e}")

# ---- (B) 배경 회귀 ----------------------------------------------------------------
bg = d[d.lig_set == "random_np"]
a, b = np.polyfit(bg.heavy, bg.affinity, 1)
d["pred"] = a * d.heavy + b
d["resid"] = d.affinity - d["pred"]      # 음수 = 크기 대비 더 잘 붙음
print(f"\n  배경 회귀 (random_np {len(bg)}종): affinity = {a:+.4f} x 중원자수 {b:+.3f}")
print(f"  중원자 1개당 {-a:.3f} kcal/mol — 이만큼은 크기만으로 얻는 점수다")

# ---- 세트별 3지표 -----------------------------------------------------------------
print("\n" + "=" * 78)
print("세트별 — 원점수 / LE / 크기회귀 잔차")
print("=" * 78)
order = ["cand_top", "band_mid", "band_low", "random_np", "hsd13_active", "hsd13_inactive"]
hdr = f"{'세트':16s} {'n':>4s} {'중원자':>6s} {'친화도':>8s} {'LE':>7s} {'잔차':>8s}"
print(hdr)
print("-" * len(hdr))
rows = []
for nm in order:
    v = d[d.lig_set == nm]
    if not len(v):
        continue
    rows.append(dict(세트=nm, n=len(v), 중원자중앙=v.heavy.median(),
                     친화도중앙=v.affinity.median(), LE중앙=v.LE.median(),
                     잔차중앙=v.resid.median()))
    print(f"{nm:16s} {len(v):4d} {v.heavy.median():6.0f} {v.affinity.median():8.2f} "
          f"{v.LE.median():7.3f} {v.resid.median():+8.2f}")

# ---- 1단계 재판정 -----------------------------------------------------------------
print("\n" + "=" * 78)
print("1단계 재판정 — 도킹이 HSD17B13 활성/비활성을 가르는가")
print("=" * 78)
A = d[d.lig_set == "hsd13_active"]
I = d[d.lig_set == "hsd13_inactive"]
y = np.r_[np.ones(len(A), int), np.zeros(len(I), int)]
print(f"  중원자수 중앙값: 활성 {A.heavy.median():.0f}  비활성 {I.heavy.median():.0f}")
r_h, p_h = mannwhitneyu(A.heavy, I.heavy, alternative="two-sided")
print(f"  크기 차이 자체의 유의성 p={p_h:.3f}  "
      f"{'(크기가 다르므로 원점수 비교는 교란된다)' if p_h < 0.05 else '(크기는 유사)'}")
for nm, s, dirn in (("원점수", -np.r_[A.affinity, I.affinity], "less"),
                    ("LE", np.r_[A.LE, I.LE], "greater"),
                    ("크기회귀 잔차", -np.r_[A.resid, I.resid], "less")):
    auc = roc_auc_score(y, s)
    col = {"원점수": "affinity", "LE": "LE", "크기회귀 잔차": "resid"}[nm]
    u, p = mannwhitneyu(A[col], I[col], alternative=dirn)
    print(f"  {nm:14s} AUC {auc:.3f}   p={p:.2e}")

# (C) 크기 구간 일치
print("\n  크기 구간 일치 비교 (중원자수 구간 내 활성 대 비활성):")
bins = [(0, 25), (25, 30), (30, 35), (35, 100)]
for lo, hi in bins:
    aa = A[(A.heavy >= lo) & (A.heavy < hi)]
    ii = I[(I.heavy >= lo) & (I.heavy < hi)]
    if len(aa) < 5 or len(ii) < 5:
        print(f"    중원자 {lo}~{hi}: 표본 부족 (활성 {len(aa)} / 비활성 {len(ii)})")
        continue
    yy = np.r_[np.ones(len(aa), int), np.zeros(len(ii), int)]
    auc = roc_auc_score(yy, -np.r_[aa.affinity, ii.affinity])
    u, p = mannwhitneyu(aa.affinity, ii.affinity, alternative="less")
    print(f"    중원자 {lo}~{hi}: 활성 {len(aa)} / 비활성 {len(ii)}  "
          f"AUC {auc:.3f}  p={p:.3f}")

# ---- 2단계 재판정 -----------------------------------------------------------------
print("\n" + "=" * 78)
print("2단계 재판정 — 유사도 순위 상위가 무작위 천연물보다 잘 붙는가")
print("=" * 78)
ct = d[d.lig_set == "cand_top"]
rn = d[d.lig_set == "random_np"]
print(f"  중원자수 중앙값: cand_top {ct.heavy.median():.0f}  random_np {rn.heavy.median():.0f}")
r_h, p_h = mannwhitneyu(ct.heavy, rn.heavy, alternative="two-sided")
print(f"  크기 차이 유의성 p={p_h:.2e}  "
      f"{'(교란됨 — 보정 필수)' if p_h < 0.05 else ''}")
for nm, col, dirn in (("원점수", "affinity", "less"), ("LE", "LE", "greater"),
                      ("크기회귀 잔차", "resid", "less")):
    u, p = mannwhitneyu(ct[col], rn[col], alternative=dirn)
    print(f"  {nm:14s} cand_top {ct[col].median():+.3f}  random_np {rn[col].median():+.3f}  "
          f"차 {ct[col].median() - rn[col].median():+.3f}  p={p:.2e}")

print("\n  크기 구간 일치 비교 (cand_top 대 random_np):")
for lo, hi in [(0, 20), (20, 24), (24, 28), (28, 100)]:
    cc = ct[(ct.heavy >= lo) & (ct.heavy < hi)]
    rr = rn[(rn.heavy >= lo) & (rn.heavy < hi)]
    if len(cc) < 5 or len(rr) < 5:
        print(f"    중원자 {lo}~{hi}: 표본 부족 (후보 {len(cc)} / 무작위 {len(rr)})")
        continue
    u, p = mannwhitneyu(cc.affinity, rr.affinity, alternative="less")
    print(f"    중원자 {lo}~{hi}: 후보 {len(cc)} / 무작위 {len(rr)}  "
          f"중앙값 {cc.affinity.median():+.2f} 대 {rr.affinity.median():+.2f}  p={p:.3f}")

# ---- 순위 상관 -------------------------------------------------------------------
print("\n" + "=" * 78)
print("유사도 순위와 도킹의 상관 (후보 3세트, 순위 복원분)")
print("=" * 78)
sub = d[d.lig_set.isin(["cand_top", "band_mid", "band_low"]) & d["rank"].notna()]
print(f"  순위 복원 {len(sub)}종")
if len(sub) > 20:
    for nm, col, sign in (("원점수", "affinity", +1), ("LE", "LE", -1),
                          ("크기회귀 잔차", "resid", +1)):
        r, p = spearmanr(sub["rank"], sub[col])
        agree = "일치" if (r * sign > 0 and p < 0.05) else ("불일치" if p < 0.05 else "무상관")
        print(f"  순위 vs {nm:14s} rho {r:+.3f}  p={p:.3f}   {agree}")
    r, p = spearmanr(sub.sim_hsd17b, sub.resid)
    print(f"  유사도값 vs 잔차       rho {r:+.3f}  p={p:.3f}")

os.makedirs(os.path.dirname(OUT), exist_ok=True)
d.to_csv(OUT, index=False, encoding="utf-8-sig")

# ---- 교집합 후보 ------------------------------------------------------------------
print("\n" + "=" * 78)
print("두 방법 교집합 — 유사도 상위 100 중 크기 보정 잔차 상위")
print("=" * 78)
top = (d[(d.lig_set == "cand_top")].sort_values("resid")
       .head(15)[["id", "name", "rank", "sim_hsd17b", "affinity", "heavy", "LE",
                  "resid", "np_classifier_class"]])
pd.set_option("display.max_colwidth", 30)
print(top.to_string(index=False))
print(f"\n저장 -> {OUT}")
