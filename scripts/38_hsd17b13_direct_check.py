# -*- coding: utf-8 -*-
"""한 번도 안 돌려본 검증 — 기준물 유사도가 HSD17B13 활성과 상관이 있나.

지금까지의 검증은 전부 '대리 타깃'에서 끝났다.
  17bHSD 기준물 22개가 HSD17B1/2/3 양성을 회수한다  EF 60.0x  (측정됨)
  그 분자들이 HSD17B13을 막는가                      측정 안 됨

HSD17B13 천연물 활성 데이터는 공개 영역에 0개라서 '천연물로' 재는 건 불가능하다.
그런데 HSD17B13 활성 데이터 자체는 있다 — 합성물이지만 2,741개 활성과
210개 실측 비활성이다. 둘 다 같은 제약사 특허 시리즈이므로 화학 영역이 같다.
영역 차이가 양쪽에 똑같이 걸리므로, 둘 사이의 분리는 영역 효과가 아니다.

시험:
  기준물 집합과의 최근접 Tanimoto로 2,951개(활성 2,741 + 비활성 210)를 줄 세운다.
  활성이 비활성보다 위에 오는가.

  양성 결과가 나오면: '17bHSD 저해 천연물과 닮음'이 HSD17B13 결합과 상관이 있다.
  음성 결과가 나오면: 두 가지 중 하나다 —
      (가) 상관이 없다
      (나) 이 시험이 너무 어렵다. 활성과 비활성이 같은 특허 시리즈의 유사체라
           구조 차이가 극히 작다(활성 절벽). 유사도 방식이 가장 못하는 조건이다.
  그래서 음성이어도 결론을 못 내지만, 양성이면 강한 근거다.

대조군:
  HSD11B1 24개  — 대리 시험에서 AUC 0.489로 꼴등이었던 집합
  AKR 40개      — 0.807
  혼합 86개     — 35번이 쓴 집합
  무작위        — 기준선

출력: data/reports/261201_hsd17b13_direct_check.csv
"""
import sys
try:
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
except Exception:
    pass

import os
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator as rfg
from rdkit.ML.Scoring import Scoring
from sklearn.metrics import roc_auc_score
from scipy.stats import mannwhitneyu

RDLogger.DisableLog("rdApp.*")

PROXY = "data/processed/261124_proxy_targets.csv"
LIGANDS = "data/processed/261010_curated_ligands.csv"
REPDIR = "data/reports"
SEED = 42
ALPHA = 20.0

HSD17B = {"HSD17B1", "HSD17B2", "HSD17B3"}
AKR = {"AKR1B1", "AKR1C3"}
GSIM = rfg.GetMorganGenerator(radius=2, fpSize=2048)


def simfp(m):
    return GSIM.GetCountFingerprint(m)


def bedroc(y, s, alpha=ALPHA):
    o = np.argsort(-np.asarray(s))
    return Scoring.CalcBEDROC([[int(v)] for v in np.asarray(y)[o]], 0, alpha)


def ef(y, s, frac=0.01):
    y = np.asarray(y)
    k = max(int(round(len(y) * frac)), 1)
    o = np.argsort(-np.asarray(s))[:k]
    return y[o].mean() / y.mean()


# ---- 기준물 --------------------------------------------------------------------
px = pd.read_csv(PROXY)
pos = px[(px.is_np) & (px.label == 1)].drop_duplicates("canonical_smiles").reset_index(drop=True)
pmols, pgene = [], []
for s, g in zip(pos.canonical_smiles, pos.gene):
    m = Chem.MolFromSmiles(str(s))
    if m is not None:
        pmols.append(m); pgene.append(g)
pgene = np.array(pgene)
pfps = [simfp(m) for m in pmols]
SETS = {
    "17bHSD 22개 (현재 기준물)": np.where(np.isin(pgene, list(HSD17B)))[0],
    "HSD11B1 24개": np.where(pgene == "HSD11B1")[0],
    "AKR 40개": np.where(np.isin(pgene, list(AKR)))[0],
    "혼합 86개 (35번)": np.arange(len(pmols)),
}

# ---- HSD17B13 실측 데이터 ---------------------------------------------------------
lig = pd.read_csv(LIGANDS, low_memory=False)
mols, y = [], []
for s, lab in zip(lig.canonical_smiles, lig.label):
    m = Chem.MolFromSmiles(str(s))
    if m is None:
        continue
    mols.append(m); y.append(1 if str(lab).strip() == "active" else 0)
y = np.array(y)
qfps = [simfp(m) for m in mols]

print("=" * 78)
print("HSD17B13 실측 데이터 — 둘 다 합성 특허 시리즈 (화학 영역 동일)")
print("=" * 78)
print(f"  활성 {int(y.sum()):,}개 (IC50 <= 10uM)   비활성 {int((1-y).sum()):,}개 (IC50 >= 20uM)")
print(f"  영역 차이가 양쪽에 똑같이 걸리므로, 둘 사이의 분리는 영역 효과가 아니다.")

rows = []
print("\n" + "=" * 78)
print("기준물 유사도로 활성/비활성을 가를 수 있나")
print("=" * 78)
for name, idx in SETS.items():
    ref = [pfps[i] for i in idx]
    s = np.array([max(DataStructs.BulkTanimotoSimilarity(f, ref)) for f in qfps])
    auc = roc_auc_score(y, s)
    u, p = mannwhitneyu(s[y == 1], s[y == 0], alternative="two-sided")
    r = {"기준물집합": name, "n_ref": len(idx), "AUC": auc, "BEDROC": bedroc(y, s),
         "EF1": ef(y, s), "p(Mann-Whitney)": p,
         "활성_유사도_중앙값": float(np.median(s[y == 1])),
         "비활성_유사도_중앙값": float(np.median(s[y == 0])),
         "활성_유사도_최대": float(s[y == 1].max()),
         "전체_유사도_최대": float(s.max())}
    rows.append(r)
    print(f"  {name:26s} AUC {auc:.3f}  BEDROC {r['BEDROC']:.3f}  "
          f"EF1% {r['EF1']:5.2f}x  p={p:.2e}")
    print(f"  {'':26s} 유사도 중앙값: 활성 {r['활성_유사도_중앙값']:.3f} / "
          f"비활성 {r['비활성_유사도_중앙값']:.3f}   최대 {r['전체_유사도_최대']:.3f}")

# 무작위 기준선
rng = np.random.default_rng(SEED)
aucs = [roc_auc_score(y, rng.random(len(y))) for _ in range(200)]
print(f"\n  {'무작위 기준선 (200회)':26s} AUC {np.mean(aucs):.3f} +- {np.std(aucs):.3f}")
rows.append({"기준물집합": "무작위 기준선", "n_ref": 0, "AUC": float(np.mean(aucs)),
             "BEDROC": np.nan, "EF1": 1.0, "p(Mann-Whitney)": np.nan,
             "활성_유사도_중앙값": np.nan, "비활성_유사도_중앙값": np.nan,
             "활성_유사도_최대": np.nan, "전체_유사도_최대": np.nan})

# ---- 적용 범위 — 애초에 겹치기는 하나 -------------------------------------------------
ref = [pfps[i] for i in SETS["17bHSD 22개 (현재 기준물)"]]
s17 = np.array([max(DataStructs.BulkTanimotoSimilarity(f, ref)) for f in qfps])
print("\n" + "=" * 78)
print("적용 범위 — HSD17B13 실측 분자가 기준물 22개와 애초에 닮았나")
print("=" * 78)
for t in (0.3, 0.4, 0.5, 0.6, 0.7):
    print(f"  Tanimoto >= {t:.1f} : {int((s17 >= t).sum()):,}개 / {len(s17):,} "
          f"({(s17 >= t).mean()*100:.1f}%)")
print(f"  중앙값 {np.median(s17):.3f}   최대 {s17.max():.3f}")

os.makedirs(REPDIR, exist_ok=True)
pd.DataFrame(rows).to_csv(f"{REPDIR}/261201_hsd17b13_direct_check.csv",
                          index=False, encoding="utf-8-sig")
print(f"\n저장 -> {REPDIR}/261201_hsd17b13_direct_check.csv")
print("\n[해석 주의] 활성 2,741과 비활성 210은 같은 특허 시리즈의 유사체다.")
print("            구조 차이가 극히 작은 활성 절벽 조건이고, 유사도 방식이")
print("            가장 못하는 설정이다. 음성이어도 '상관 없음'으로 단정할 수 없다.")
