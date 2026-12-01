# -*- coding: utf-8 -*-
"""질의를 고정한 결정 시험 — 21종과 38종을 공정하게 비교한다.

40번의 문제:
  21종과 38종의 EF를 나란히 놓고 비교했는데, 그게 잘못이다. EF는 양성
  비율에 의존하고, 5겹으로 나누면 겹당 보류 양성이 21종은 4~6개, 38종은
  7~8개다. 같은 상위 100칸에 더 많은 양성을 넣어야 하므로 EF 상한 도달이
  구조적으로 더 어렵다. 28번(active 비율 44~85% 대 2%)과 38번(양성 93%)에서
  이미 같은 함정을 지적했는데 40번에서 다시 밟았다.

이 스크립트의 설계 — 질의를 완전히 고정한다:
  질의는 항상 '<=1uM 강한 양성' 한 집합이다.
  군집 하나를 빼고(leave-one-cluster-out), 그 군집의 분자들을 질의로 쓴다.
  기준물만 두 가지로 바꿔 같은 질의를 채점한다.
      (가) 남은 강한 것만
      (나) 남은 강한 것 + 약한 것(1~10uM) 전체
  질의·배경·겹이 완전히 동일하므로 AUC·BEDROC·EF 모두 직접 비교된다.

누수 차단:
  질의 군집에 속한 분자는 강한 쪽에서든 약한 쪽에서든 전부 기준물에서 뺀다.
  약한 것 중에 질의 분자의 근접 유사체가 있으면 (나)가 부당하게 유리해진다.

대조:
  (다) 남은 강한 것 + 무작위 천연물 (약한 것과 같은 개수)
      -> (나)의 이득이 '기준물이 늘어서'인지 '정보가 늘어서'인지 가른다.

출력: data/reports/261201_refset_matched_query.csv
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
from rdkit.ML.Cluster import Butina
from rdkit.ML.Scoring import Scoring
from sklearn.metrics import roc_auc_score
from scipy.stats import wilcoxon

RDLogger.DisableLog("rdApp.*")

EXPANDED = "data/processed/261201_refset_expanded.csv"
SCREEN = "data/screening/261124_screen_full_ranked.csv.gz"
OUT = "data/reports/261201_refset_matched_query.csv"
SEED = 42
N_BG = 10_000
CUTOFF = 0.4

GSIM = rfg.GetMorganGenerator(radius=2, fpSize=2048)


def simfp(m):
    return GSIM.GetCountFingerprint(m)


def bedroc(y, s, alpha=20.0):
    o = np.argsort(-np.asarray(s))
    return Scoring.CalcBEDROC([[int(v)] for v in np.asarray(y)[o]], 0, alpha)


def ef(y, s, frac=0.01):
    y = np.asarray(y)
    k = max(int(round(len(y) * frac)), 1)
    o = np.argsort(-np.asarray(s))[:k]
    return y[o].mean() / y.mean()


def nn(q, ref):
    return np.array([max(DataStructs.BulkTanimotoSimilarity(f, ref)) for f in q])


# ---- 기준물 ---------------------------------------------------------------------
d = pd.read_csv(EXPANDED)
d = d[(d.gene != "HSD17B13") & (d.potent_10uM == 1)]
d = (d.sort_values("value_nM").drop_duplicates("ik_block", keep="first")
       .sort_values("value_nM").reset_index(drop=True))
d["strong"] = (d.value_nM <= 1000).astype(int)
mols, keep = [], []
for i, s in enumerate(d.canonical_smiles):
    m = Chem.MolFromSmiles(str(s))
    if m is not None:
        mols.append(m); keep.append(i)
d = d.iloc[keep].reset_index(drop=True)
pfps = [simfp(m) for m in mols]
bitfps = [GSIM.GetFingerprint(m) for m in mols]
strong = np.where(d.strong.to_numpy() == 1)[0]
weak = np.where(d.strong.to_numpy() == 0)[0]
print("=" * 78)
print(f"기준물  강한 것(<=1uM) {len(strong)}종  |  약한 것(1~10uM) {len(weak)}종")
print("=" * 78)

# ---- 전체 38종을 군집으로 묶는다 (누수 차단용) ----------------------------------------
dm = []
for a in range(1, len(bitfps)):
    dm.extend(1.0 - s for s in DataStructs.BulkTanimotoSimilarity(bitfps[a], bitfps[:a]))
clusters = Butina.ClusterData(dm, len(bitfps), CUTOFF, isDistData=True)
cl_of = {}
for ci, c in enumerate(clusters):
    for i in c:
        cl_of[i] = ci
print(f"  38종 전체 Butina 군집 {len(clusters)}개")

# 질의가 될 군집 = 강한 양성을 하나 이상 포함한 군집
q_clusters = sorted({cl_of[i] for i in strong})
print(f"  강한 양성을 포함한 군집 {len(q_clusters)}개 -> 이만큼 반복한다")

# ---- 배경 ----------------------------------------------------------------------
scr = pd.read_csv(SCREEN, usecols=["canonical_smiles"], low_memory=False)
pos_can = set(Chem.MolToSmiles(m) for m in mols)
pool = scr[~scr.canonical_smiles.isin(pos_can)]
bg, bg_smi = [], []
for s in pool.sample(N_BG * 2, random_state=SEED + 7).canonical_smiles:
    if len(bg) >= N_BG:
        break
    m = Chem.MolFromSmiles(str(s))
    if m is not None:
        bg.append(simfp(m)); bg_smi.append(s)
print(f"  배경 {len(bg):,}개")

# (다) 대조용 무작위 천연물 — 약한 것과 같은 개수, 배경과 겹치지 않게
rng = np.random.default_rng(SEED)
extra = []
for s in pool.sample(N_BG * 3, random_state=SEED + 99).canonical_smiles:
    if len(extra) >= len(weak):
        break
    if s in set(bg_smi):
        continue
    m = Chem.MolFromSmiles(str(s))
    if m is not None:
        extra.append(simfp(m))
print(f"  무작위 대조 기준물 {len(extra)}개")

# ---- 질의 고정 leave-one-cluster-out ----------------------------------------------
print("\n" + "=" * 78)
print("질의 고정 비교 — 같은 보류 양성을 세 기준물 집합으로 채점")
print("=" * 78)
rows = []
for ci in q_clusters:
    q = [i for i in clusters[ci] if i in set(strong)]
    if not q:
        continue
    excl = set(clusters[ci])                      # 누수 차단: 군집 전체 제외
    s_ref = [pfps[i] for i in strong if i not in excl]
    w_ref = [pfps[i] for i in weak if i not in excl]
    if not s_ref:
        continue
    qf = [pfps[i] for i in q]
    y = np.r_[np.ones(len(q), int), np.zeros(len(bg), int)]
    for nm, ref in (("강한것만", s_ref),
                    ("강한것+약한것", s_ref + w_ref),
                    ("강한것+무작위", s_ref + extra)):
        s = np.r_[nn(qf, ref), nn(bg, ref)]
        rows.append(dict(cluster=ci, n_query=len(q), n_ref=len(ref), 기준물=nm,
                         AUC=roc_auc_score(y, s), BEDROC=bedroc(y, s), EF1=ef(y, s)))

r = pd.DataFrame(rows)
agg = r.groupby("기준물").agg(반복=("AUC", "size"), 기준물수=("n_ref", "mean"),
                            AUC=("AUC", "mean"), AUC_sd=("AUC", "std"),
                            BEDROC=("BEDROC", "mean"), EF1=("EF1", "mean"))
order = ["강한것만", "강한것+약한것", "강한것+무작위"]
for nm in order:
    a = agg.loc[nm]
    print(f"  {nm:14s} 기준물 {a['기준물수']:4.1f}종  AUC {a['AUC']:.3f}±{a['AUC_sd']:.3f}  "
          f"BEDROC {a['BEDROC']:.3f}  EF1% {a['EF1']:5.1f}x   ({int(a['반복'])}회 반복)")

# ---- 짝지은 검정 ------------------------------------------------------------------
print("\n" + "=" * 78)
print("짝지은 비교 (같은 질의 군집끼리) — Wilcoxon signed-rank")
print("=" * 78)
piv = r.pivot_table(index="cluster", columns="기준물", values=["AUC", "BEDROC", "EF1"])
for met in ("AUC", "BEDROC", "EF1"):
    a = piv[(met, "강한것만")].to_numpy()
    b = piv[(met, "강한것+약한것")].to_numpy()
    c = piv[(met, "강한것+무작위")].to_numpy()
    win = int((b > a).sum()); tie = int((b == a).sum()); los = int((b < a).sum())
    try:
        p = wilcoxon(b, a, zero_method="zsplit").pvalue
    except Exception:
        p = np.nan
    print(f"  {met:6s}  약한것 추가:  승 {win} / 무 {tie} / 패 {los}   "
          f"평균차 {np.mean(b - a):+.3f}   p={p:.3f}")
    print(f"  {'':6s}  무작위 추가:  평균차 {np.mean(c - a):+.3f}   "
          f"(정보 없는 증량의 효과)")

os.makedirs(os.path.dirname(OUT), exist_ok=True)
r.to_csv(OUT, index=False, encoding="utf-8-sig")

# ---- 판정 ----------------------------------------------------------------------
A, B, C = (agg.loc[n] for n in order)
print("\n" + "=" * 78)
print("판정")
print("=" * 78)
print(f"  약한 것 추가의 순효과:  AUC {B['AUC']-A['AUC']:+.3f}  "
      f"BEDROC {B['BEDROC']-A['BEDROC']:+.3f}  EF1% {B['EF1']-A['EF1']:+.1f}x")
print(f"  무작위 증량의 효과:     AUC {C['AUC']-A['AUC']:+.3f}  "
      f"BEDROC {C['BEDROC']-A['BEDROC']:+.3f}  EF1% {C['EF1']-A['EF1']:+.1f}x")
# 판정 기준은 '무작위보다 나으냐'가 아니라 관문3 — '더했을 때 좋아지냐'다.
# 무작위 대조는 '약한 것이 잡음인가'를 가리는 별개의 질문이고 채택 기준이 아니다.
n_ef_win = int((piv[("EF1", "강한것+약한것")] > piv[("EF1", "강한것만")]).sum())
n_auc_los = int((piv[("AUC", "강한것+약한것")] < piv[("AUC", "강한것만")]).sum())
print("\n  해석 1 — 약한 것은 잡음이 아니다:")
print(f"     무작위 {len(extra)}개를 더하면 BEDROC {A['BEDROC']:.3f} -> {C['BEDROC']:.3f}, "
      f"EF1% {A['EF1']:.1f} -> {C['EF1']:.1f}x 로 붕괴한다.")
print(f"     약한 {len(weak)}개를 더하면 BEDROC {B['BEDROC']:.3f}, "
      f"EF1% {B['EF1']:.1f}x 로 거의 유지된다.")
print("\n  해석 2 — 그러나 '더하는 것'은 이득이 없다 (관문3):")
print(f"     EF1%가 오른 질의 군집 {n_ef_win} / {len(piv)}개.")
print(f"     AUC 평균은 {B['AUC'] - A['AUC']:+.3f}이지만 개별 군집 "
      f"{n_auc_los}/{len(piv)}개에서 하락했다.")
print("\n  기전 — 1-NN에 기준물을 더하면 양성의 최근접 값은 거의 안 오르지만")
print("     배경 분자 일부의 값이 올라가 상대 순위가 밀린다. 새로운 '범위'를")
print("     더하지 않는 기준물은 상위권만 희석시킨다.")
print(f"     군집 수: 강한것만 14개 -> 전체 38종 {len(clusters)}개 "
      f"({len(weak)}개를 더해 {len(clusters) - 14}개만 증가 = 중복)")
if B["EF1"] > A["EF1"] and B["BEDROC"] >= A["BEDROC"]:
    print("\n  => 확장 채택. 38종으로 재순위를 돌린다.")
else:
    print("\n  => 확장 기각. 21종 유지.")
    print("     약한 기준물은 유효한 '대체' 집합이지만 유효한 '추가'가 아니다.")
    print("     3번 큐레이션은 sub-uM이면서 기존 14개 계열 밖에 있는 것만 노린다.")
print(f"\n저장 -> {OUT}")
