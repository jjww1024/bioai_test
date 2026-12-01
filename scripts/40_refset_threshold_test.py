# -*- coding: utf-8 -*-
"""기준물 세기 기준을 1 uM에서 10 uM로 풀면 이득인가 — 측정으로 답한다.

왜 재는가:
  39번 수집 결과 PubChem·BindingDB가 추가한 기준물은 0종이었다. ChEMBL이
  이미 전부 갖고 있었다. 유일한 증량 경로가 세기 기준 완화다.
      <= 1 uM   21종 (현재, InChIKey 블록 기준)
      <= 10 uM  38종 (+17)

  유사도 검색의 기준물은 '포켓에 들어간다'는 증거면 쓸모가 있으므로 10 uM도
  정보가 있다는 가정이 성립할 수 있다. 하지만 가정이다 — 재야 한다.
  36번에서 '개수를 늘리면 오히려 EF가 깎인다'를 이미 겪었다
  (혼합 86종 EF 18.6x, 그중 무작위 46종 EF 6.7x).

무엇을 재는가:
  (A) 자기 회수 — 각 집합이 자기 보류 양성을 배경 위로 올리나.
      Butina 군집 5겹. 집합 크기가 다르면 비교가 불공정하므로
      38종에서 무작위 21종을 뽑은 크기보정 대조도 같이 잰다.
  (B) 약한 것 -> 강한 것 전이 — 신규 17종(1~10 uM)으로 기존 21종(<=1 uM)을
      회수할 수 있나. 두 집합이 배타적이라 분할이 필요 없다.
      이게 '약한 기준물이 강한 저해제를 가리키나'의 직접 측정이다.
  (C) 계열 독립성 — 기준물 자체를 Butina 군집으로 묶어 실질 계열 수를 센다.
      22종 중 쿠마린 SAR 시리즈가 8개였다. 38종에서 이게 나아지나.

관문 기준 (pipelines/README.md와 동일):
  AUC >= 0.75  AND  EF 1% >= 10x

출력: data/reports/261201_refset_threshold.csv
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

RDLogger.DisableLog("rdApp.*")

EXPANDED = "data/processed/261201_refset_expanded.csv"
SCREEN = "data/screening/261124_screen_full_ranked.csv.gz"
OUT = "data/reports/261201_refset_threshold.csv"
SEED = 42
NFOLD = 5
N_BG = 10_000
CUTOFF = 0.4
GATE_AUC, GATE_EF = 0.75, 10.0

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


def nn_sim(q, ref):
    return np.array([max(DataStructs.BulkTanimotoSimilarity(f, ref)) for f in q])


# ---- 기준물 ---------------------------------------------------------------------
d = pd.read_csv(EXPANDED)
# 한 분자가 여러 유전자에 걸쳐 측정돼 있으면 가장 강한 값을 남긴다.
# (유전자 알파벳 순 첫 행을 남기면 HSD17B1의 약한 값이 HSD17B3의 강한 값을
#  덮어써서 강/약 집합이 뒤바뀐다 — 실제로 21/17이 17/21로 뒤집혔다)
d = d[(d.gene != "HSD17B13") & (d.potent_10uM == 1)]
d = (d.sort_values("value_nM")
       .drop_duplicates("ik_block", keep="first")
       .sort_values("value_nM")
       .reset_index(drop=True))
d["potent_1uM"] = (d.value_nM <= 1000).astype(int)
mols, keep = [], []
for i, s in enumerate(d.canonical_smiles):
    m = Chem.MolFromSmiles(str(s))
    if m is not None:
        mols.append(m); keep.append(i)
d = d.iloc[keep].reset_index(drop=True)
pfps = [simfp(m) for m in mols]
bitfps = [GSIM.GetFingerprint(m) for m in mols]
i_strong = np.where(d.potent_1uM.to_numpy() == 1)[0]
i_weak = np.where(d.potent_1uM.to_numpy() == 0)[0]
i_all = np.arange(len(d))

print("=" * 78)
print("기준물 집합")
print("=" * 78)
print(f"  <= 1 uM  (현재)      {len(i_strong)}종   세기 중앙값 "
      f"{d.value_nM.iloc[i_strong].median():.0f} nM")
print(f"  1 ~ 10 uM (신규)     {len(i_weak)}종   세기 중앙값 "
      f"{d.value_nM.iloc[i_weak].median():.0f} nM")
print(f"  <= 10 uM (합집합)    {len(i_all)}종")
print(f"  유전자 분포: {d.gene.value_counts().to_dict()}")

# ---- 배경 ----------------------------------------------------------------------
scr = pd.read_csv(SCREEN, usecols=["canonical_smiles"], low_memory=False)
pos_can = set(Chem.MolToSmiles(m) for m in mols)
pool = scr[~scr.canonical_smiles.isin(pos_can)]
bg = []
for s in pool.sample(N_BG * 2, random_state=SEED + 7).canonical_smiles:
    if len(bg) >= N_BG:
        break
    m = Chem.MolFromSmiles(str(s))
    if m is not None:
        bg.append(simfp(m))
print(f"  시험 배경 {len(bg):,}개 (36·37번과 같은 시드)")


def butina_folds(idx, nfold=NFOLD, cutoff=CUTOFF):
    fps = [bitfps[i] for i in idx]
    dm = []
    for a in range(1, len(fps)):
        dm.extend(1.0 - s for s in DataStructs.BulkTanimotoSimilarity(fps[a], fps[:a]))
    cl = Butina.ClusterData(dm, len(fps), cutoff, isDistData=True)
    assign = [[] for _ in range(nfold)]
    for c in sorted(cl, key=len, reverse=True):
        assign.sort(key=len)
        assign[0].extend(c)
    out = []
    for f in range(nfold):
        te = set(assign[f])
        out.append(([idx[i] for i in range(len(idx)) if i not in te],
                    [idx[i] for i in assign[f]]))
    return out, len(cl), [len(a) for a in assign]


def self_rec(idx, label):
    folds, ncl, sizes = butina_folds(list(np.asarray(idx)))
    rows = []
    for k, (tr, te) in enumerate(folds, 1):
        if not te or not tr:
            continue
        ref = [pfps[i] for i in tr]
        s = np.r_[nn_sim([pfps[i] for i in te], ref), nn_sim(bg, ref)]
        y = np.r_[np.ones(len(te), int), np.zeros(len(bg), int)]
        rows.append(dict(AUC=roc_auc_score(y, s), BEDROC=bedroc(y, s), EF1=ef(y, s)))
    r = pd.DataFrame(rows)
    ok = (r.AUC.mean() >= GATE_AUC) and (r.EF1.mean() >= GATE_EF)
    print(f"  [{label:24s}] n={len(idx):2d} 군집 {ncl:2d}개 {str(sizes):18s} "
          f"AUC {r.AUC.mean():.3f}±{r.AUC.std():.3f}  BEDROC {r.BEDROC.mean():.3f}  "
          f"EF1% {r.EF1.mean():5.1f}x  {'통과' if ok else '탈락'}")
    return dict(시험="자기회수", 집합=label, n_ref=len(idx), n_clusters=ncl,
                AUC=r.AUC.mean(), AUC_sd=r.AUC.std(), BEDROC=r.BEDROC.mean(),
                EF1=r.EF1.mean(), 관문통과=bool(ok))


# ---- (A) 자기 회수 ---------------------------------------------------------------
print("\n" + "=" * 78)
print("(A) 자기 회수 — Butina 군집 5겹, 배경 10,000개")
print("=" * 78)
rows = [self_rec(i_strong, f"<=1uM {len(i_strong)}종 (현재)"),
        self_rec(i_all, f"<=10uM {len(i_all)}종 (확장)"),
        self_rec(i_weak, f"1~10uM {len(i_weak)}종 (약한 것만)")]
rng = np.random.default_rng(SEED)
ctl = rng.choice(i_all, size=len(i_strong), replace=False)
rows.append(self_rec(ctl, f"크기보정 대조 (무작위 {len(i_strong)})"))

# ---- (B) 약한 것 -> 강한 것 전이 ------------------------------------------------------
print("\n" + "=" * 78)
print("(B) 약한 기준물이 강한 저해제를 가리키나 — 배타적 집합, 분할 불필요")
print("=" * 78)
for rn, ri, qn, qi in [(f"1~10uM {len(i_weak)}종", i_weak, f"<=1uM 양성 {len(i_strong)}종", i_strong),
                       (f"<=1uM {len(i_strong)}종", i_strong, f"1~10uM 양성 {len(i_weak)}종", i_weak)]:
    ref = [pfps[i] for i in ri]
    s = np.r_[nn_sim([pfps[i] for i in qi], ref), nn_sim(bg, ref)]
    y = np.r_[np.ones(len(qi), int), np.zeros(len(bg), int)]
    a, b2, e = roc_auc_score(y, s), bedroc(y, s), ef(y, s)
    ok = (a >= GATE_AUC) and (e >= GATE_EF)
    print(f"  {rn:14s} -> {qn:18s} AUC {a:.3f}  BEDROC {b2:.3f}  "
          f"EF1% {e:5.1f}x  {'통과' if ok else '탈락'}")
    rows.append(dict(시험="전이", 집합=f"{rn} -> {qn}", n_ref=len(ri),
                     n_clusters=np.nan, AUC=a, AUC_sd=np.nan, BEDROC=b2,
                     EF1=e, 관문통과=bool(ok)))

# ---- (C) 계열 독립성 --------------------------------------------------------------
print("\n" + "=" * 78)
print("(C) 계열 독립성 — 기준물 자체를 Butina 군집으로 묶으면 몇 계열인가")
print("=" * 78)
for label, idx in [(f"<=1uM {len(i_strong)}종", i_strong), (f"<=10uM {len(i_all)}종", i_all)]:
    fps = [bitfps[i] for i in idx]
    dm = []
    for a in range(1, len(fps)):
        dm.extend(1.0 - s for s in DataStructs.BulkTanimotoSimilarity(fps[a], fps[:a]))
    cl = Butina.ClusterData(dm, len(fps), CUTOFF, isDistData=True)
    sizes = sorted((len(c) for c in cl), reverse=True)
    singles = sum(1 for c in cl if len(c) == 1)
    print(f"  {label:14s} 계열 {len(cl):2d}개  최대 계열 {sizes[0]}종  "
          f"단독 {singles}개  크기분포 {sizes}")
    print(f"  {'':14s} 분자당 계열 {len(cl)/len(idx):.2f}  "
          f"(1.0이면 전부 독립)")

os.makedirs(os.path.dirname(OUT), exist_ok=True)
pd.DataFrame(rows).to_csv(OUT, index=False, encoding="utf-8-sig")

# ---- 판정 ----------------------------------------------------------------------
r21 = next(r for r in rows if r["집합"].startswith("<=1uM 21"))
r38 = next(r for r in rows if r["집합"].startswith("<=10uM 38"))
print("\n" + "=" * 78)
print("판정")
print("=" * 78)
print(f"  <=1uM  21종  AUC {r21['AUC']:.3f}  BEDROC {r21['BEDROC']:.3f}  "
      f"EF1% {r21['EF1']:5.1f}x")
print(f"  <=10uM 38종  AUC {r38['AUC']:.3f}  BEDROC {r38['BEDROC']:.3f}  "
      f"EF1% {r38['EF1']:5.1f}x")
print(f"  차이         AUC {r38['AUC']-r21['AUC']:+.3f}  "
      f"BEDROC {r38['BEDROC']-r21['BEDROC']:+.3f}  "
      f"EF1% {r38['EF1']-r21['EF1']:+.1f}x")
if r38["EF1"] >= r21["EF1"] and r38["AUC"] >= GATE_AUC:
    print("\n  -> 확장 채택. 38종으로 재순위를 돌린다.")
else:
    print("\n  -> 확장 기각. 21종을 유지하고, 3번 큐레이션은 sub-uM만 노린다.")
print(f"\n저장 -> {OUT}")
