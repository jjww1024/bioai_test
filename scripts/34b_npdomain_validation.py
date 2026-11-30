# -*- coding: utf-8 -*-
"""34번 nnPU 모델의 후향 검증 — 편향이 줄었다고 좋은 모델은 아니다.

34번에서 확인한 것은 두 가지뿐이다.
  - 영역 교란이 사라졌다 (영역 AUC 1.0000 -> 0.9185)
  - 상위 200의 할로겐 편향이 줄었다 (72.0% -> 19.5%)

둘 다 '덜 틀렸다'는 증거지 '맞다'는 증거가 아니다. 모델이 실제로 활성
천연물을 배경 위로 올리는지는 아직 재지 않았다. 여기서 잰다.

설계 — 양성 교차검증 기반 후향 가상 스크리닝:
  86개 양성을 5겹으로 나눈다.
  각 겹마다 4/5 양성 + 미분류로 nnPU를 학습하고,
  남긴 1/5 양성 + 라이브러리 배경 10,000개를 채점한다.
  남긴 양성은 학습에 한 번도 안 쓰였으므로 외부 시험이다.

대조군 셋을 같이 잰다 — 이게 없으면 숫자의 의미를 모른다.
  (가) 기존 합성물 모델      29번 모델이 같은 분자들을 어떻게 세우는가
  (나) 최근접 유사도         학습 없이 양성과의 Tanimoto 최대값으로만 줄 세우기
  (다) 무작위                기준선 (AUC 0.5)

(나)가 중요하다. nnPU가 단순 유사도 검색보다 나은 게 없다면 모델을 쓸 이유가 없다.

출력:
  data/reports/261124_npdomain_validation.csv
  data/reports/261124_npdomain_validation.png
"""
import sys
try:
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
except Exception:
    pass

import os
import pickle
sys.path.insert(0, "scripts")
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator as rfg
from rdkit.ML.Scoring import Scoring
from sklearn.model_selection import KFold
from sklearn.metrics import roc_auc_score
from nnpu import fit_nnpu, predict_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RDLogger.DisableLog("rdApp.*")

PROXY = "data/processed/261124_proxy_targets.csv"
SCREEN = "data/screening/261124_screen_full_ranked.csv.gz"
OLD_MODEL = "data/models/261124_screen_model_ef.pkl"
OUTDIR = "data/reports"
SEED = 42
NB = 1024
NFOLD = 5
N_U_TRAIN = 20_000
N_BG_TEST = 10_000
PI_P = 0.005
ALPHA = 20.0

inv = rfg.GetMorganFeatureAtomInvGen()
GE = rfg.GetMorganGenerator(radius=2, fpSize=NB)
GF = rfg.GetMorganGenerator(radius=2, fpSize=NB, atomInvariantsGenerator=inv)
GSIM = rfg.GetMorganGenerator(radius=2, fpSize=2048)


def feats(mols):
    e = np.vstack([GE.GetFingerprintAsNumPy(m) for m in mols])
    f = np.vstack([GF.GetFingerprintAsNumPy(m) for m in mols])
    return np.hstack([e, f]).astype(np.float32)


def parse(smis):
    return [m for m in (Chem.MolFromSmiles(str(s)) for s in smis) if m is not None]


def bedroc(y, s, alpha=ALPHA):
    o = np.argsort(-np.asarray(s))
    return Scoring.CalcBEDROC([[int(v)] for v in np.asarray(y)[o]], 0, alpha)


def ef(y, s, frac=0.01):
    y = np.asarray(y)
    k = max(int(round(len(y) * frac)), 1)
    o = np.argsort(-np.asarray(s))[:k]
    return y[o].mean() / y.mean()


# ---- 데이터 ---------------------------------------------------------------------
px = pd.read_csv(PROXY)
pos = px[(px.is_np) & (px.label == 1)].drop_duplicates("canonical_smiles")
pmols = parse(pos.canonical_smiles)
pos_can = set(Chem.MolToSmiles(m) for m in pmols)
print(f"패밀리 천연물 양성 {len(pmols)}개")

scr = pd.read_csv(SCREEN, usecols=["canonical_smiles", "active_prob"], low_memory=False)
pool = scr[~scr.canonical_smiles.isin(pos_can)]
u_train = parse(pool.sample(N_U_TRAIN, random_state=SEED).canonical_smiles)
bg_df = pool.sample(N_BG_TEST, random_state=SEED + 7)
bg_mols = parse(bg_df.canonical_smiles)
bg_oldscore = bg_df["active_prob"].to_numpy()[:len(bg_mols)]
print(f"미분류 학습 {len(u_train):,} | 시험 배경 {len(bg_mols):,}")

Xu = feats(u_train)
Xbg = feats(bg_mols)
bg_fps = [GSIM.GetFingerprint(m) for m in bg_mols]

# 기존 합성물 모델로 양성 점수
with open(OLD_MODEL, "rb") as f:
    OLD = pickle.load(f)["model"]
pos_oldscore = OLD.predict_proba(feats(pmols))[:, 1]

# ---- 교차검증 --------------------------------------------------------------------
print("\n" + "=" * 78)
print("양성 5겹 교차검증 — 남긴 양성 대 배경 10,000개")
print("=" * 78)
def butina_folds(mols, nfold, cutoff=0.4):
    """양성을 Butina 군집으로 묶어 겹을 나눈다.

    무작위 분할이면 같은 계열 유사체가 학습 쪽과 시험 쪽에 쪼개져 들어간다.
    최근접 유사도 방식은 그 누수에서 가장 크게 이득을 보므로, 군집 분할로
    다시 재지 않으면 유사도의 우위가 진짜인지 알 수 없다.
    """
    fps = [GSIM.GetFingerprint(m) for m in mols]
    d = []
    for i in range(1, len(fps)):
        d.extend(1.0 - s for s in DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i]))
    from rdkit.ML.Cluster import Butina
    cl = Butina.ClusterData(d, len(fps), cutoff, isDistData=True)
    # 군집을 크기 순으로 겹에 번갈아 배분(겹 크기 균형)
    order = sorted(cl, key=len, reverse=True)
    assign = [[] for _ in range(nfold)]
    for c in order:
        assign.sort(key=len)
        assign[0].extend(c)
    print(f"  양성 Butina 군집 {len(cl)}개 → 겹 크기 {[len(a) for a in assign]}")
    for f in range(nfold):
        te = np.array(sorted(assign[f]))
        tr = np.array([i for i in range(len(mols)) if i not in set(te)])
        yield tr, te


rows = []
SPLITS = {"무작위": list(KFold(NFOLD, shuffle=True, random_state=SEED).split(pmols)),
          "군집(Butina)": list(butina_folds(pmols, NFOLD))}

for split_name, folds in SPLITS.items():
  print(f"\n--- {split_name} 분할 ---")
  for k, (tr, te) in enumerate(folds, 1):
      ptr = [pmols[i] for i in tr]
      pte = [pmols[i] for i in te]
      Xptr, Xpte = feats(ptr), feats(pte)

      y = np.r_[np.ones(len(pte), int), np.zeros(len(bg_mols), int)]

      # (1) nnPU
      mdl = fit_nnpu(Xptr, Xu, pi_p=PI_P, epochs=30, batch=512, lr=3e-4,
                     beta=0.0, gamma=1.0, seed=SEED + k, verbose=False)
      s_nnpu = np.r_[predict_score(mdl, Xpte), predict_score(mdl, Xbg)]

      # (2) 기존 합성물 모델
      s_old = np.r_[pos_oldscore[te], bg_oldscore]

      # (3) 최근접 유사도 (학습 양성과의 Tanimoto 최대값)
      tr_fps = [GSIM.GetFingerprint(m) for m in ptr]
      s_sim = np.r_[
          [max(DataStructs.BulkTanimotoSimilarity(GSIM.GetFingerprint(m), tr_fps)) for m in pte],
          [max(DataStructs.BulkTanimotoSimilarity(f, tr_fps)) for f in bg_fps]]

      for nm, s in [("nnPU (천연물영역)", s_nnpu), ("기존 합성물 모델", s_old),
                    ("최근접 유사도", s_sim)]:
          rows.append({"분할": split_name, "fold": k, "방법": nm, "AUC": roc_auc_score(y, s),
                       "BEDROC": bedroc(y, s), "EF1": ef(y, s), "n_pos": len(pte)})
      print(f"  fold {k}: nnPU {roc_auc_score(y, s_nnpu):.3f} | "
            f"기존 {roc_auc_score(y, s_old):.3f} | 유사도 {roc_auc_score(y, s_sim):.3f}")

res = pd.DataFrame(rows)
agg = res.groupby(["분할", "방법"]).agg(
    AUC평균=("AUC", "mean"), AUC표준편차=("AUC", "std"),
    BEDROC평균=("BEDROC", "mean"), EF1평균=("EF1", "mean"))

print("\n" + "=" * 78)
print("5겹 평균 (양성 86개를 나눠 검증, 배경 10,000개)")
print("=" * 78)
for nm, r in agg.iterrows():
    print(f"  {str(nm):40s} AUC {r['AUC평균']:.3f}±{r['AUC표준편차']:.3f}   "
          f"BEDROC {r['BEDROC평균']:.3f}   EF1% {r['EF1평균']:6.1f}x")

os.makedirs(OUTDIR, exist_ok=True)
res.to_csv(f"{OUTDIR}/261124_npdomain_validation_raw.csv", index=False, encoding="utf-8-sig")
agg.to_csv(f"{OUTDIR}/261124_npdomain_validation.csv", encoding="utf-8-sig")

# ---- 그림 -----------------------------------------------------------------------
plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, axes = plt.subplots(1, 3, figsize=(14, 4.5))
agg_plot = agg.loc["군집(Butina)"]
names = list(agg_plot.index)
x = np.arange(len(names))
cols = ["#2f5d50", "#c75d4d", "#9fb6cd"]
for ax, (col, sd, title, lo) in zip(axes, [
        ("AUC평균", "AUC표준편차", "ROC-AUC", 0.0),
        ("BEDROC평균", None, "BEDROC (α=20)", 0.0),
        ("EF1평균", None, "EF 1% (배수)", 0.0)]):
    err = agg_plot[sd] if sd else None
    ax.bar(x, agg_plot[col], 0.6, yerr=err, capsize=4, color=cols)
    if col != "EF1평균":
        ax.axhline(0.5 if col == "AUC평균" else 0, ls="--", lw=1, color="#555")
    else:
        ax.axhline(1.0, ls="--", lw=1, color="#555")
    ax.set_xticks(x); ax.set_xticklabels(names, rotation=15, ha="right", fontsize=8.5)
    ax.set_title(title, fontsize=11); ax.grid(axis="y", alpha=0.25)
fig.suptitle("패밀리 천연물 활성체를 라이브러리 배경 위로 올리는가 (양성 86개, 군집 분할 5겹)",
             fontsize=12)
fig.tight_layout()
fig.savefig(f"{OUTDIR}/261124_npdomain_validation.png", dpi=150)
print(f"\n저장 → {OUTDIR}/261124_npdomain_validation.csv / .png")
