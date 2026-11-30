# -*- coding: utf-8 -*-
"""36번 목록의 세 결함을 진단하고 고친다.

36번 결과에서 드러난 것:
  (1) 상위 100개의 고유 골격이 32개뿐 — COCONUT 변형 엔트리(.1/.2/.3)와
      DB 간 중복(같은 분자가 FooDB·NPASS·COCONUT에 각각)이 줄을 차지한다.
  (2) 상위 100의 94%가 HSD11B1 기준물, 그중 94개를 기준물 3개(글리시리진,
      우르솔산류, 글리시레틴산)가 끌어당겼다. HSD11B1은 SDR이지만 코르티솔
      대사 효소이고, HSD17B13의 직계는 HSD17B1/2/3이다.
  (3) 33번 농축 클래스가 전 구간에서 0% — 그 클래스 목록은 할로겐 편향이 있던
      구 합성물 모델의 순위로 계산한 것이므로 이 목록과 무관하다.

여기서 하는 것:
  (A) 하위 집합 검증 — 기준물을 더 좁히는 게 날카로워지는 건지 데이터를 버리는
      건지 숫자로 정한다. 36번과 같은 Butina 군집 5겹 + 배경 10,000개.
          17bHSD만 (HSD17B1/2/3 = 22)   <- HSD17B13의 직계
          HSD11B1만 (24)
          SDR 전체 (46)                  <- 36번이 쓴 것
      + 초과 간 전이와 같은 형식의 직접 시험:
          HSD11B1 24개 -> 17bHSD 양성 22개 회수
          17bHSD 22개 -> HSD11B1 양성 24개 회수
  (B) 구조 중복 제거 — InChIKey 첫 블록으로 묶고 대표 하나만 남긴다.
      몇 개 엔트리가 한 분자로 합쳐졌는지 n_db_entries 열에 기록한다.
  (C) 기준물당 상한 — 한 기준물이 목록을 점령하지 못하게 상위 N개 안에서
      기준물당 최대 3개로 제한한 '다양성' 시각을 따로 만든다.

출력:
  data/reports/261130_subfamily_transfer.csv
  data/screening/261130_sdr_candidates_dedup.csv
  data/screening/261130_sdr_top100_dedup.xlsx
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

PROXY = "data/processed/261124_proxy_targets.csv"
SCREEN = "data/screening/261124_screen_full_ranked.csv.gz"
SDRLIST = "data/screening/261130_sdr_candidates.csv"
OUTDIR = "data/screening"
REPDIR = "data/reports"
SEED = 42
NFOLD = 5
N_BG = 10_000
ALPHA = 20.0
PER_REF_CAP = 3

SDR_GENES = {"HSD11B1", "HSD17B1", "HSD17B2", "HSD17B3"}
HSD17B_GENES = {"HSD17B1", "HSD17B2", "HSD17B3"}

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


def ik_block(m):
    try:
        return Chem.MolToInchiKey(m).split("-")[0]
    except Exception:
        return None


# ---- 양성 ----------------------------------------------------------------------
px = pd.read_csv(PROXY)
pos = px[(px.is_np) & (px.label == 1)].drop_duplicates("canonical_smiles").reset_index(drop=True)
pmols, pgene = [], []
for s, g in zip(pos.canonical_smiles, pos.gene):
    m = Chem.MolFromSmiles(str(s))
    if m is not None:
        pmols.append(m); pgene.append(g)
pgene = np.array(pgene)
pfps = [simfp(m) for m in pmols]
bitfps = [GSIM.GetFingerprint(m) for m in pmols]

i_17b = np.where(np.isin(pgene, list(HSD17B_GENES)))[0]
i_11b = np.where(pgene == "HSD11B1")[0]
i_sdr = np.where(np.isin(pgene, list(SDR_GENES)))[0]

print("=" * 78)
print("SDR 46개 안의 하위 집합")
print("=" * 78)
print(f"  17bHSD (HSD17B1/2/3) {len(i_17b)}개  <- HSD17B13의 직계")
print(f"  HSD11B1              {len(i_11b)}개")
print(f"  SDR 전체             {len(i_sdr)}개  (36번이 쓴 집합)")

scr_all = pd.read_csv(SCREEN, usecols=["canonical_smiles"], low_memory=False)
pos_can = set(Chem.MolToSmiles(m) for m in pmols)
pool = scr_all[~scr_all.canonical_smiles.isin(pos_can)]
bg_mols = [m for m in (Chem.MolFromSmiles(str(s))
                       for s in pool.sample(N_BG, random_state=SEED + 7).canonical_smiles)
           if m is not None]
bg_fps = [simfp(m) for m in bg_mols]
print(f"  시험 배경 {len(bg_fps):,}개 (36번과 동일 시드)")


def nn_sim(q, ref):
    return np.array([max(DataStructs.BulkTanimotoSimilarity(f, ref)) for f in q])


def butina_folds(idx, nfold, cutoff=0.4):
    fps = [bitfps[i] for i in idx]
    d = []
    for a in range(1, len(fps)):
        d.extend(1.0 - s for s in DataStructs.BulkTanimotoSimilarity(fps[a], fps[:a]))
    cl = Butina.ClusterData(d, len(fps), cutoff, isDistData=True)
    assign = [[] for _ in range(nfold)]
    for c in sorted(cl, key=len, reverse=True):
        assign.sort(key=len)
        assign[0].extend(c)
    print(f"    Butina 군집 {len(cl)}개 -> 겹 크기 {[len(a) for a in assign]}")
    out = []
    for f in range(nfold):
        te = set(assign[f])
        out.append(([idx[i] for i in range(len(idx)) if i not in te],
                    [idx[i] for i in assign[f]]))
    return out


# ---- (A) 하위 집합 검증 ----------------------------------------------------------
print("\n" + "=" * 78)
print("(A) 계열 내 회수 — 기준물을 더 좁히면 날카로워지나, 데이터를 버리나")
print("=" * 78)
rows = []
for name, idx in [("17bHSD 22개", i_17b), ("HSD11B1 24개", i_11b), ("SDR 46개", i_sdr)]:
    print(f"  [{name}]")
    for k, (tr, te) in enumerate(butina_folds(list(idx), NFOLD), 1):
        if not te or not tr:
            continue
        ref = [pfps[i] for i in tr]
        s = np.r_[nn_sim([pfps[i] for i in te], ref), nn_sim(bg_fps, ref)]
        y = np.r_[np.ones(len(te), int), np.zeros(len(bg_fps), int)]
        rows.append({"시험": "계열 내 회수", "기준물집합": name, "fold": k, "n_pos": len(te),
                     "AUC": roc_auc_score(y, s), "BEDROC": bedroc(y, s), "EF1": ef(y, s)})
    sub = [r for r in rows if r["기준물집합"] == name and r["시험"] == "계열 내 회수"]
    print(f"    AUC {np.mean([r['AUC'] for r in sub]):.3f}"
          f"+-{np.std([r['AUC'] for r in sub]):.3f}   "
          f"BEDROC {np.mean([r['BEDROC'] for r in sub]):.3f}   "
          f"EF1% {np.mean([r['EF1'] for r in sub]):5.1f}x")

print("\n" + "=" * 78)
print("(B) 하위 집합 간 전이 — 배타적이라 분할 불필요, 전부 외부 시험")
print("=" * 78)
for rn, ri, qn, qi in [("HSD11B1 24개", i_11b, "17bHSD 양성 22개", i_17b),
                       ("17bHSD 22개", i_17b, "HSD11B1 양성 24개", i_11b)]:
    ref = [pfps[i] for i in ri]
    s = np.r_[nn_sim([pfps[i] for i in qi], ref), nn_sim(bg_fps, ref)]
    y = np.r_[np.ones(len(qi), int), np.zeros(len(bg_fps), int)]
    r = {"시험": "하위집합 간 전이", "기준물집합": f"{rn} -> {qn}", "fold": 0,
         "n_pos": len(qi), "AUC": roc_auc_score(y, s), "BEDROC": bedroc(y, s),
         "EF1": ef(y, s)}
    rows.append(r)
    print(f"  {rn} 기준 -> {qn} 회수:  AUC {r['AUC']:.3f}   "
          f"BEDROC {r['BEDROC']:.3f}   EF1% {r['EF1']:5.1f}x")

os.makedirs(REPDIR, exist_ok=True)
pd.DataFrame(rows).to_csv(f"{REPDIR}/261130_subfamily_transfer.csv", index=False,
                          encoding="utf-8-sig")

# ---- (B) 구조 중복 제거 + (C) 기준물당 상한 ------------------------------------------
print("\n" + "=" * 78)
print("구조 중복 제거 (InChIKey 첫 블록)")
print("=" * 78)
d = pd.read_csv(SDRLIST)
d["ik_block"] = [ik_block(Chem.MolFromSmiles(str(s))) if Chem.MolFromSmiles(str(s))
                 else None for s in d.canonical_smiles]
d = d.sort_values("sdr_rank").reset_index(drop=True)
grp = d.groupby("ik_block", dropna=False)
cnt = grp["id"].transform("size")
d["n_db_entries"] = cnt
# 같은 골격 안에서는 DB 출처를 모아 한 줄로
srcmap = grp["id"].apply(lambda s: " | ".join(s.astype(str).head(6)))
ded = d.drop_duplicates("ik_block", keep="first").copy()
ded["dup_ids"] = ded.ik_block.map(srcmap)
ded["dedup_rank"] = np.arange(1, len(ded) + 1)
print(f"  3,000개 -> 고유 골격 {len(ded):,}개 (중복 {3000 - len(ded):,}개 접힘)")
print(f"  한 골격에 엔트리 최다: {int(ded.n_db_entries.max())}개")

# 기준물당 상한 N개
keep, seen = [], {}
for _, r in ded.iterrows():
    k = r["nearest_sdr_active"]
    if seen.get(k, 0) >= PER_REF_CAP:
        continue
    seen[k] = seen.get(k, 0) + 1
    keep.append(r)
div = pd.DataFrame(keep).reset_index(drop=True)
div["diverse_rank"] = np.arange(1, len(div) + 1)
print(f"  기준물당 최대 {PER_REF_CAP}개 제한 -> {len(div):,}개")

print("\n  중복 제거 후 상위 100 기준 타깃 분포:")
print(ded.head(100).nearest_sdr_target.value_counts().to_string())
print("\n  다양성 목록 상위 100 기준 타깃 분포:")
print(div.head(100).nearest_sdr_target.value_counts().to_string())
print(f"\n  다양성 목록 상위 100 서로 다른 기준물 {div.head(100).nearest_sdr_active.nunique()}개")

cols = ["dedup_rank", "sdr_rank", "source", "id", "name", "sim_sdr",
        "nearest_sdr_target", "sim_akr", "n_db_entries", "dup_ids",
        "np_classifier_pathway", "np_classifier_class", "np_score", "has_halogen",
        "mw", "old_model_rank", "canonical_smiles", "nearest_sdr_active"]
ded[cols].to_csv(f"{OUTDIR}/261130_sdr_candidates_dedup.csv", index=False,
                 encoding="utf-8-sig")
with pd.ExcelWriter(f"{OUTDIR}/261130_sdr_top100_dedup.xlsx", engine="openpyxl") as w:
    ded[cols].head(100).to_excel(w, sheet_name="top100_중복제거", index=False)
    div[["diverse_rank"] + cols].head(100).to_excel(
        w, sheet_name="다양성(기준물당3개)", index=False)
    for g in ["HSD17B1", "HSD17B2", "HSD17B3"]:
        sub = ded[ded.nearest_sdr_target == g]
        if len(sub):
            sub[cols].head(50).to_excel(w, sheet_name=f"{g}_기준", index=False)

print(f"\n저장 -> {OUTDIR}/261130_sdr_candidates_dedup.csv")
print(f"저장 -> {OUTDIR}/261130_sdr_top100_dedup.xlsx")
print(f"저장 -> {REPDIR}/261130_subfamily_transfer.csv")
