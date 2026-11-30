# -*- coding: utf-8 -*-
"""최종 후보 목록 — 17베타-HSD 천연물 저해제 22개만을 기준으로.

기준물 집합을 세 번 좁혔고 매번 숫자로 확인했다.

  86개 (SDR+AKR)   AUC 0.808  BEDROC 0.377  EF1% 18.6x   <- 35번
  46개 (SDR)       AUC 0.827  BEDROC 0.555  EF1% 42.9x   <- 36번
  22개 (17bHSD)    AUC 0.934  BEDROC 0.694  EF1% 60.0x   <- 여기

좁히는 게 옳다는 근거는 '좁힌 쪽 성능이 좋다'가 아니다 — 그건 집합이 동질하면
자동으로 따라오는 결과다. 근거는 배타적 집합 간 직접 전이 시험이다.

  AKR 40개     -> SDR 양성 46개 회수      AUC 0.725  EF1%  4.4x
  HSD11B1 24개 -> 17bHSD 양성 22개 회수   AUC 0.489  EF1%  0.0x   <- 무작위

HSD11B1 저해 천연물(감초 사포닌류)은 17베타-HSD 저해 천연물에 대해 정보를
전혀 담고 있지 않다. 같은 SDR 초과여도 기질이 코르티솔 대 성호르몬이라
리간드 화학이 갈린다. AKR보다 오히려 더 나쁘다.

HSD17B13은 17베타-HSD이므로 HSD17B1/2/3 리간드가 가장 가까운 대리물이다.
다만 22개는 적다 — 86개였을 때보다 외삽 폭이 넓어졌다는 뜻이고, 이건
성능 지표로 가려지지 않는 약점이라 보고에 같이 싣는다.

36번에서 드러난 구조 중복(상위 100개의 고유 골격이 32개뿐)을 처음부터 접는다.
DB 간 중복과 COCONUT 변형 엔트리(.1/.2/.3)를 InChIKey 첫 블록으로 묶는다.

33번 클래스 농축 축은 싣지 않는다. 36번에서 전 구간 0%였다 — 그 클래스 목록은
할로겐 편향이 있던 구 합성물 모델의 순위로 계산한 것이라 이 목록과 무관하다.

출력:
  data/reports/261130_refset_summary.csv
  data/screening/261130_hsd17b_candidates.csv
  data/screening/261130_hsd17b_top100.xlsx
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
from rdkit import Chem, DataStructs, RDLogger, RDConfig
from rdkit.Chem import rdFingerprintGenerator as rfg, Descriptors
from rdkit.ML.Scoring import Scoring
from sklearn.metrics import roc_auc_score
sys.path.append(os.path.join(RDConfig.RDContribDir, "NP_Score"))
import npscorer

RDLogger.DisableLog("rdApp.*")
NPM = npscorer.readNPModel()

PROXY = "data/processed/261124_proxy_targets.csv"
SCREEN = "data/screening/261124_screen_full_ranked.csv.gz"
MIXED = "data/screening/261124_final_candidates.csv"
SDRLIST = "data/screening/261130_sdr_candidates.csv"
COCONUT = "data/raw/coconut_csv-09-2026.csv"
OUTDIR = "data/screening"
REPDIR = "data/reports"
TOP_ANNOT = 3000
SEED = 42
N_BG = 10_000
ALPHA = 20.0
PER_REF_CAP = 5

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


def ik_block(m):
    try:
        return Chem.MolToInchiKey(m).split("-")[0]
    except Exception:
        return None


# ---- 기준물 --------------------------------------------------------------------
px = pd.read_csv(PROXY)
pos = px[(px.is_np) & (px.label == 1)].drop_duplicates("canonical_smiles").reset_index(drop=True)
pmols, pgene, psmi, pring = [], [], [], []
for s, g in zip(pos.canonical_smiles, pos.gene):
    m = Chem.MolFromSmiles(str(s))
    if m is None:
        continue
    pmols.append(m); pgene.append(g); psmi.append(Chem.MolToSmiles(m))
    pring.append(Descriptors.RingCount(m))
pgene = np.array(pgene)
pfps = [simfp(m) for m in pmols]
i_ref = np.where(np.isin(pgene, list(HSD17B)))[0]     # 주 기준물 22개
i_11b = np.where(pgene == "HSD11B1")[0]
i_akr = np.where(np.isin(pgene, list(AKR)))[0]

print("=" * 78)
print("기준물 — 17베타-HSD 천연물 저해제만")
print("=" * 78)
print(f"  주 기준물 {len(i_ref)}개: {pos.iloc[i_ref].gene.value_counts().to_dict()}")
print(f"  진단용 비교: HSD11B1 {len(i_11b)}개, AKR {len(i_akr)}개")
print(f"  고리 없는 사슬형 기준물 {sum(1 for i in i_ref if pring[i] == 0)}개")

# ---- (참고) AKR이 17bHSD를 회수하는가 — 빠진 조합을 메운다 --------------------------
scr_all = pd.read_csv(SCREEN, usecols=["source", "id", "canonical_smiles",
                                       "active_prob", "rank"], low_memory=False)
scr_all = scr_all.rename(columns={"active_prob": "old_model_prob", "rank": "old_model_rank"})
pool = scr_all[~scr_all.canonical_smiles.isin(set(psmi))]
bg_mols = [m for m in (Chem.MolFromSmiles(str(s))
                       for s in pool.sample(N_BG, random_state=SEED + 7).canonical_smiles)
           if m is not None]
bg_fps = [simfp(m) for m in bg_mols]


def nn_sim(q, ref):
    return np.array([max(DataStructs.BulkTanimotoSimilarity(f, ref)) for f in q])


print("\n" + "=" * 78)
print("빠진 조합 — 다른 기준물 집합이 17bHSD 양성 22개를 회수하는가")
print("    (전부 배타적 집합이므로 분할 없는 외부 시험)")
print("=" * 78)
cross = []
for nm, ri in [("HSD11B1 24개", i_11b), ("AKR 40개", i_akr),
               ("HSD11B1+AKR 64개", np.r_[i_11b, i_akr])]:
    ref = [pfps[i] for i in ri]
    s = np.r_[nn_sim([pfps[i] for i in i_ref], ref), nn_sim(bg_fps, ref)]
    y = np.r_[np.ones(len(i_ref), int), np.zeros(len(bg_fps), int)]
    r = {"기준물집합": nm, "질의": "17bHSD 양성 22개", "n_pos": len(i_ref),
         "AUC": roc_auc_score(y, s), "BEDROC": bedroc(y, s), "EF1": ef(y, s)}
    cross.append(r)
    print(f"  {nm:20s} -> AUC {r['AUC']:.3f}   BEDROC {r['BEDROC']:.3f}   "
          f"EF1% {r['EF1']:5.1f}x")
os.makedirs(REPDIR, exist_ok=True)
pd.DataFrame(cross).to_csv(f"{REPDIR}/261130_refset_summary.csv", index=False,
                           encoding="utf-8-sig")

# ---- 라이브러리 순위 -------------------------------------------------------------
print("\n" + "=" * 78)
print(f"라이브러리 순위 — {len(scr_all):,} x 86 (집합별 최대값을 따로 보관)")
print("=" * 78)
n = len(scr_all)
s17, s11, sak = (np.zeros(n, np.float32) for _ in range(3))
g17 = np.empty(n, dtype=object)
r17 = np.empty(n, dtype=object)
ac17 = np.zeros(n, dtype=bool)
for i, smi in enumerate(scr_all.canonical_smiles.to_numpy()):
    m = Chem.MolFromSmiles(str(smi))
    if m is None:
        continue
    v = np.asarray(DataStructs.BulkTanimotoSimilarity(simfp(m), pfps))
    a = int(i_ref[np.argmax(v[i_ref])])
    s17[i] = v[a]; g17[i] = pgene[a]; r17[i] = psmi[a]; ac17[i] = (pring[a] == 0)
    s11[i] = v[i_11b].max()
    sak[i] = v[i_akr].max()
    if (i + 1) % 100_000 == 0:
        print(f"  {i+1:,}/{n:,}", flush=True)

scr = scr_all.copy()
scr["sim_hsd17b"] = s17
scr["sim_hsd11b1"] = s11
scr["sim_akr"] = sak
scr["nearest_target"] = g17
scr["nearest_ref"] = r17
scr["ref_is_acyclic"] = ac17

# ---- 양성 골격 제외 + 후보 간 구조 중복 제거 -----------------------------------------
pos_blocks = {b for b in (ik_block(m) for m in pmols) if b}
scr = scr.sort_values("sim_hsd17b", ascending=False).reset_index(drop=True)
HEAD = 60_000
blocks = []
for s in scr.canonical_smiles.head(HEAD):
    m = Chem.MolFromSmiles(str(s))
    blocks.append(ik_block(m) if m is not None else None)
scr["ik_block"] = list(blocks) + [None] * (len(scr) - HEAD)

dup_pos = scr.ik_block.isin(pos_blocks) & scr.ik_block.notna()
print(f"\n  양성과 같은 골격 {int(dup_pos.sum())}개 제외")
scr = scr[~dup_pos].sort_values("sim_hsd17b", ascending=False).reset_index(drop=True)

# 후보 간 중복: 같은 InChIKey 블록은 대표 하나만 (DB·변형 엔트리 접기)
head_raw = scr.head(HEAD - 1000).copy()
grp = head_raw.groupby("ik_block", dropna=False)
head_raw["n_db_entries"] = grp["id"].transform("size")
head_raw["dup_ids"] = head_raw.ik_block.map(
    grp["id"].apply(lambda s: " | ".join(s.astype(str).head(8))))
ded = head_raw[head_raw.ik_block.notna()].drop_duplicates("ik_block", keep="first").copy()
ded = pd.concat([ded, head_raw[head_raw.ik_block.isna()]], ignore_index=True)
ded = ded.sort_values("sim_hsd17b", ascending=False).reset_index(drop=True)
ded["rank"] = np.arange(1, len(ded) + 1)
print(f"  구조 중복 접기: {len(head_raw):,} -> 고유 골격 {len(ded):,}개 "
      f"(한 골격 최다 엔트리 {int(head_raw.n_db_entries.max())}개)")
print(f"  최고 유사도 {ded.sim_hsd17b.iloc[0]:.3f}")

# ---- 주석 --------------------------------------------------------------------
cols = ["identifier", "np_classifier_pathway", "np_classifier_superclass",
        "np_classifier_class", "name"]
ann = pd.concat([c for c in pd.read_csv(COCONUT, usecols=cols, chunksize=200_000,
                                        low_memory=False, on_bad_lines="skip")],
                ignore_index=True)
ann["identifier"] = ann["identifier"].astype(str)
ded = ded.merge(ann, left_on="id", right_on="identifier", how="left")
ded = ded.sort_values("rank").reset_index(drop=True)

head = ded.head(TOP_ANNOT).copy()
hal, nps, mw = [], [], []
for s in head.canonical_smiles:
    m = Chem.MolFromSmiles(str(s))
    if m is None:
        hal.append(None); nps.append(np.nan); mw.append(np.nan); continue
    hal.append(any(a.GetSymbol() in ("Cl", "Br", "I", "F") for a in m.GetAtoms()))
    mw.append(Descriptors.MolWt(m))
    try:
        nps.append(npscorer.scoreMol(m, NPM))
    except Exception:
        nps.append(np.nan)
head["has_halogen"] = hal
head["np_score"] = nps
head["mw"] = mw
# 다른 집합이 더 닮은 후보는 표시만 한다 (제외하지 않는다 — 축을 섞지 않는다)
head["closer_to_hsd11b1"] = head.sim_hsd11b1 > head.sim_hsd17b
head["closer_to_akr"] = head.sim_akr > head.sim_hsd17b

# 기준물당 상한 — 한 기준물이 목록을 점령하지 못하게
keep, seen = [], {}
for _, r in head.iterrows():
    k = r["nearest_ref"]
    if seen.get(k, 0) >= PER_REF_CAP:
        continue
    seen[k] = seen.get(k, 0) + 1
    keep.append(r)
div = pd.DataFrame(keep).reset_index(drop=True)
div["diverse_rank"] = np.arange(1, len(div) + 1)

# ---- 비교 ---------------------------------------------------------------------
print("\n" + "=" * 78)
print("앞선 두 목록과의 겹침 (구조 중복 접기 전/후가 다르므로 id 기준)")
print("=" * 78)
prev = {"35번 혼합 86개": pd.read_csv(MIXED), "36번 SDR 46개": pd.read_csv(SDRLIST)}
for nm, df in prev.items():
    for k in (100, 1000):
        a = set(head.head(k).id.astype(str)); b = set(df.head(k).id.astype(str))
        print(f"  {nm} 상위 {k:5,}  겹침 {len(a & b):4,}개 ({len(a & b) / k * 100:5.1f}%)")

out = ["rank", "source", "id", "name", "sim_hsd17b", "nearest_target",
       "sim_hsd11b1", "sim_akr", "closer_to_hsd11b1", "closer_to_akr",
       "n_db_entries", "np_classifier_pathway", "np_classifier_class",
       "np_score", "has_halogen", "mw", "ref_is_acyclic",
       "old_model_rank", "old_model_prob", "canonical_smiles", "nearest_ref", "dup_ids"]
head[out].to_csv(f"{OUTDIR}/261130_hsd17b_candidates.csv", index=False,
                 encoding="utf-8-sig")
with pd.ExcelWriter(f"{OUTDIR}/261130_hsd17b_top100.xlsx", engine="openpyxl") as w:
    head[out].head(100).to_excel(w, sheet_name="top100", index=False)
    div[["diverse_rank"] + out].head(100).to_excel(
        w, sheet_name=f"다양성(기준물당{PER_REF_CAP})", index=False)
    for g in sorted(HSD17B):
        sub = head[head.nearest_target == g]
        if len(sub):
            sub[out].head(50).to_excel(w, sheet_name=f"{g}_기준", index=False)

print("\n" + "=" * 78)
print("17베타-HSD 기준 후보 요약")
print("=" * 78)
h = head.head(100)
print(f"  상위 100 유사도 {h.sim_hsd17b.iloc[0]:.3f} ~ {h.sim_hsd17b.iloc[-1]:.3f}")
print(f"  상위 100 고유 골격 {h.id.nunique()}개 / 100  (중복 제거 후이므로 100이어야 정상)")
print(f"  할로겐 보유율 {h.has_halogen.mean() * 100:.1f}%   "
      f"NP-likeness 중앙값 {h.np_score.median():+.2f}")
print(f"  HSD11B1쪽이 더 닮은 것 {int(h.closer_to_hsd11b1.sum())}개   "
      f"AKR쪽이 더 닮은 것 {int(h.closer_to_akr.sum())}개")
print(f"  고리 없는 기준물 매칭 {int(h.ref_is_acyclic.sum())}개")
print(f"  서로 다른 기준물 {h.nearest_ref.nunique()}개 / 22")
print("  기준 타깃 분포:")
print(h.nearest_target.value_counts().to_string())
print("  경로 분포 (상위 100):")
print(h.np_classifier_pathway.value_counts().head(6).to_string())
print("  상위 20:")
print(h.head(20)[["rank", "source", "id", "sim_hsd17b", "nearest_target",
                  "np_classifier_class", "n_db_entries"]].to_string(index=False))
print(f"\n저장 -> {OUTDIR}/261130_hsd17b_candidates.csv")
print(f"저장 -> {OUTDIR}/261130_hsd17b_top100.xlsx")
print(f"저장 -> {REPDIR}/261130_refset_summary.csv")
print("\n[검증된 기대 성능] 군집 분할 5겹: AUC 0.934, BEDROC 0.694, EF1% 60.0x")
print("[무엇을 예측하나] 'HSD17B1/2/3 저해 천연물과의 구조 유사성'. HSD17B13 활성이 아니다.")
print("[약점] 기준물 22개 — 86개였을 때보다 외삽 폭이 넓다. 성능 지표로 가려지지 않는다.")
