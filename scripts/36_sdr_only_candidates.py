# -*- coding: utf-8 -*-
"""SDR 기준물만으로 다시 세운 후보 목록 — 그리고 AKR을 섞은 것이 옳았는지 측정.

왜 다시 하는가:
  35번의 기준 양성 86개는 두 초과(superfamily)가 섞여 있었다.
      SDR  HSD11B1 24 · HSD17B3 12 · HSD17B1 6 · HSD17B2 4   = 46
      AKR  AKR1B1 21 · AKR1C3 19                             = 40
  HSD17B13은 SDR이다. AKR1C3은 'HSD17B5'라는 별명 때문에 17베타-HSD로
  분류했지만, 사람 17베타-HSD 중 유일하게 AKR 초과에 속하며 폴드가
  (alpha/beta)8 TIM 배럴이다 — Rossmann 유사 폴드인 SDR과 구조적으로 남남이다.
  그런데 35번 최종 목록 상위 100개의 70%가 AKR 기준물 매칭이었다.
  가장 먼저 실험할 후보들이 가장 근거가 약했다.

여기서 측정하는 것 — '섞어도 되는가'를 숫자로 답한다:
  (A) 계열 내 회수   각 기준물 집합이 자기 집합의 보류 양성을 회수하는 능력.
                     Butina 군집 분할 5겹. 집합 크기가 다르면 비교가 불공정하므로
                     혼합 86은 SDR과 같은 46개로 내려 뽑은 대조도 같이 잰다.
  (B) 초과 간 전이   AKR 기준물 40개로 SDR 양성 46개를 회수할 수 있는가.
                     두 집합이 서로 배타적이라 분할이 필요 없는 직접 시험이다.
                     이 값이 무작위(AUC 0.5)에 가까우면 AKR 기준물은
                     HSD17B13 관련 신호를 담고 있지 않다 — 섞은 것이 오류였다는 뜻.

그 다음 재순위:
  라이브러리 765,011개에 대해 86개 전부와의 Tanimoto를 한 번에 계산하고,
  SDR 46개에 대한 최대값과 AKR 40개에 대한 최대값을 따로 보관한다.
  주 순위는 SDR 유사도. AKR 유사도는 별도 열로만 싣는다(섞지 않는다).

출력:
  data/reports/261130_superfamily_transfer.csv
  data/screening/261130_sdr_candidates.csv
  data/screening/261130_sdr_top100.xlsx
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
from rdkit.ML.Cluster import Butina
from rdkit.ML.Scoring import Scoring
from sklearn.metrics import roc_auc_score
sys.path.append(os.path.join(RDConfig.RDContribDir, "NP_Score"))
import npscorer

RDLogger.DisableLog("rdApp.*")
NPM = npscorer.readNPModel()

PROXY = "data/processed/261124_proxy_targets.csv"
SCREEN = "data/screening/261124_screen_full_ranked.csv.gz"
MIXED = "data/screening/261124_final_candidates.csv"
CLEAN_CLASSES = "data/reports/261124_class_enrichment_clean.csv"
COCONUT = "data/raw/coconut_csv-09-2026.csv"
OUTDIR = "data/screening"
REPDIR = "data/reports"
TOP_ANNOT = 3000
SEED = 42
NFOLD = 5
N_BG = 10_000
ALPHA = 20.0

SDR_GENES = {"HSD11B1", "HSD17B1", "HSD17B2", "HSD17B3"}
AKR_GENES = {"AKR1B1", "AKR1C3"}

GSIM = rfg.GetMorganGenerator(radius=2, fpSize=2048)


def simfp(m):
    """카운트 기반 Morgan 지문 — 35번과 동일(지방산 축퇴 방지)."""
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


# ---- 기준 양성 86개를 초과로 가른다 -------------------------------------------------
px = pd.read_csv(PROXY)
raw = px[(px.is_np) & (px.label == 1)]

# 한 분자가 두 초과에 걸쳐 활성인 경우가 있는지 — 중복 제거 전에 확인한다.
fam = raw.assign(sf=np.where(raw.gene.isin(SDR_GENES), "SDR", "AKR"))
both = (fam.groupby("canonical_smiles").sf.nunique() > 1)
n_both = int(both.sum())

pos = raw.drop_duplicates("canonical_smiles").reset_index(drop=True)
pmols, pgene, psf_l, psmi, pring = [], [], [], [], []
for s, g in zip(pos.canonical_smiles, pos.gene):
    m = Chem.MolFromSmiles(str(s))
    if m is None:
        continue
    pmols.append(m)
    pgene.append(g)
    psf_l.append("SDR" if g in SDR_GENES else "AKR")
    psmi.append(Chem.MolToSmiles(m))
    pring.append(Descriptors.RingCount(m))
psf = np.array(psf_l)
pfps = [simfp(m) for m in pmols]
bitfps = [GSIM.GetFingerprint(m) for m in pmols]   # Butina 군집용(35번 검증과 동일)
i_sdr = np.where(psf == "SDR")[0]
i_akr = np.where(psf == "AKR")[0]

print("=" * 78)
print("기준 양성 초과 분해")
print("=" * 78)
print(f"  전체 {len(pmols)}개   SDR {len(i_sdr)}개   AKR {len(i_akr)}개")
print(f"  두 초과에 모두 활성인 분자: {n_both}개")
print("  SDR:", pos.iloc[i_sdr].gene.value_counts().to_dict())
print("  AKR:", pos.iloc[i_akr].gene.value_counts().to_dict())
print(f"  고리 없는 사슬형 기준물: SDR {sum(1 for i in i_sdr if pring[i] == 0)}개, "
      f"AKR {sum(1 for i in i_akr if pring[i] == 0)}개")

# ---- 배경 ----------------------------------------------------------------------
scr_all = pd.read_csv(SCREEN, usecols=["source", "id", "canonical_smiles",
                                       "active_prob", "rank"], low_memory=False)
scr_all = scr_all.rename(columns={"active_prob": "old_model_prob",
                                  "rank": "old_model_rank"})
pos_can = set(psmi)
pool = scr_all[~scr_all.canonical_smiles.isin(pos_can)]
bg = pool.sample(N_BG, random_state=SEED + 7)
bg_mols = [m for m in (Chem.MolFromSmiles(str(s)) for s in bg.canonical_smiles)
           if m is not None]
bg_fps = [simfp(m) for m in bg_mols]
print(f"라이브러리 {len(scr_all):,}개 | 시험 배경 {len(bg_fps):,}개")


def nn_sim(query_fps, ref_fps):
    return np.array([max(DataStructs.BulkTanimotoSimilarity(f, ref_fps))
                     for f in query_fps])


def butina_folds(idx, nfold, cutoff=0.4):
    """주어진 양성 부분집합을 Butina 군집으로 묶어 겹을 나눈다."""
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
        te_local = set(assign[f])
        out.append(([idx[i] for i in range(len(idx)) if i not in te_local],
                    [idx[i] for i in assign[f]]))
    return out


# ---- (A) 계열 내 회수 ------------------------------------------------------------
print("\n" + "=" * 78)
print("(A) 계열 내 회수 — 자기 집합의 보류 양성을 배경 위로 올리는가")
print("=" * 78)
rng = np.random.default_rng(SEED)
SETS = {
    "SDR 46개": i_sdr,
    "AKR 40개": i_akr,
    "혼합 86개": np.arange(len(pmols)),
    "혼합 46개(크기보정)": rng.choice(len(pmols), size=len(i_sdr), replace=False),
}
rows = []
for name, idx in SETS.items():
    idx = np.asarray(idx)
    print(f"  [{name}]")
    folds = butina_folds(list(idx), NFOLD)
    for k, (tr, te) in enumerate(folds, 1):
        if not te or not tr:
            continue
        ref = [pfps[i] for i in tr]
        s = np.r_[nn_sim([pfps[i] for i in te], ref), nn_sim(bg_fps, ref)]
        y = np.r_[np.ones(len(te), int), np.zeros(len(bg_fps), int)]
        rows.append({"시험": "계열 내 회수", "기준물집합": name, "fold": k,
                     "n_pos": len(te), "AUC": roc_auc_score(y, s),
                     "BEDROC": bedroc(y, s), "EF1": ef(y, s)})
    sub = [r for r in rows if r["기준물집합"] == name]
    print(f"    AUC {np.mean([r['AUC'] for r in sub]):.3f}"
          f"+-{np.std([r['AUC'] for r in sub]):.3f}   "
          f"BEDROC {np.mean([r['BEDROC'] for r in sub]):.3f}   "
          f"EF1% {np.mean([r['EF1'] for r in sub]):5.1f}x")

# ---- (B) 초과 간 전이 -----------------------------------------------------------
print("\n" + "=" * 78)
print("(B) 초과 간 전이 — 한쪽 기준물로 다른 쪽 양성을 회수할 수 있는가")
print("    (두 집합이 배타적이라 분할 불필요. 전부 외부 시험이다)")
print("=" * 78)
cross = []
for rname, ridx, qname, qidx in [
        ("AKR 40개", i_akr, "SDR 양성 46개", i_sdr),
        ("SDR 46개", i_sdr, "AKR 양성 40개", i_akr)]:
    ref = [pfps[i] for i in ridx]
    s = np.r_[nn_sim([pfps[i] for i in qidx], ref), nn_sim(bg_fps, ref)]
    y = np.r_[np.ones(len(qidx), int), np.zeros(len(bg_fps), int)]
    r = {"시험": "초과 간 전이", "기준물집합": f"{rname} -> {qname}", "fold": 0,
         "n_pos": len(qidx), "AUC": roc_auc_score(y, s),
         "BEDROC": bedroc(y, s), "EF1": ef(y, s)}
    cross.append(r)
    rows.append(r)
    print(f"  {rname} 기준 -> {qname} 회수:  AUC {r['AUC']:.3f}   "
          f"BEDROC {r['BEDROC']:.3f}   EF1% {r['EF1']:5.1f}x")

sdr_self = np.mean([r["AUC"] for r in rows
                    if r["기준물집합"] == "SDR 46개" and r["시험"] == "계열 내 회수"])
print(f"  비교 기준 — SDR이 SDR을 회수할 때 AUC {sdr_self:.3f}")
print(f"           AKR이 SDR을 회수할 때 AUC {cross[0]['AUC']:.3f}  "
      f"(차이 {sdr_self - cross[0]['AUC']:+.3f})")

os.makedirs(REPDIR, exist_ok=True)
pd.DataFrame(rows).to_csv(f"{REPDIR}/261130_superfamily_transfer.csv",
                          index=False, encoding="utf-8-sig")

# ---- 라이브러리 재순위 ------------------------------------------------------------
print("\n" + "=" * 78)
print(f"라이브러리 재순위 — {len(scr_all):,} x 86 (SDR/AKR 최대값을 따로 보관)")
print("=" * 78)
n = len(scr_all)
sim_sdr = np.zeros(n, dtype=np.float32)
sim_akr = np.zeros(n, dtype=np.float32)
nn_sdr_g = np.empty(n, dtype=object)
nn_sdr_s = np.empty(n, dtype=object)
sdr_acyc = np.zeros(n, dtype=bool)
for i, smi in enumerate(scr_all.canonical_smiles.to_numpy()):
    m = Chem.MolFromSmiles(str(smi))
    if m is None:
        continue
    v = np.asarray(DataStructs.BulkTanimotoSimilarity(simfp(m), pfps))
    a = int(i_sdr[np.argmax(v[i_sdr])])
    sim_sdr[i] = v[a]
    nn_sdr_g[i] = pgene[a]
    nn_sdr_s[i] = psmi[a]
    sdr_acyc[i] = (pring[a] == 0)
    sim_akr[i] = v[i_akr].max()
    if (i + 1) % 100_000 == 0:
        print(f"  {i+1:,}/{n:,}", flush=True)

scr = scr_all.copy()
scr["sim_sdr"] = sim_sdr
scr["sim_akr"] = sim_akr
scr["nearest_sdr_target"] = nn_sdr_g
scr["nearest_sdr_active"] = nn_sdr_s
scr["ref_is_acyclic"] = sdr_acyc

# 양성 자신과 그 이성질체 제외 (InChIKey 첫 블록) — 35번과 동일
pos_blocks = {b for b in (ik_block(m) for m in pmols) if b}
scr = scr.sort_values("sim_sdr", ascending=False).reset_index(drop=True)
HEAD_CHECK = 30_000
blocks = []
for s in scr.canonical_smiles.head(HEAD_CHECK):
    m = Chem.MolFromSmiles(str(s))
    blocks.append(ik_block(m) if m is not None else None)
dup = np.zeros(len(scr), dtype=bool)
dup[:HEAD_CHECK] = [(b in pos_blocks) if b else False for b in blocks]
print(f"  양성과 같은 골격 {int(dup.sum())}개 제외")
scr = scr[~dup].sort_values("sim_sdr", ascending=False).reset_index(drop=True)
scr["sdr_rank"] = np.arange(1, len(scr) + 1)
print(f"  최고 SDR 유사도 {scr.sim_sdr.iloc[0]:.3f}")

# ---- 클래스 농축 + 인공물 표시 ------------------------------------------------------
clean = pd.read_csv(CLEAN_CLASSES)
clean_set = set(clean["class"].astype(str))
enrich_map = dict(zip(clean["class"].astype(str), clean["농축배수"]))
cols = ["identifier", "np_classifier_pathway", "np_classifier_superclass",
        "np_classifier_class", "name"]
ann = pd.concat([c for c in pd.read_csv(COCONUT, usecols=cols, chunksize=200_000,
                                        low_memory=False, on_bad_lines="skip")],
                ignore_index=True)
ann["identifier"] = ann["identifier"].astype(str)
scr = scr.merge(ann, left_on="id", right_on="identifier", how="left")
scr["class_enriched"] = scr["np_classifier_class"].astype(str).isin(clean_set)
scr["class_enrich_fold"] = scr["np_classifier_class"].astype(str).map(enrich_map)

head = scr.sort_values("sdr_rank").head(TOP_ANNOT).copy()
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
# AKR 쪽이 더 닮은 후보는 표시만 한다 (제외하지 않는다 — 축을 섞지 않는다는 원칙)
head["akr_closer"] = head.sim_akr > head.sim_sdr

# ---- 기존 혼합 순위와 비교 ---------------------------------------------------------
print("\n" + "=" * 78)
print("35번 혼합 순위(86개 기준)와의 비교")
print("=" * 78)
mixed = pd.read_csv(MIXED)
for k in (100, 500, 1000, 3000):
    a = set(head.head(k).id.astype(str))
    b = set(mixed.head(k).id.astype(str))
    print(f"  상위 {k:5,}  겹침 {len(a & b):5,}개 ({len(a & b) / k * 100:5.1f}%)   "
          f"새로 들어온 것 {len(a - b):,}개")

out_cols = ["sdr_rank", "source", "id", "name", "sim_sdr", "nearest_sdr_target",
            "sim_akr", "akr_closer", "np_classifier_pathway", "np_classifier_class",
            "class_enriched", "class_enrich_fold", "np_score", "has_halogen", "mw",
            "ref_is_acyclic", "old_model_rank", "old_model_prob",
            "canonical_smiles", "nearest_sdr_active"]
head = head[out_cols]

os.makedirs(OUTDIR, exist_ok=True)
head.to_csv(f"{OUTDIR}/261130_sdr_candidates.csv", index=False, encoding="utf-8-sig")
mixed_top = set(mixed.head(3000).id.astype(str))
with pd.ExcelWriter(f"{OUTDIR}/261130_sdr_top100.xlsx", engine="openpyxl") as w:
    head.head(100).to_excel(w, sheet_name="top100_SDR유사도", index=False)
    head[~head.ref_is_acyclic].head(100).to_excel(
        w, sheet_name="고리형 기준물만", index=False)
    head[head.class_enriched].head(100).to_excel(
        w, sheet_name="SDR유사도+클래스농축", index=False)
    head[head.id.astype(str).isin(mixed_top)].head(100).to_excel(
        w, sheet_name="혼합순위와 공통", index=False)

print("\n" + "=" * 78)
print("SDR 전용 후보 요약")
print("=" * 78)
h100 = head.head(100)
print(f"  상위 100 SDR 유사도 범위 {h100.sim_sdr.iloc[0]:.3f} ~ {h100.sim_sdr.iloc[-1]:.3f}")
print(f"  상위 100 할로겐 보유율 {h100.has_halogen.mean() * 100:.1f}%")
print(f"  상위 100 NP-likeness 중앙값 {h100.np_score.median():+.2f}")
print(f"  상위 100 중 AKR이 더 닮은 것 {int(h100.akr_closer.sum())}개")
print(f"  상위 100 중 농축 클래스 소속 {int(h100.class_enriched.sum())}개")
print(f"  상위 100 중 고리 없는 기준물 매칭 {int(h100.ref_is_acyclic.sum())}개")
print("  상위 100 기준 타깃 분포:")
print(h100.nearest_sdr_target.value_counts().to_string())
print("  상위 15:")
print(h100.head(15)[["sdr_rank", "source", "id", "sim_sdr", "nearest_sdr_target",
                     "np_classifier_class", "class_enriched", "akr_closer"]
                    ].to_string(index=False))
print(f"저장 -> {OUTDIR}/261130_sdr_candidates.csv")
print(f"저장 -> {OUTDIR}/261130_sdr_top100.xlsx")
print(f"저장 -> {REPDIR}/261130_superfamily_transfer.csv")
