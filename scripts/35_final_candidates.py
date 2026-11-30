# -*- coding: utf-8 -*-
"""최종 후보 목록 — 검증에서 이긴 방법으로 다시 세운다.

34b 검증 결과 (양성 86개, Butina 군집 분할 5겹, 배경 10,000개):
    최근접 유사도     AUC 0.788   BEDROC 0.305   EF1% 13.9x    <- 최고
    nnPU(천연물영역)  AUC 0.682   BEDROC 0.085   EF1%  1.2x
    기존 합성물 모델   AUC 0.553   BEDROC 0.085   EF1%  3.5x    <- 거의 무작위

학습한 모델 둘 다 학습하지 않은 유사도 검색에 졌다. 양성이 86개뿐이면
결정경계를 배울 데이터가 없고, 그럴 때 유사도 검색이 이기는 것은 알려진
현상이다. 그러므로 최종 순위는 유사도로 매긴다.

무엇을 예측하는지 정확히 — 이 순위는 'HSD17B13 활성'이 아니라
'SDR/AKR 계열 저해 천연물과의 구조 유사성'이다. 양성 86개는 HSD17B1/2/3,
AKR1C3, AKR1B1, HSD11B1 저해 천연물이지 HSD17B13 저해제가 아니다.
HSD17B13 천연물 활성 데이터는 공개 영역에 0개다(26번).

보고 방식은 van Tilborg의 원칙을 따른다 — 축을 섞지 않는다.
세 축을 각각 따로 싣고 하나의 점수로 곱하지 않는다.
    축1  유사도 순위        (검증된 지표, EF1% 13.9x)
    축2  클래스 농축        (33번에서 인공물을 걸러낸 44개 클래스 소속 여부)
    축3  적용 범위/인공물 표시 (할로겐 보유, NP-likeness, 기존 모델 점수)

출력:
  data/screening/261124_final_candidates.csv
  data/screening/261124_final_top100.xlsx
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
sys.path.append(os.path.join(RDConfig.RDContribDir, "NP_Score"))
import npscorer

RDLogger.DisableLog("rdApp.*")
NPM = npscorer.readNPModel()

PROXY = "data/processed/261124_proxy_targets.csv"
SCREEN = "data/screening/261124_screen_full_ranked.csv.gz"
CLEAN_CLASSES = "data/reports/261124_class_enrichment_clean.csv"
COCONUT = "data/raw/coconut_csv-09-2026.csv"
OUTDIR = "data/screening"
TOP_ANNOT = 3000

GSIM = rfg.GetMorganGenerator(radius=2, fpSize=2048)


def simfp(m):
    """카운트 기반 Morgan 지문.

    비트 지문은 반복 구조를 세지 않아 사슬 길이가 다른 지방산이 전부
    Tanimoto 1.0이 된다(C18 대 C22 실측 1.000). 카운트로 바꾸면 0.826으로
    구별된다. 기준 양성 86개 중 3개가 고리 없는 사슬형이라, 이 축퇴가
    상위 순위를 통째로 오염시켰다.
    """
    return GSIM.GetCountFingerprint(m)

# ---- 양성 86개 -------------------------------------------------------------------
px = pd.read_csv(PROXY)
pos = px[(px.is_np) & (px.label == 1)].drop_duplicates("canonical_smiles")
pmols, pgene, psmi = [], [], []
for s, g in zip(pos.canonical_smiles, pos.gene):
    m = Chem.MolFromSmiles(str(s))
    if m is not None:
        pmols.append(m); pgene.append(g); psmi.append(Chem.MolToSmiles(m))
pfps = [simfp(m) for m in pmols]
pring = [Descriptors.RingCount(m) for m in pmols]
print(f"  그중 고리 없는 사슬형 기준물 {sum(1 for r in pring if r == 0)}개 "
      f"(지방산류 — 매칭의 정보량이 낮아 따로 표시한다)")
print(f"기준 양성 {len(pfps)}개 (패밀리 천연물 저해제)")
print(pos.gene.value_counts().to_string())

# ---- 라이브러리 ------------------------------------------------------------------
scr = pd.read_csv(SCREEN, usecols=["source", "id", "canonical_smiles",
                                   "active_prob", "rank"], low_memory=False)
scr = scr.rename(columns={"active_prob": "old_model_prob", "rank": "old_model_rank"})
print(f"라이브러리 {len(scr):,}개")

# ---- 축1: 최근접 유사도 --------------------------------------------------------------
print("\n최근접 유사도 계산 중 (765k x 86)")
sim = np.zeros(len(scr), dtype=np.float32)
nn_g = np.empty(len(scr), dtype=object)
nn_s = np.empty(len(scr), dtype=object)
nn_acyc = np.zeros(len(scr), dtype=bool)
for i, smi in enumerate(scr.canonical_smiles.to_numpy()):
    m = Chem.MolFromSmiles(str(smi))
    if m is None:
        continue
    v = DataStructs.BulkTanimotoSimilarity(simfp(m), pfps)
    j = int(np.argmax(v))
    sim[i] = v[j]; nn_g[i] = pgene[j]; nn_s[i] = psmi[j]; nn_acyc[i] = (pring[j] == 0)
    if (i + 1) % 100_000 == 0:
        print(f"  {i+1:,}/{len(scr):,}")
scr["sim_to_np_actives"] = sim
scr["nearest_target"] = nn_g
scr["nearest_np_active"] = nn_s
scr["ref_is_acyclic"] = nn_acyc

# ---- 양성 자신과 그 이성질체 제외 ---------------------------------------------------
# canonical SMILES 일치만으로는 모자란다. ECFP는 입체화학을 보지 않으므로
# 같은 분자의 입체이성질체·호변이성질체가 Tanimoto 1.0으로 상위를 채운다.
# InChIKey 첫 블록(골격 14자)으로 걸러야 한다.
def ik_block(m):
    try:
        return Chem.MolToInchiKey(m).split("-")[0]
    except Exception:
        return None


pos_blocks = {b for b in (ik_block(m) for m in pmols) if b}
print(f"\n양성 골격 블록 {len(pos_blocks)}종")

scr = scr.sort_values("sim_to_np_actives", ascending=False).reset_index(drop=True)
# 유사도 상위 구간만 InChIKey를 계산해 거른다 (전체 765k는 비용이 크다)
HEAD_CHECK = 30_000
blocks = []
for s in scr.canonical_smiles.head(HEAD_CHECK):
    m = Chem.MolFromSmiles(str(s))
    blocks.append(ik_block(m) if m is not None else None)
dup = np.zeros(len(scr), dtype=bool)
dup[:HEAD_CHECK] = [b in pos_blocks if b else False for b in blocks]
print(f"  양성과 같은 골격 {int(dup.sum())}개 제외 "
      f"(입체이성질체·호변이성질체 포함)")
scr = scr[~dup].copy()

scr = scr.sort_values("sim_to_np_actives", ascending=False).reset_index(drop=True)
scr["sim_rank"] = np.arange(1, len(scr) + 1)
print(f"  남은 후보 최고 유사도 {scr.sim_to_np_actives.iloc[0]:.3f}")

# ---- 축2: 클래스 농축 ----------------------------------------------------------------
clean = pd.read_csv(CLEAN_CLASSES)
clean_set = set(clean["class"].astype(str))
enrich_map = dict(zip(clean["class"].astype(str), clean["농축배수"]))
print(f"\n인공물 제거 후 농축 클래스 {len(clean_set)}개 (33번)")

cols = ["identifier", "np_classifier_pathway", "np_classifier_superclass",
        "np_classifier_class", "name"]
ann = pd.concat([c for c in pd.read_csv(COCONUT, usecols=cols, chunksize=200_000,
                                        low_memory=False, on_bad_lines="skip")],
                ignore_index=True)
ann["identifier"] = ann["identifier"].astype(str)
scr = scr.merge(ann, left_on="id", right_on="identifier", how="left")
scr["class_enriched"] = scr["np_classifier_class"].astype(str).isin(clean_set)
scr["class_enrich_fold"] = scr["np_classifier_class"].astype(str).map(enrich_map)

# ---- 축3: 적용범위 / 인공물 표시 (상위만) ------------------------------------------------
head = scr.head(TOP_ANNOT).copy()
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

# ---- 최종 목록 -------------------------------------------------------------------------
out_cols = ["sim_rank", "source", "id", "name", "sim_to_np_actives",
            "nearest_target", "np_classifier_pathway", "np_classifier_class",
            "class_enriched", "class_enrich_fold", "np_score", "has_halogen", "mw",
            "ref_is_acyclic",
            "old_model_rank", "old_model_prob", "canonical_smiles", "nearest_np_active"]
head = head[out_cols]

os.makedirs(OUTDIR, exist_ok=True)
head.to_csv(f"{OUTDIR}/261124_final_candidates.csv", index=False, encoding="utf-8-sig")
with pd.ExcelWriter(f"{OUTDIR}/261124_final_top100.xlsx", engine="openpyxl") as w:
    head.head(100).to_excel(w, sheet_name="top100_유사도", index=False)
    ring_only = head[~head.ref_is_acyclic]
    ring_only.head(100).to_excel(w, sheet_name="고리형 기준물만", index=False)
    both = head[head.class_enriched].head(100)
    both.to_excel(w, sheet_name="유사도+클래스농축", index=False)

print("\n" + "=" * 78)
print("최종 후보")
print("=" * 78)
print(f"  유사도 상위 {TOP_ANNOT:,}개 주석 완료")
print(f"  그중 농축 클래스에도 속하는 것: {int(head.class_enriched.sum()):,}개")
print(f"  상위 100 유사도 범위: {head.sim_to_np_actives.iloc[0]:.3f} ~ "
      f"{head.sim_to_np_actives.iloc[99]:.3f}")
print(f"  상위 100 할로겐 보유율: {head.head(100).has_halogen.mean()*100:.1f}%  "
      f"(기존 모델 상위100은 99.0%)")
print(f"  상위 100 NP-likeness 중앙값: {head.head(100).np_score.median():+.2f}  "
      f"(기존 모델 상위100은 +1.06, 라이브러리 +1.28)")
print("\n  기준 양성별 상위 100 분포:")
print(head.head(100).nearest_target.value_counts().to_string())
print("\n  상위 15:")
show = head.head(15)[["sim_rank", "source", "id", "sim_to_np_actives",
                      "nearest_target", "np_classifier_class", "class_enriched"]]
print(show.to_string(index=False))

print(f"\n저장 → {OUTDIR}/261124_final_candidates.csv")
print(f"저장 → {OUTDIR}/261124_final_top100.xlsx")
print("\n[검증된 기대 성능] 군집 분할 5겹: AUC 0.788, BEDROC 0.305, EF1% 13.9배")
print("[주의] 이 순위는 HSD17B13 활성이 아니라 'SDR/AKR 저해 천연물과의 유사성'이다.")
