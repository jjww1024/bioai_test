# -*- coding: utf-8 -*-
"""파이프라인 B — 대리 패밀리 유사도 순위 (타깃 교체 가능)

무엇을 하는가:
  본 타깃에 천연물 활성 데이터가 없을 때, 근연 효소의 천연물 저해제를
  기준물로 삼아 천연물 라이브러리를 유사도로 줄 세운다. 학습된 판별
  모델을 쓰지 않는다 — 최근접 이웃(1-NN)이다. 1-NN도 머신러닝이지만
  학습 단계가 없는 instance-based learning이다.

파이프라인 A와의 차이 — '줄 세우는 방식'만 다른 게 아니다:
                    A (분류)                     B (유사도)
  학습/기준 데이터   본 타깃의 합성 활성 수천 개    근연 효소의 천연물 저해제 수십 개
  본 타깃 데이터     전부 사용                    전혀 사용하지 않음
  학습              있음                         없음
  출력              활성 확률 -> 순위             유사도 -> 순위
  공유 구간         DB 수집 · canonical SMILES · InChIKey 중복 제거 · 천연물 DB

적용한 논문:
  van Tilborg, Rossen & Grisoni (2026) Nature Machine Intelligence 8:575-587
      doi 10.1038/s42256-026-01216-w  — 불친숙도
      [VT-1] 영역 분류 AUC로 외삽 상태를 먼저 진단한다. 1.0에 가까우면
             판별 모델은 활성이 아니라 '학습 영역 닮음'을 재고 있다.
      [VT-2] 축을 하나의 점수로 곱하지 않는다. Fig 3d에서 불확실성과
             불친숙도는 무상관(r=-0.03)이다. 서로 다른 질문이다.
  Cockroft, Cheng & Fuchs (2019) J Chem Inf Model 59:4906
      [CK-1] 군집(Butina) 분할로 검증
      [CK-3] BEDROC(alpha=20) + EF 1%로 보고
      [CK-4] 절대 점수 커트라인 금지

기준물 패밀리 선택 규칙 — 이름·초과·서열은 '후보 생성'에만 쓰고
판정은 전부 측정으로 한다. 세 관문:
  관문1  천연물 활성 >= GATE1_MIN_NP 종        (데이터 가용성)
  관문2  배타적 집합 간 전이 시험
             AUC >= GATE2_MIN_AUC  AND  EF1% >= GATE2_MIN_EF1
  관문3  기존 집합에 더했을 때 EF가 오르나      (동질성 보존)

HSD17B13에서 관문2가 걸러낸 것 (왜 이름·서열로 고르면 안 되는가):
  기준물 -> 질의                       서열동일성  AUC    EF1%
  17bHSD(1/2/3) -> 17bHSD (자기)        ~29%     0.934  60.0x   통과
  AKR(1B1,1C3)  -> 17bHSD               낮음     0.807   9.1x   EF 미달
  HSD11B1       -> 17bHSD               ~29%     0.489   0.0x   탈락
  * HSD17B1과 HSD11B1은 서열 동일성이 같은데(28.6% 대 29%) 전이가 갈린다.
    서열상 가장 가까운 HSD17B11(63.7%)은 리간드가 4개뿐이라 관문1 탈락.

이 파이프라인이 확정적으로 답하지 못하는 것:
  순위가 예측하는 것은 '기준물 패밀리 저해 천연물과의 구조 유사성'이고
  '본 타깃 활성'이 아니다. HSD17B13에서는 본 타깃 실측으로 적합성을
  재려 했으나 겹침이 없어(최근접 Tanimoto 최대 0.382) 측정 불가였다.
  확인 경로는 도킹 또는 효소 assay뿐이다. STEP 8이 이 측정을 시도한다.

타깃 교체 방법: TARGET과 CANDIDATE_FAMILIES 블록만 바꾼다.

출력:
  data/reports/<STAMP>_<gene>_gate_results.csv     관문 측정값 전체
  data/reports/<STAMP>_<gene>_domain_diag.csv      [VT-1] 영역 진단
  data/screening/<STAMP>_<gene>_simrank.csv        최종 순위 (축 분리)
  data/screening/<STAMP>_<gene>_simrank_top.xlsx   시트별 정리
"""
import sys
try:
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
except Exception:
    pass

import io
import os
import re
import time
import datetime
import itertools
import requests
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger, RDConfig
from rdkit.Chem import rdFingerprintGenerator as rfg, Descriptors
from rdkit.ML.Cluster import Butina
from rdkit.ML.Scoring import Scoring
from sklearn.metrics import roc_auc_score
from lightgbm import LGBMClassifier
sys.path.append(os.path.join(RDConfig.RDContribDir, "NP_Score"))
import npscorer

RDLogger.DisableLog("rdApp.*")
NPM = npscorer.readNPModel()

# ============================================================================
# 설정 — 타깃을 바꿀 때 이 두 블록만 수정한다
# ============================================================================
TARGET = dict(gene="HSD17B13", uniprot="Q7Z5P4", chembl_id="CHEMBL5305042")

# 후보 패밀리. 이름·초과·서열·기질로 '떠올리기만' 하고 판정은 관문이 한다.
# 넉넉하게 넣어도 된다 — 관문2가 걸러낸다.
CANDIDATE_FAMILIES = {
    "HSD17B1":  ("P14061", "CHEMBL3181"),
    "HSD17B2":  ("P37059", "CHEMBL2789"),
    "HSD17B3":  ("P37058", "CHEMBL4234"),
    "HSD11B1":  ("P28845", "CHEMBL4235"),
    "AKR1C3":   ("P42330", "CHEMBL4681"),
    "AKR1B1":   ("P15121", "CHEMBL1900"),
}

POTENT_NM = 1000.0          # 기준물 세기 기준
GATE1_MIN_NP = 10           # 관문1: 천연물 활성 최소 종수
GATE2_MIN_AUC = 0.75        # 관문2
GATE2_MIN_EF1 = 10.0        # 관문2 — AUC와 AND로 건다
BUTINA_CUTOFF = 0.4         # [CK-1]
NFOLD = 5
N_BG = 10_000               # 검증 배경
N_DOMAIN = 20_000           # [VT-1] 영역 진단 표본
PER_REF_CAP = 5             # 한 기준물이 목록을 점령하지 못하게
TOP_ANNOT = 3000
SEED = 42

NP_LIBS = [
    ("COCONUT", "data/raw/coconut_csv-09-2026.csv", ",", "identifier", "canonical_smiles"),
    ("NPASS", "data/raw/NPASSv2.0_download_naturalProducts_structureInfo.txt", "\t", "np_id", "SMILES"),
    ("FooDB", "data/raw/foodb_2020_04_07_csv/Compound.csv", ",", "public_id", None),
]
KEYCACHE = "data/interim/np_keyblocks.txt"
STAMP = datetime.date.today().strftime("%y%m%d")
G = TARGET["gene"]

CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
UA = {"User-Agent": "research-script/1.0"}
TYPES = {"IC50", "Ki", "Kd", "EC50"}
IK_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")

GSIM = rfg.GetMorganGenerator(radius=2, fpSize=2048)
inv = rfg.GetMorganFeatureAtomInvGen()
GE = rfg.GetMorganGenerator(radius=2, fpSize=1024)
GF = rfg.GetMorganGenerator(radius=2, fpSize=1024, atomInvariantsGenerator=inv)


# ---- 공통 유틸 -------------------------------------------------------------------
def http(url, params=None, timeout=90, tries=4, text=False):
    for a in range(tries):
        try:
            r = requests.get(url, params=params, headers=UA, timeout=timeout)
            if r.status_code == 200:
                return r.text if text else r
            if r.status_code == 404:
                return None
        except requests.RequestException:
            pass
        time.sleep(1.5 * (a + 1))
    return None


def parse(s):
    return Chem.MolFromSmiles(str(s))


def simfp(m):
    """카운트 Morgan 지문.

    비트 지문은 반복 구조를 세지 않아 사슬 길이가 다른 지방산이 전부
    Tanimoto 1.0이 된다(C18 대 C22 실측 1.000 -> 카운트 0.826).
    기준물에 사슬형이 섞여 있으면 이 축퇴가 상위 순위를 통째로 오염시킨다.
    """
    return GSIM.GetCountFingerprint(m)


def ik_block(m):
    try:
        return Chem.MolToInchiKey(m).split("-")[0]
    except Exception:
        return None


def bedroc(y, s, alpha=20.0):
    o = np.argsort(-np.asarray(s))
    return Scoring.CalcBEDROC([[int(v)] for v in np.asarray(y)[o]], 0, alpha)


def ef(y, s, frac=0.01):
    y = np.asarray(y)
    k = max(int(round(len(y) * frac)), 1)
    o = np.argsort(-np.asarray(s))[:k]
    return y[o].mean() / y.mean()


def nn_sim(q_fps, ref_fps):
    return np.array([max(DataStructs.BulkTanimotoSimilarity(f, ref_fps)) for f in q_fps])


# ---- STEP 1. 공유 구간 — 천연물 라이브러리 + InChIKey 블록 ----------------------------------
def find_inchikey_column(path, sep, probe=200):
    """내용으로 InChIKey 열을 찾는다.

    헤더 이름을 믿으면 안 된다 — FooDB 2020 CSV는 헤더가 한 칸 밀려 있어
    'cas_number' 열에 SMILES가, 'moldb_smiles' 열에 InChIKey가 들어 있다.
    """
    head = pd.read_csv(path, sep=sep, nrows=probe, low_memory=False,
                       on_bad_lines="skip")
    best, score = None, 0.0
    for c in head.columns:
        v = head[c].dropna().astype(str)
        if len(v):
            r = v.str.match(IK_RE).mean()
            if r > score:
                best, score = c, r
    return (best, score) if score >= 0.5 else (None, score)


def build_np_library():
    """천연물 라이브러리와 골격 블록 집합을 만든다 (캐시 사용)."""
    rows = []
    for nm, path, sep, idc, smc in NP_LIBS:
        if not os.path.exists(path):
            print(f"  (없음) {nm}: {path}")
            continue
        use_sm = smc
        if use_sm is None:
            head = pd.read_csv(path, sep=sep, nrows=200, low_memory=False,
                               on_bad_lines="skip")
            cand = [c for c in head.columns
                    if head[c].dropna().astype(str).str.contains(r"[CcNnOo]").mean() > 0.8]
            use_sm = next((c for c in cand if "smi" in c.lower()), cand[0] if cand else None)
            print(f"  {nm}: SMILES 열 추정 = '{use_sm}'")
        if use_sm is None:
            continue
        n = 0
        for ch in pd.read_csv(path, sep=sep, usecols=[idc, use_sm], chunksize=100_000,
                              low_memory=False, on_bad_lines="skip"):
            ch = ch.dropna(subset=[use_sm])
            rows.append(pd.DataFrame({"source": nm, "id": ch[idc].astype(str),
                                      "smiles": ch[use_sm].astype(str)}))
            n += len(ch)
        print(f"  {nm:9s} {n:,}개")
    lib = pd.concat(rows, ignore_index=True)

    if os.path.exists(KEYCACHE):
        with open(KEYCACHE, encoding="utf-8") as f:
            blocks = {ln.strip() for ln in f if ln.strip()}
        print(f"  골격 블록 캐시 {len(blocks):,}종")
    else:
        blocks = set()
        for nm, path, sep, idc, smc in NP_LIBS:
            if not os.path.exists(path):
                continue
            col, sc = find_inchikey_column(path, sep)
            if not col:
                continue
            print(f"  {nm} InChIKey 열 = '{col}' (일치율 {sc:.0%})")
            for ch in pd.read_csv(path, sep=sep, usecols=[col], chunksize=100_000,
                                  low_memory=False, on_bad_lines="skip"):
                blocks |= {v.split("-")[0] for v in ch[col].dropna().astype(str)
                           if IK_RE.match(v)}
        os.makedirs(os.path.dirname(KEYCACHE), exist_ok=True)
        with open(KEYCACHE, "w", encoding="utf-8") as f:
            f.write("\n".join(sorted(blocks)))
        print(f"  골격 블록 {len(blocks):,}종 -> {KEYCACHE}")
    return lib, blocks


# ---- STEP 2. 후보 패밀리별 천연물 저해제 수집 -----------------------------------------------
def fetch_family_np(gene, chembl_id, np_blocks):
    rows, off = [], 0
    while True:
        p = {"target_chembl_id": chembl_id, "standard_type__in": ",".join(TYPES),
             "assay_type": "B", "standard_units": "nM",
             "standard_value__isnull": "false", "limit": 1000, "offset": off,
             "format": "json",
             "only": ("molecule_chembl_id,canonical_smiles,standard_value,"
                      "standard_relation,standard_type")}
        r = http(f"{CHEMBL}/activity", p)
        if r is None:
            break
        j = r.json()
        rows.extend(j.get("activities", []))
        tot = j.get("page_meta", {}).get("total_count", 0)
        off += 1000
        if off >= tot:
            break
        time.sleep(0.25)
    if not rows:
        return pd.DataFrame()
    d = pd.DataFrame(rows)
    d["v"] = pd.to_numeric(d.standard_value, errors="coerce")
    d = d[d.standard_relation.fillna("=") == "="].dropna(subset=["v", "canonical_smiles"])
    recs = []
    for mid, smi, v in zip(d.molecule_chembl_id, d.canonical_smiles, d.v):
        m = parse(smi)
        if m is None:
            continue
        b = ik_block(m)
        if b:
            recs.append((b, Chem.MolToSmiles(m), float(v)))
    if not recs:
        return pd.DataFrame()
    c = (pd.DataFrame(recs, columns=["ik_block", "canonical_smiles", "value_nM"])
           .groupby("ik_block")
           .agg(canonical_smiles=("canonical_smiles", "first"),
                value_nM=("value_nM", "median"))
           .reset_index())
    c["gene"] = gene
    c["is_np"] = c.ik_block.isin(np_blocks)
    return c[c.is_np & (c.value_nM <= POTENT_NM)].reset_index(drop=True)


# ---- STEP 3. [CK-1] 군집 분할 ---------------------------------------------------------
def butina_folds(bitfps, idx, nfold, cutoff=BUTINA_CUTOFF):
    fps = [bitfps[i] for i in idx]
    d = []
    for a in range(1, len(fps)):
        d.extend(1.0 - s for s in DataStructs.BulkTanimotoSimilarity(fps[a], fps[:a]))
    cl = Butina.ClusterData(d, len(fps), cutoff, isDistData=True)
    assign = [[] for _ in range(nfold)]
    for c in sorted(cl, key=len, reverse=True):
        assign.sort(key=len)
        assign[0].extend(c)
    out = []
    for f in range(nfold):
        te = set(assign[f])
        out.append(([idx[i] for i in range(len(idx)) if i not in te],
                    [idx[i] for i in assign[f]]))
    return out, len(cl)


def self_recovery(pfps, bitfps, idx, bg_fps):
    """관문2-a: 그 집합이 자기 집합의 보류 양성을 배경 위로 올리나."""
    folds, ncl = butina_folds(bitfps, list(idx), NFOLD)
    rows = []
    for k, (tr, te) in enumerate(folds, 1):
        if not te or not tr:
            continue
        ref = [pfps[i] for i in tr]
        s = np.r_[nn_sim([pfps[i] for i in te], ref), nn_sim(bg_fps, ref)]
        y = np.r_[np.ones(len(te), int), np.zeros(len(bg_fps), int)]
        rows.append(dict(fold=k, n_pos=len(te), AUC=roc_auc_score(y, s),
                         BEDROC=bedroc(y, s), EF1=ef(y, s)))
    d = pd.DataFrame(rows)
    return d, ncl


def cross_transfer(pfps, ref_idx, q_idx, bg_fps):
    """관문2-b: 배타적 집합 간 직접 전이. 분할 불필요 — 전부 외부 시험."""
    ref = [pfps[i] for i in ref_idx]
    s = np.r_[nn_sim([pfps[i] for i in q_idx], ref), nn_sim(bg_fps, ref)]
    y = np.r_[np.ones(len(q_idx), int), np.zeros(len(bg_fps), int)]
    return dict(n_pos=len(q_idx), AUC=roc_auc_score(y, s), BEDROC=bedroc(y, s),
                EF1=ef(y, s))


# ---- STEP 4. [VT-1] 영역 진단 ---------------------------------------------------------
def domain_diagnosis(ref_mols, lib_smiles):
    """기준물과 라이브러리를 구분하는 분류기를 만든다.

    [VT-1] AUC가 1.0에 가까우면 두 집합이 완전히 다른 화학 공간에 있다는
    뜻이다. 그 상태에서 학습된 판별 모델의 점수는 활성이 아니라
    '학습 영역 닮음'을 반영한다. 그래서 B는 학습 모델을 쓰지 않는다.
    같은 이유로, 이 값이 낮으면 파이프라인 A가 유효할 수 있다.
    """
    rng = np.random.default_rng(SEED)
    smp = rng.choice(lib_smiles, size=min(N_DOMAIN, len(lib_smiles)), replace=False)
    lm = [m for m in (parse(s) for s in smp) if m is not None]

    def fe(ms):
        e = np.vstack([GE.GetCountFingerprintAsNumPy(m) for m in ms])
        f = np.vstack([GF.GetCountFingerprintAsNumPy(m) for m in ms])
        return np.hstack([e, f]).astype(np.float32)

    X = np.vstack([fe(ref_mols), fe(lm)])
    y = np.r_[np.ones(len(ref_mols), int), np.zeros(len(lm), int)]
    i = rng.permutation(len(y))
    X, y = X[i], y[i]
    cut = int(len(y) * 0.7)
    clf = LGBMClassifier(n_estimators=300, learning_rate=0.05, num_leaves=31,
                         class_weight="balanced", random_state=SEED, verbose=-1)
    clf.fit(X[:cut], y[:cut])
    auc = roc_auc_score(y[cut:], clf.predict_proba(X[cut:])[:, 1])

    def halrate(ms):
        return np.mean([any(a.GetSymbol() in ("F", "Cl", "Br", "I")
                            for a in m.GetAtoms()) for m in ms])

    def nps(ms):
        v = []
        for m in ms:
            try:
                v.append(npscorer.scoreMol(m, NPM))
            except Exception:
                pass
        return float(np.median(v)) if v else np.nan

    return dict(domain_AUC=auc, ref_halogen=halrate(ref_mols),
                lib_halogen=halrate(lm), ref_npscore=nps(ref_mols),
                lib_npscore=nps(lm), n_ref=len(ref_mols), n_lib=len(lm))


# ---- STEP 5. 라이브러리 순위 -----------------------------------------------------------
def rank_library(lib, pfps, pgene, psmi, pring, ref_idx, other_sets):
    """최근접 Tanimoto로 줄 세운다. 다른 집합의 유사도는 별도 열로만 — [VT-2]."""
    n = len(lib)
    smain = np.zeros(n, np.float32)
    gmain = np.empty(n, dtype=object)
    rmain = np.empty(n, dtype=object)
    acyc = np.zeros(n, dtype=bool)
    others = {k: np.zeros(n, np.float32) for k in other_sets}
    can = np.empty(n, dtype=object)
    ref_idx = np.asarray(ref_idx)
    for i, smi in enumerate(lib.smiles.to_numpy()):
        m = parse(smi)
        if m is None:
            continue
        can[i] = Chem.MolToSmiles(m)
        v = np.asarray(DataStructs.BulkTanimotoSimilarity(simfp(m), pfps))
        a = int(ref_idx[np.argmax(v[ref_idx])])
        smain[i] = v[a]; gmain[i] = pgene[a]; rmain[i] = psmi[a]
        acyc[i] = (pring[a] == 0)
        for k, ix in other_sets.items():
            if len(ix):
                others[k][i] = v[np.asarray(ix)].max()
        if (i + 1) % 100_000 == 0:
            print(f"    {i+1:,}/{n:,}", flush=True)
    d = lib.copy()
    d["canonical_smiles"] = can
    d["sim_main"] = smain
    d["nearest_target"] = gmain
    d["nearest_ref"] = rmain
    d["ref_is_acyclic"] = acyc
    for k, v in others.items():
        d[f"sim_{k}"] = v
    return d.dropna(subset=["canonical_smiles"])


# ---- STEP 6. 중복 접기 + 인공물 표시 -------------------------------------------------
def dedup_and_flag(d, pos_blocks, head=60_000):
    """DB 간 중복과 변형 엔트리를 InChIKey 첫 블록으로 접는다.

    접지 않으면 상위 100개의 고유 골격이 32개뿐인 사태가 난다
    (한 골격이 73개 엔트리를 차지한 실측 사례).
    """
    d = d.sort_values("sim_main", ascending=False).reset_index(drop=True)
    blocks = []
    for s in d.canonical_smiles.head(head):
        m = parse(s)
        blocks.append(ik_block(m) if m else None)
    d["ik_block"] = list(blocks) + [None] * (len(d) - len(blocks))

    dup = d.ik_block.isin(pos_blocks) & d.ik_block.notna()
    print(f"    기준물과 같은 골격 {int(dup.sum())}개 제외")
    d = d[~dup].reset_index(drop=True)

    h = d.head(head - 1000).copy()
    g = h.groupby("ik_block", dropna=False)
    h["n_db_entries"] = g["id"].transform("size")
    h["dup_ids"] = h.ik_block.map(g["id"].apply(lambda s: " | ".join(s.astype(str).head(8))))
    ded = pd.concat([h[h.ik_block.notna()].drop_duplicates("ik_block", keep="first"),
                     h[h.ik_block.isna()]], ignore_index=True)
    ded = ded.sort_values("sim_main", ascending=False).reset_index(drop=True)
    ded["rank"] = np.arange(1, len(ded) + 1)
    print(f"    구조 중복 접기: {len(h):,} -> 고유 골격 {len(ded):,}개 "
          f"(한 골격 최다 {int(h.n_db_entries.max())}개)")

    top = ded.head(TOP_ANNOT).copy()
    hal, nsc, mw, ster = [], [], [], []
    CAT = re.compile(r"^(MLS|CID |SPECTRUM|NSC|ZINC|SCHEMBL|BRD-|CHEMBL)|^[0-9]{2,7}-[0-9]{2}-[0-9]$", re.I)
    for s in top.canonical_smiles:
        m = parse(s)
        if m is None:
            hal.append(None); nsc.append(np.nan); mw.append(np.nan); ster.append(None)
            continue
        hal.append(any(a.GetSymbol() in ("F", "Cl", "Br", "I") for a in m.GetAtoms()))
        mw.append(Descriptors.MolWt(m))
        ster.append(Descriptors.RingCount(m) >= 4 and Descriptors.NumAromaticRings(m) <= 1)
        try:
            nsc.append(npscorer.scoreMol(m, NPM))
        except Exception:
            nsc.append(np.nan)
    top["has_halogen"] = hal
    top["np_score"] = nsc
    top["mw"] = mw
    top["steroid_like"] = ster
    if "name" in top.columns:
        top["catalog_id_name"] = top.name.fillna("").astype(str).str.strip().str.match(CAT)
    return top


# ---- 실행 ----------------------------------------------------------------------
if __name__ == "__main__":
    print("=" * 78)
    print(f"파이프라인 B — 대리 패밀리 유사도 순위  |  타깃 {G} ({TARGET['uniprot']})")
    print("적용 논문: van Tilborg 2026 NMI 8:575 · Cockroft 2019 JCIM 59:4906")
    print("=" * 78)

    print("\n[STEP 1] 공유 구간 — 천연물 라이브러리")
    lib, np_blocks = build_np_library()
    lib = lib.drop_duplicates("smiles").reset_index(drop=True)
    print(f"  라이브러리 {len(lib):,}개 (SMILES 중복 제거 후)")

    print("\n[STEP 2] 후보 패밀리별 천연물 저해제 수집 + 관문1")
    fam = {}
    for gene, (acc, cid) in CANDIDATE_FAMILIES.items():
        c = fetch_family_np(gene, cid, np_blocks)
        ok = len(c) >= GATE1_MIN_NP
        print(f"  {gene:9s} 천연물 <={POTENT_NM:.0f}nM  {len(c):3d}종  "
              f"{'통과' if ok else '탈락 (관문1)'}")
        if len(c):
            fam[gene] = c
    passed1 = [g for g, c in fam.items() if len(c) >= GATE1_MIN_NP]
    if not passed1:
        sys.exit("관문1을 통과한 패밀리가 없습니다. CANDIDATE_FAMILIES를 넓히세요")

    allpos = pd.concat([fam[g] for g in passed1], ignore_index=True)
    allpos = allpos.drop_duplicates("canonical_smiles").reset_index(drop=True)
    pmols, pgene, psmi, pring = [], [], [], []
    for s, g in zip(allpos.canonical_smiles, allpos.gene):
        m = parse(s)
        if m is None:
            continue
        pmols.append(m); pgene.append(g); psmi.append(Chem.MolToSmiles(m))
        pring.append(Descriptors.RingCount(m))
    pgene = np.array(pgene)
    pfps = [simfp(m) for m in pmols]
    bitfps = [GSIM.GetFingerprint(m) for m in pmols]
    print(f"  관문1 통과 {len(passed1)}개 패밀리, 기준물 후보 {len(pmols)}종")

    rng = np.random.default_rng(SEED + 7)
    bgs = rng.choice(lib.smiles.to_numpy(),
                     size=min(N_BG * 2, len(lib)), replace=False)
    bg_mols, pos_can = [], set(psmi)
    for s in bgs:
        if len(bg_mols) >= N_BG:
            break
        m = parse(s)
        if m is not None and Chem.MolToSmiles(m) not in pos_can:
            bg_mols.append(m)
    bg_fps = [simfp(m) for m in bg_mols]
    print(f"  검증 배경 {len(bg_fps):,}개")

    print("\n[STEP 3] 관문2 — 자기 회수 + 배타적 집합 간 전이  [CK-1][CK-3]")
    gate_rows = []
    sets = {g: np.where(pgene == g)[0] for g in passed1}
    for g, ix in sets.items():
        d, ncl = self_recovery(pfps, bitfps, ix, bg_fps)
        if d.empty:
            continue
        r = dict(시험="자기회수", 집합=g, n_ref=len(ix), n_clusters=ncl,
                 AUC=d.AUC.mean(), AUC_sd=d.AUC.std(), BEDROC=d.BEDROC.mean(),
                 EF1=d.EF1.mean())
        gate_rows.append(r)
        print(f"  [{g:9s}] 군집 {ncl:2d}개  AUC {r['AUC']:.3f}+-{r['AUC_sd']:.3f}  "
              f"BEDROC {r['BEDROC']:.3f}  EF1% {r['EF1']:5.1f}x")

    best = max(gate_rows, key=lambda r: (r["EF1"], r["AUC"]))["집합"]
    print(f"\n  자기 회수 최고 집합: {best}  -> 이 집합의 양성을 질의로 삼아 전이 측정")
    q = sets[best]
    for g, ix in sets.items():
        if g == best:
            continue
        r = cross_transfer(pfps, ix, q, bg_fps)
        ok = (r["AUC"] >= GATE2_MIN_AUC) and (r["EF1"] >= GATE2_MIN_EF1)
        gate_rows.append(dict(시험="전이", 집합=f"{g} -> {best}", n_ref=len(ix),
                              n_clusters=np.nan, AUC=r["AUC"], AUC_sd=np.nan,
                              BEDROC=r["BEDROC"], EF1=r["EF1"]))
        print(f"  {g:9s} -> {best:9s}  AUC {r['AUC']:.3f}  BEDROC {r['BEDROC']:.3f}  "
              f"EF1% {r['EF1']:5.1f}x   {'통과' if ok else '탈락 (관문2)'}")

    ref_genes = [best] + [g for g, ix in sets.items() if g != best
                          and (lambda r: r["AUC"] >= GATE2_MIN_AUC
                               and r["EF1"] >= GATE2_MIN_EF1)(
                              cross_transfer(pfps, ix, q, bg_fps))]
    # 같은 패밀리 계열(이름 접두사 공통)은 자기회수 결과로 함께 채택
    pref = re.sub(r"\d+$", "", best)
    ref_genes = sorted(set(ref_genes) | {g for g in passed1 if re.sub(r"\d+$", "", g) == pref})
    ref_idx = np.where(np.isin(pgene, ref_genes))[0]
    print(f"\n  관문2 통과 기준물 집합: {ref_genes}  ({len(ref_idx)}종)")

    print("\n[STEP 4] 관문3 — 섞어서 EF가 오르나")
    base, _ = self_recovery(pfps, bitfps, ref_idx, bg_fps)
    print(f"  채택 집합 {len(ref_idx)}종: AUC {base.AUC.mean():.3f}  "
          f"EF1% {base.EF1.mean():.1f}x")
    sz = rng.choice(len(pmols), size=len(ref_idx), replace=False)
    ctl, _ = self_recovery(pfps, bitfps, sz, bg_fps)
    print(f"  크기보정 대조(무작위 {len(sz)}종): AUC {ctl.AUC.mean():.3f}  "
          f"EF1% {ctl.EF1.mean():.1f}x")
    print(f"  -> 동질성 이득 EF {base.EF1.mean() - ctl.EF1.mean():+.1f}x")
    gate_rows.append(dict(시험="관문3_채택", 집합="+".join(ref_genes), n_ref=len(ref_idx),
                          n_clusters=np.nan, AUC=base.AUC.mean(), AUC_sd=base.AUC.std(),
                          BEDROC=base.BEDROC.mean(), EF1=base.EF1.mean()))
    gate_rows.append(dict(시험="관문3_크기보정대조", 집합="random", n_ref=len(sz),
                          n_clusters=np.nan, AUC=ctl.AUC.mean(), AUC_sd=ctl.AUC.std(),
                          BEDROC=ctl.BEDROC.mean(), EF1=ctl.EF1.mean()))
    os.makedirs("data/reports", exist_ok=True)
    pd.DataFrame(gate_rows).to_csv(f"data/reports/{STAMP}_{G}_gate_results.csv",
                                   index=False, encoding="utf-8-sig")

    print("\n[STEP 5] [VT-1] 영역 진단 — 기준물과 라이브러리가 같은 공간인가")
    dg = domain_diagnosis([pmols[i] for i in ref_idx], lib.smiles.to_numpy())
    print(f"  영역 분류 AUC {dg['domain_AUC']:.4f}")
    print(f"  할로겐 보유율  기준물 {dg['ref_halogen']*100:.1f}%  "
          f"라이브러리 {dg['lib_halogen']*100:.1f}%")
    print(f"  NP-likeness   기준물 {dg['ref_npscore']:+.2f}  "
          f"라이브러리 {dg['lib_npscore']:+.2f}")
    if dg["domain_AUC"] > 0.99:
        print("  >> 경고: 두 집합이 완전히 갈린다. 유사도 값의 절대 크기를 믿지 말고")
        print("           순위로만 쓰고, 도킹 등 독립 검증을 반드시 붙여라.")
    pd.DataFrame([dg]).to_csv(f"data/reports/{STAMP}_{G}_domain_diag.csv",
                              index=False, encoding="utf-8-sig")

    print("\n[STEP 6] 라이브러리 순위")
    other = {g: sets[g] for g in passed1 if g not in ref_genes}
    ranked = rank_library(lib, pfps, pgene, psmi, pring, ref_idx, other)

    print("\n[STEP 7] 구조 중복 접기 + 인공물 표시")
    pos_blocks = {b for b in (ik_block(m) for m in pmols) if b}
    top = dedup_and_flag(ranked, pos_blocks)

    keep, seen = [], {}
    for _, r in top.iterrows():
        k = r["nearest_ref"]
        if seen.get(k, 0) >= PER_REF_CAP:
            continue
        seen[k] = seen.get(k, 0) + 1
        keep.append(r)
    div = pd.DataFrame(keep).reset_index(drop=True)
    div["diverse_rank"] = np.arange(1, len(div) + 1)

    os.makedirs("data/screening", exist_ok=True)
    top.to_csv(f"data/screening/{STAMP}_{G}_simrank.csv", index=False,
               encoding="utf-8-sig")
    with pd.ExcelWriter(f"data/screening/{STAMP}_{G}_simrank_top.xlsx",
                        engine="openpyxl") as w:
        top.head(100).to_excel(w, sheet_name="top100", index=False)
        div.head(100).to_excel(w, sheet_name=f"다양성(기준물당{PER_REF_CAP})", index=False)
        top[~top.ref_is_acyclic].head(100).to_excel(w, sheet_name="고리형기준물만", index=False)
        if "steroid_like" in top.columns:
            top[~top.steroid_like.fillna(False)].head(100).to_excel(
                w, sheet_name="비스테로이드", index=False)
        for g in ref_genes:
            s = top[top.nearest_target == g]
            if len(s):
                s.head(50).to_excel(w, sheet_name=f"{g}_기준"[:31], index=False)

    print("\n" + "=" * 78)
    print("완료")
    print("=" * 78)
    h = top.head(100)
    print(f"  기준물 {len(ref_idx)}종 ({'+'.join(ref_genes)})")
    print(f"  검증  AUC {base.AUC.mean():.3f}  BEDROC {base.BEDROC.mean():.3f}  "
          f"EF1% {base.EF1.mean():.1f}x   [{NFOLD}겹 군집 분할]")
    print(f"  영역 분류 AUC {dg['domain_AUC']:.4f}")
    print(f"  상위 100: 유사도 {h.sim_main.iloc[0]:.3f}~{h.sim_main.iloc[-1]:.3f}  "
          f"할로겐 {h.has_halogen.mean()*100:.1f}%  NP {h.np_score.median():+.2f}")
    print(f"            서로 다른 기준물 {h.nearest_ref.nunique()}종 / {len(ref_idx)}")
    if "steroid_like" in h.columns:
        print(f"            스테로이드형 {int(h.steroid_like.fillna(False).sum())}개")
    print(f"\n  순위  data/screening/{STAMP}_{G}_simrank.csv")
    print(f"  시트  data/screening/{STAMP}_{G}_simrank_top.xlsx")
    print(f"  관문  data/reports/{STAMP}_{G}_gate_results.csv")
    print(f"  진단  data/reports/{STAMP}_{G}_domain_diag.csv")
    print(f"\n  [VT-2] 축을 곱하지 않았다. sim_main / sim_<다른집합> / 인공물 표시가")
    print("         각각 별도 열이다. 하나의 점수로 합치지 마라.")
    print(f"  [CK-4] 절대 커트라인 없음. 상위 {TOP_ANNOT:,}개는 보기 위한 절단이다.")
    print(f"\n  [미검증] 이 순위는 '{'+'.join(ref_genes)} 저해 천연물과의 유사성'이고")
    print(f"           '{G} 활성'이 아니다. 도킹 또는 효소 assay로 확인해야 한다.")
