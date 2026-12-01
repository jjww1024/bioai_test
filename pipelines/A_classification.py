# -*- coding: utf-8 -*-
"""파이프라인 A — 분류 모델 (타깃 교체 가능)

무엇을 하는가:
  본 타깃의 활성/비활성 실측 데이터로 분류 모델을 학습하고, 그 모델로
  천연물 라이브러리를 채점해 순위를 매긴다.

적용한 논문: Cockroft, Cheng & Fuchs (2019) J Chem Inf Model 59(11):4906-4920
             doi 10.1021/acs.jcim.9b00489 · PMC7291623 · STarFish
             (이 파이프라인에는 이 논문 하나만 적용돼 있다)

Cockroft에서 가져온 것 — 코드에 [CK] 표시:
  [CK-1] 군집 분할. 무작위 분할은 유사체가 학습/시험 양쪽에 들어가 성능을
         부풀린다. Butina 군집(Tanimoto 거리 0.4)으로 나눈다.
  [CK-2] decoy 없는 벤치마크. decoy를 섞은 시험셋은 포화된다(실측 AUC
         0.997~0.999, BEDROC 1.000). 성능은 실측 비활성만으로 보고한다.
         decoy는 학습의 불균형 해소에만 쓴다.
  [CK-3] 조기 인식 지표. 정확도·MCC가 아니라 BEDROC(alpha=20)과 EF 1%로
         보고한다. 실제로 실험하는 건 목록 맨 위뿐이다.
  [CK-4] 절대 확률 커트라인 금지 (논문 Figure 9). 'prob >= 0.5'로 자르지
         않는다. 천연물은 점수가 구조적으로 낮아 통째로 날아간다. 순위만 쓴다.
  [CK-5] 라벨 노이즈 제거. 같은 분자의 보고값이 100배(2 log) 이상 어긋나면
         라벨 자체가 미지이므로 제외한다. 정상 assay 간 편차는 ~0.5 log다.

언제 이 파이프라인을 쓰는가:
  본 타깃에 실측 활성/비활성이 수백 개 이상 있고, 찾으려는 화학 공간이
  학습 데이터와 같은 공간일 때. 학습 데이터가 전부 합성 의약화학이고
  찾으려는 게 천연물이면 전이가 막힌다 — 그때는 파이프라인 B를 쓴다.
  판단 근거는 '영역 분류 AUC'이고, 그 측정은 B에 들어 있다.

HSD17B13에서의 실측 결과 (이 파이프라인의 한계):
  군집 분할 실측 벤치마크   AUC 0.895
  천연물 외부 시험          AUC 0.553   <- 거의 무작위
  학습셋 대 천연물 영역 분류 AUC 1.0000  <- 완전히 갈림
  할로겐 보유율 학습 92.5% 대 천연물 6.4%
  -> HSD17B13에 대해서는 이 파이프라인을 폐기하고 B로 전환했다.
     다른 타깃(학습 데이터에 천연물이 섞여 있는 타깃)에서는 유효할 수 있다.

타깃 교체 방법: 아래 TARGET 한 블록만 바꾼다.

출력:
  data/models/<STAMP>_<gene>_clf.pkl
  data/reports/<STAMP>_<gene>_clf_eval.csv
  data/screening/<STAMP>_<gene>_clf_ranked.csv.gz
"""
import sys
try:
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
except Exception:
    pass

import io
import os
import time
import pickle
import datetime
import requests
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator as rfg, Descriptors, Crippen
from rdkit.ML.Cluster import Butina
from rdkit.ML.Scoring import Scoring
from sklearn.metrics import roc_auc_score
from lightgbm import LGBMClassifier

RDLogger.DisableLog("rdApp.*")

# ============================================================================
# 설정 — 타깃을 바꿀 때 이 블록만 수정한다
# ============================================================================
TARGET = dict(
    gene="HSD17B13",
    chembl_id="CHEMBL5305042",
    uniprot="Q7Z5P4",
)

ACTIVE_NM = 10_000.0        # <= 10 uM = 활성
INACTIVE_NM = 20_000.0      # >= 20 uM = 비활성. 사이 구간은 제거(라벨 불명확)
CONFLICT_FOLD = 100.0       # [CK-5] 같은 분자 보고값이 이 배수 이상 어긋나면 제외
DECOY_RATIO = 1.0           # 실측 비활성 1개당 decoy 몇 개 (불균형 해소용)
DECOY_MAX_TANIMOTO = 0.35   # decoy가 활성과 이 이상 닮으면 제외 (DUD-E 기준)
BUTINA_CUTOFF = 0.4         # [CK-1] 군집 분할 거리 임계
NFOLD = 5
TOP_REPORT = 3000           # 스크리닝 상위 몇 개를 주석 달아 저장하나
SEED = 42

NP_LIBS = [  # (이름, 경로, 구분자, id열, smiles열)
    ("COCONUT", "data/raw/coconut_csv-09-2026.csv", ",", "identifier", "canonical_smiles"),
    ("NPASS", "data/raw/NPASSv2.0_download_naturalProducts_structureInfo.txt", "\t", "np_id", "SMILES"),
]
DECOY_POOL = NP_LIBS        # decoy를 뽑을 풀. 외부 decoy 파일이 있으면 교체
STAMP = datetime.date.today().strftime("%y%m%d")
G = TARGET["gene"]

CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
BDB = "https://bindingdb.org/rest/getLigandsByUniprots"
UA = {"User-Agent": "research-script/1.0"}
TYPES = {"IC50", "Ki", "Kd", "EC50"}

inv = rfg.GetMorganFeatureAtomInvGen()
GE = rfg.GetMorganGenerator(radius=2, fpSize=1024)
GF = rfg.GetMorganGenerator(radius=2, fpSize=1024, atomInvariantsGenerator=inv)
GSIM = rfg.GetMorganGenerator(radius=2, fpSize=2048)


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


def parse(smi):
    return Chem.MolFromSmiles(str(smi))


def ik_block(m):
    try:
        return Chem.MolToInchiKey(m).split("-")[0]
    except Exception:
        return None


def feats(mols):
    """ECFP4 + FCFP4 카운트 지문.

    카운트를 쓰는 이유: 비트 지문은 반복 구조를 세지 않아 사슬 길이가 다른
    지방산이 전부 Tanimoto 1.0이 된다(C18 대 C22 실측 1.000 -> 카운트 0.826).
    """
    e = np.vstack([GE.GetCountFingerprintAsNumPy(m) for m in mols])
    f = np.vstack([GF.GetCountFingerprintAsNumPy(m) for m in mols])
    return np.hstack([e, f]).astype(np.float32)


def bedroc(y, s, alpha=20.0):
    """[CK-3] 조기 인식 지표."""
    o = np.argsort(-np.asarray(s))
    return Scoring.CalcBEDROC([[int(v)] for v in np.asarray(y)[o]], 0, alpha)


def ef(y, s, frac=0.01):
    """[CK-3] 상위 frac에 활성이 몇 배 모였나."""
    y = np.asarray(y)
    k = max(int(round(len(y) * frac)), 1)
    o = np.argsort(-np.asarray(s))[:k]
    return y[o].mean() / y.mean()


def props(m):
    return dict(mw=Descriptors.MolWt(m), logp=Crippen.MolLogP(m),
                hbd=Descriptors.NumHDonors(m), hba=Descriptors.NumHAcceptors(m),
                rot=Descriptors.NumRotatableBonds(m),
                hal=int(any(a.GetSymbol() in ("F", "Cl", "Br", "I") for a in m.GetAtoms())))


# ---- 1. 데이터 수집 ---------------------------------------------------------------
def collect():
    """ChEMBL + PubChem BioAssay + BindingDB에서 활성 기록을 모은다."""
    out = []

    off = 0
    rows = []
    while True:
        p = {"target_chembl_id": TARGET["chembl_id"],
             "standard_type__in": ",".join(TYPES), "assay_type": "B",
             "standard_units": "nM", "standard_value__isnull": "false",
             "limit": 1000, "offset": off, "format": "json",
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
    if rows:
        d = pd.DataFrame(rows)
        d["v"] = pd.to_numeric(d.standard_value, errors="coerce")
        d = d[d.standard_relation.fillna("=") == "="].dropna(subset=["v", "canonical_smiles"])
        out.append(pd.DataFrame({"smiles": d.canonical_smiles, "value_nM": d.v,
                                 "source": "ChEMBL"}))
    print(f"  ChEMBL    {len(out[-1]) if out else 0:,}건")

    txt = http(f"{PUBCHEM}/assay/target/accession/{TARGET['uniprot']}/aids/TXT", text=True)
    if txt:
        aids = [a for a in txt.split() if a.strip().isdigit()]
        fr = []
        for i, aid in enumerate(aids):
            c = http(f"{PUBCHEM}/assay/aid/{aid}/concise/CSV", text=True, tries=2, timeout=60)
            if c:
                try:
                    fr.append(pd.read_csv(io.StringIO(c), low_memory=False))
                except Exception:
                    pass
            time.sleep(0.22)
        if fr:
            d = pd.concat(fr, ignore_index=True)
            vc = "Activity Value [uM]"
            if vc in d.columns:
                d = d[(d["Target Accession"].astype(str).str.upper() == TARGET["uniprot"].upper())
                      & d["Activity Name"].astype(str).isin(TYPES)]
                d["uM"] = pd.to_numeric(d[vc], errors="coerce")
                d = d.dropna(subset=["uM", "CID"])
                d = d[d.uM > 0]
                cids = sorted({int(c) for c in d.CID})
                smi = {}
                for k in range(0, len(cids), 100):
                    blk = ",".join(str(c) for c in cids[k:k + 100])
                    t = http(f"{PUBCHEM}/compound/cid/{blk}/property/SMILES,CanonicalSMILES/CSV",
                             text=True, tries=3)
                    if t:
                        try:
                            p2 = pd.read_csv(io.StringIO(t))
                            col = next((c for c in ("SMILES", "CanonicalSMILES",
                                                    "ConnectivitySMILES") if c in p2.columns), None)
                            if col:
                                smi.update(dict(zip(p2.CID.astype(int), p2[col].astype(str))))
                        except Exception:
                            pass
                    time.sleep(0.22)
                d["smiles"] = d.CID.astype(int).map(smi)
                d = d.dropna(subset=["smiles"])
                out.append(pd.DataFrame({"smiles": d.smiles, "value_nM": d.uM * 1000.0,
                                         "source": "PubChem"}))
                print(f"  PubChem   {len(d):,}건 (AID {len(aids)}건)")

    r = http(BDB, {"uniprot": TARGET["uniprot"], "code": 0,
                   "response": "application/json"}, timeout=180, tries=3)
    if r is not None:
        try:
            j = r.json()
            aff = next((v["affinities"] for v in j.values()
                        if isinstance(v, dict) and "affinities" in v), None)
            if aff:
                d = pd.DataFrame(aff)
                sc = next((c for c in ("smile", "smiles") if c in d.columns), None)
                ac = next((c for c in ("affinity", "affinity_value") if c in d.columns), None)
                if sc and ac:
                    d["v"] = pd.to_numeric(
                        d[ac].astype(str).str.replace(r"[<>=~ ]", "", regex=True),
                        errors="coerce")
                    d = d.dropna(subset=["v", sc])
                    d = d[d.v > 0]
                    out.append(pd.DataFrame({"smiles": d[sc], "value_nM": d.v,
                                             "source": "BindingDB"}))
                    print(f"  BindingDB {len(d):,}건")
        except Exception:
            pass
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


# ---- 2. 정제 + 라벨 ([CK-5] 적용) ---------------------------------------------------
def curate(raw):
    """구조 정규화, 화합물 단위 집계, 충돌 제거, 라벨 부여."""
    recs = []
    for smi, v, src in zip(raw.smiles, raw.value_nM, raw.source):
        m = parse(smi)
        if m is None:
            continue
        b = ik_block(m)
        if b is None:
            continue
        recs.append((b, Chem.MolToSmiles(m), float(v), src))
    d = pd.DataFrame(recs, columns=["ik_block", "canonical_smiles", "value_nM", "source"])
    print(f"  구조 해석 {len(d):,}건 / 고유 골격 {d.ik_block.nunique():,}종")

    # [CK-5] 같은 분자의 보고값이 CONFLICT_FOLD배 이상 어긋나면 라벨이 미지다
    g = d.groupby("ik_block").value_nM
    spread = g.max() / g.min()
    bad = set(spread[spread >= CONFLICT_FOLD].index)
    print(f"  [CK-5] 보고값 {CONFLICT_FOLD:.0f}배 이상 충돌 {len(bad):,}종 제외")
    d = d[~d.ik_block.isin(bad)]

    comp = (d.groupby("ik_block")
             .agg(canonical_smiles=("canonical_smiles", "first"),
                  value_nM=("value_nM", "median"), n_records=("value_nM", "size"),
                  sources=("source", lambda s: "|".join(sorted(set(s)))))
             .reset_index())
    comp["label"] = np.where(comp.value_nM <= ACTIVE_NM, 1,
                             np.where(comp.value_nM >= INACTIVE_NM, 0, -1))
    mid = int((comp.label == -1).sum())
    comp = comp[comp.label >= 0].reset_index(drop=True)
    print(f"  라벨: 활성 {int((comp.label == 1).sum()):,} / "
          f"비활성 {int((comp.label == 0).sum()):,}  "
          f"(중간 구간 {mid:,}종 제거)")
    return comp


# ---- 3. 속성 매칭 decoy (학습 불균형 해소 전용) ------------------------------------------
def make_decoys(act_mols, n_want):
    """활성의 물성 분포와 할로겐 보유율을 맞춘 decoy를 풀에서 뽑는다.

    할로겐 비율을 맞추는 이유: 맞추지 않으면 모델이 활성 대신 할로겐을
    학습한다(활성 89% 대 decoy 56%였을 때 실측 비활성 정답률 60%).
    비율을 맞추자 0.87로 올랐다.

    [CK-2] decoy는 학습에만 쓰고 성능 보고에는 쓰지 않는다.
    """
    ap = pd.DataFrame([props(m) for m in act_mols])
    hal_rate = ap.hal.mean()
    afps = [GSIM.GetFingerprint(m) for m in act_mols]
    print(f"  활성 물성: MW {ap.mw.median():.0f} logP {ap.logp.median():.1f} "
          f"할로겐 {hal_rate * 100:.1f}%")

    pool = []
    for nm, path, sep, idc, smc in DECOY_POOL:
        if not os.path.exists(path):
            continue
        for ch in pd.read_csv(path, sep=sep, usecols=[smc], chunksize=100_000,
                              low_memory=False, on_bad_lines="skip"):
            pool.extend(ch[smc].dropna().astype(str).tolist())
            if len(pool) > 400_000:
                break
        if len(pool) > 400_000:
            break
    rng = np.random.default_rng(SEED)
    rng.shuffle(pool)
    print(f"  decoy 풀 {len(pool):,}개에서 선별")

    want_hal = int(round(n_want * hal_rate))
    got_hal, got_non, keep = 0, 0, []
    lo, hi = ap.mw.quantile(0.05), ap.mw.quantile(0.95)
    for smi in pool:
        if len(keep) >= n_want:
            break
        m = parse(smi)
        if m is None:
            continue
        p = props(m)
        if not (lo <= p["mw"] <= hi):
            continue
        if p["hal"] and got_hal >= want_hal:
            continue
        if not p["hal"] and got_non >= n_want - want_hal:
            continue
        fp = GSIM.GetFingerprint(m)
        if max(DataStructs.BulkTanimotoSimilarity(fp, afps)) > DECOY_MAX_TANIMOTO:
            continue
        keep.append(Chem.MolToSmiles(m))
        if p["hal"]:
            got_hal += 1
        else:
            got_non += 1
    print(f"  decoy {len(keep):,}개 (할로겐 {got_hal / max(len(keep), 1) * 100:.1f}%, "
          f"목표 {hal_rate * 100:.1f}%)")
    return keep


# ---- 4. [CK-1] 군집 분할 -----------------------------------------------------------
def butina_folds(mols, nfold, cutoff=BUTINA_CUTOFF):
    """Butina 군집으로 겹을 나눈다.

    무작위 분할이면 같은 시리즈 유사체가 학습/시험 양쪽에 들어간다.
    HSD17B13에서 실측: 무작위 분할 시험셋-학습셋 최근접 Tanimoto 0.826,
    Murcko 골격 분할 0.754(부족), Butina 군집 0.636.
    """
    fps = [GSIM.GetFingerprint(m) for m in mols]
    d = []
    for i in range(1, len(fps)):
        d.extend(1.0 - s for s in DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i]))
    cl = Butina.ClusterData(d, len(fps), cutoff, isDistData=True)
    assign = [[] for _ in range(nfold)]
    for c in sorted(cl, key=len, reverse=True):
        assign.sort(key=len)
        assign[0].extend(c)
    print(f"  [CK-1] Butina 군집 {len(cl)}개 -> 겹 크기 {[len(a) for a in assign]}")
    return [([i for i in range(len(mols)) if i not in set(a)], list(a)) for a in assign]


# ---- 5. 학습 + [CK-2][CK-3] 평가 -----------------------------------------------------
def train_eval(comp, decoy_smiles):
    """군집 분할 교차검증. 성능은 실측 비활성만으로 보고한다."""
    amols = [parse(s) for s in comp[comp.label == 1].canonical_smiles]
    imols = [parse(s) for s in comp[comp.label == 0].canonical_smiles]
    amols = [m for m in amols if m]
    imols = [m for m in imols if m]
    dmols = [m for m in (parse(s) for s in decoy_smiles) if m]

    real = amols + imols
    yreal = np.r_[np.ones(len(amols), int), np.zeros(len(imols), int)]
    Xd = feats(dmols) if dmols else np.empty((0, 2048), np.float32)

    rows = []
    for k, (tr, te) in enumerate(butina_folds(real, NFOLD), 1):
        Xtr = feats([real[i] for i in tr])
        ytr = yreal[tr]
        # decoy는 학습 쪽 음성 보강에만 — [CK-2]
        if len(Xd):
            Xtr = np.vstack([Xtr, Xd])
            ytr = np.r_[ytr, np.zeros(len(Xd), int)]
        clf = LGBMClassifier(n_estimators=400, learning_rate=0.05, num_leaves=63,
                             class_weight="balanced", random_state=SEED + k, verbose=-1)
        clf.fit(Xtr, ytr)
        Xte = feats([real[i] for i in te])
        yte = yreal[te]
        s = clf.predict_proba(Xte)[:, 1]
        if len(set(yte)) < 2:
            continue
        rows.append(dict(fold=k, n_test=len(yte), n_pos=int(yte.sum()),
                         AUC=roc_auc_score(yte, s), BEDROC=bedroc(yte, s),
                         EF1=ef(yte, s)))
        print(f"    fold {k}: AUC {rows[-1]['AUC']:.3f}  BEDROC {rows[-1]['BEDROC']:.3f}  "
              f"EF1% {rows[-1]['EF1']:.1f}x  (시험 {len(yte)}개, 활성 {int(yte.sum())})")

    ev = pd.DataFrame(rows)
    print(f"\n  [CK-2][CK-3] decoy 없는 실측 벤치마크 {NFOLD}겹 평균:")
    print(f"    AUC {ev.AUC.mean():.3f}+-{ev.AUC.std():.3f}   "
          f"BEDROC {ev.BEDROC.mean():.3f}   EF1% {ev.EF1.mean():.1f}x")

    Xall = feats(real)
    yall = yreal
    if len(Xd):
        Xall = np.vstack([Xall, Xd])
        yall = np.r_[yall, np.zeros(len(Xd), int)]
    final = LGBMClassifier(n_estimators=600, learning_rate=0.05, num_leaves=63,
                           class_weight="balanced", random_state=SEED, verbose=-1)
    final.fit(Xall, yall)
    return final, ev


# ---- 6. [CK-4] 스크리닝 — 절대 커트라인 없이 순위만 -----------------------------------------
def screen(model):
    """천연물 라이브러리를 채점해 순위를 매긴다.

    [CK-4] Cockroft Figure 9 — 'prob >= 0.5' 같은 절대 기준으로 자르지 않는다.
    천연물 점수는 학습 영역(합성 의약화학)과 멀어 구조적으로 낮게 나오므로,
    자르면 통째로 날아간다. 순위로만 보고한다.
    """
    recs = []
    for nm, path, sep, idc, smc in NP_LIBS:
        if not os.path.exists(path):
            print(f"  (없음) {path}")
            continue
        n = 0
        for ch in pd.read_csv(path, sep=sep, usecols=[idc, smc], chunksize=50_000,
                              low_memory=False, on_bad_lines="skip"):
            ch = ch.dropna(subset=[smc])
            mols, ids = [], []
            for i, s in zip(ch[idc].astype(str), ch[smc].astype(str)):
                m = parse(s)
                if m is not None:
                    mols.append(m); ids.append(i)
            if not mols:
                continue
            p = model.predict_proba(feats(mols))[:, 1]
            recs.append(pd.DataFrame({"source": nm, "id": ids, "prob": p,
                                      "canonical_smiles": [Chem.MolToSmiles(m) for m in mols]}))
            n += len(mols)
        print(f"  {nm:9s} {n:,}개 채점")
    d = pd.concat(recs, ignore_index=True)
    d = d.drop_duplicates("canonical_smiles")
    d = d.sort_values("prob", ascending=False).reset_index(drop=True)
    d["rank"] = np.arange(1, len(d) + 1)
    return d


# ---- 실행 ----------------------------------------------------------------------
if __name__ == "__main__":
    print("=" * 78)
    print(f"파이프라인 A — 분류 모델  |  타깃 {G}  ({TARGET['uniprot']})")
    print("적용 논문: Cockroft, Cheng & Fuchs (2019) J Chem Inf Model 59:4906")
    print("=" * 78)

    print("\n[1/6] 데이터 수집")
    raw = collect()
    if raw.empty:
        sys.exit("수집 실패 — 타깃 ID를 확인하세요")

    print("\n[2/6] 정제 + 라벨")
    comp = curate(raw)
    na, ni = int((comp.label == 1).sum()), int((comp.label == 0).sum())
    if na < 30:
        sys.exit(f"활성 {na}개 — 분류 모델에는 부족합니다. 파이프라인 B를 쓰세요")

    print("\n[3/6] decoy 생성 (학습 불균형 해소 전용)")
    n_decoy = int(round(ni * DECOY_RATIO)) if ni else int(round(na * 0.1))
    amols = [m for m in (parse(s) for s in comp[comp.label == 1].canonical_smiles) if m]
    decoys = make_decoys(amols, n_decoy)

    print("\n[4/6] 군집 분할 교차검증 + 학습")
    model, ev = train_eval(comp, decoys)

    print("\n[5/6] 저장")
    for p in ("data/models", "data/reports", "data/screening"):
        os.makedirs(p, exist_ok=True)
    with open(f"data/models/{STAMP}_{G}_clf.pkl", "wb") as f:
        pickle.dump(dict(model=model, target=TARGET, n_active=na, n_inactive=ni,
                         n_decoy=len(decoys), eval=ev), f)
    ev.to_csv(f"data/reports/{STAMP}_{G}_clf_eval.csv", index=False, encoding="utf-8-sig")

    print("\n[6/6] 천연물 스크리닝")
    ranked = screen(model)
    ranked.to_csv(f"data/screening/{STAMP}_{G}_clf_ranked.csv.gz", index=False,
                  compression="gzip", encoding="utf-8-sig")
    ranked.head(TOP_REPORT).to_csv(
        f"data/screening/{STAMP}_{G}_clf_top{TOP_REPORT}.csv", index=False,
        encoding="utf-8-sig")

    print("\n" + "=" * 78)
    print("완료")
    print("=" * 78)
    print(f"  모델   data/models/{STAMP}_{G}_clf.pkl")
    print(f"  평가   data/reports/{STAMP}_{G}_clf_eval.csv")
    print(f"  순위   data/screening/{STAMP}_{G}_clf_ranked.csv.gz  ({len(ranked):,}개)")
    print(f"\n  [CK-4] 절대 커트라인 없음. 상위 {TOP_REPORT:,}개를 따로 저장했지만")
    print("         이는 보기 편하게 자른 것이고 'prob >= X' 기준이 아니다.")
    print("\n  [다음 할 일] 이 모델을 천연물에 쓰기 전에 파이프라인 B의")
    print("         영역 분류 진단을 먼저 돌려라. 학습셋 대 천연물 영역 AUC가")
    print("         1.0에 가까우면 이 순위는 활성이 아니라 '합성물 닮음'을 재고 있다.")
    print("         HSD17B13에서 실측 1.0000이었고, 그래서 B로 전환했다.")
