# -*- coding: utf-8 -*-
"""기준물 확보 — 17베타-HSD 1/2/3 천연물 저해제를 세 DB에서 모은다.

왜:
  현재 기준물 22개는 ChEMBL 단독 수집이고, 그중 쿠마린 SAR 시리즈가 8개,
  스테로이드 기질 유사체가 4개다. 독립적인 계열은 8~10개 수준이다.
  이게 지금 파이프라인의 가장 큰 제약이다 — 모델이 아니라 기준물이 병목이다.

소스 3종:
  ChEMBL     기존(27번)과 같은 쿼리. 비교 기준선.
  PubChem BioAssay  target/accession/<UniProt>/aids -> AID별 concise CSV.
                    ChEMBL이 수집하지 않는 특허·논문 유래 assay가 들어 있다.
  BindingDB  rest/getLigandsByUniprots. 결합상수(Ki/Kd) 비중이 높다.

활성 기준을 두 개로 나눠 센다:
  <= 1 uM   현재 기준 (27번의 POTENT_NM)
  <= 10 uM  프로젝트가 HSD17B13 라벨에 쓰는 기준과 동일
  유사도 검색의 기준물은 '포켓에 들어간다'는 증거면 충분하므로 10 uM도
  정보가 있다. 다만 섞으면 세기 분포가 달라지니 따로 보고한다.

천연물 판정은 26번에서 고친 방식 그대로 — NP-likeness 점수가 아니라
COCONUT/NPASS/FooDB의 InChIKey 첫 블록 대조다. (점수로 판정하면 할로겐화
합성 스테로이드가 천연물로 집계된다)

HSD17B13 자신(Q7Z5P4)도 같이 조회한다. ChEMBL에는 천연물 활성이 0개였는데
PubChem/BindingDB에 있는지 확인한다 — 있으면 대리 타깃이 필요 없어진다.

출력:
  data/interim/261201_refexpand_raw.csv        수집 원본(출처·활성종류 포함)
  data/processed/261201_refset_expanded.csv    천연물만, 화합물 단위 중복 제거
  data/reports/261201_refexpand_summary.csv    소스별·유전자별 집계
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
import requests
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

KEYCACHE = "data/interim/261124_np_keyblocks.txt"
OUT_RAW = "data/interim/261201_refexpand_raw.csv"
OUT_SET = "data/processed/261201_refset_expanded.csv"
OUT_SUM = "data/reports/261201_refexpand_summary.csv"

CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
BDB = "https://bindingdb.org/rest/getLigandsByUniprots"
UA = {"User-Agent": "research-script/1.0"}
PAUSE = 0.25
TYPES = {"IC50", "Ki", "Kd", "EC50"}

TARGETS = {
    "HSD17B1":  ("P14061", "CHEMBL3181"),
    "HSD17B2":  ("P37059", "CHEMBL2789"),
    "HSD17B3":  ("P37058", "CHEMBL4234"),
    "HSD17B13": ("Q7Z5P4", "CHEMBL5305042"),   # 본 타깃 — 천연물 있나 확인
}


def get(url, params=None, timeout=90, tries=4, text=False):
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


# ---- 천연물 골격 블록 ---------------------------------------------------------------
with open(KEYCACHE, encoding="utf-8") as f:
    NP_BLOCKS = {ln.strip() for ln in f if ln.strip()}
print(f"천연물 골격 블록 {len(NP_BLOCKS):,}종 (COCONUT/NPASS/FooDB)")


def ik_block(smi):
    m = Chem.MolFromSmiles(str(smi))
    if m is None:
        return None, None
    try:
        return Chem.MolToInchiKey(m).split("-")[0], Chem.MolToSmiles(m)
    except Exception:
        return None, None


# ---- 1. ChEMBL -----------------------------------------------------------------
def from_chembl(tid):
    rows, off = [], 0
    while True:
        p = {"target_chembl_id": tid, "standard_type__in": ",".join(TYPES),
             "assay_type": "B", "standard_units": "nM",
             "standard_value__isnull": "false", "limit": 1000, "offset": off,
             "format": "json",
             "only": ("molecule_chembl_id,canonical_smiles,standard_value,"
                      "standard_relation,standard_type")}
        r = get(f"{CHEMBL}/activity", p)
        if r is None:
            break
        j = r.json()
        rows.extend(j.get("activities", []))
        tot = j.get("page_meta", {}).get("total_count", 0)
        off += 1000
        if off >= tot:
            break
        time.sleep(PAUSE)
    if not rows:
        return pd.DataFrame()
    d = pd.DataFrame(rows)
    d["value_nM"] = pd.to_numeric(d["standard_value"], errors="coerce")
    d = d[d["standard_relation"].fillna("=") == "="]
    d = d.dropna(subset=["value_nM", "canonical_smiles"])
    return pd.DataFrame({"smiles": d.canonical_smiles, "value_nM": d.value_nM,
                         "act_type": d.standard_type, "src_id": d.molecule_chembl_id,
                         "source": "ChEMBL"})


# ---- 2. PubChem BioAssay ---------------------------------------------------------
def from_pubchem(acc):
    txt = get(f"{PUBCHEM}/assay/target/accession/{acc}/aids/TXT", text=True)
    if not txt:
        return pd.DataFrame()
    aids = [a.strip() for a in txt.split() if a.strip().isdigit()]
    print(f"    AID {len(aids)}건 조회 중", end="", flush=True)
    frames = []
    for i, aid in enumerate(aids):
        c = get(f"{PUBCHEM}/assay/aid/{aid}/concise/CSV", text=True, tries=2, timeout=60)
        if c:
            try:
                frames.append(pd.read_csv(io.StringIO(c), low_memory=False))
            except Exception:
                pass
        if (i + 1) % 40 == 0:
            print(".", end="", flush=True)
        time.sleep(0.22)      # PubChem 권장: 5 req/s 이하
    print()
    if not frames:
        return pd.DataFrame()
    d = pd.concat(frames, ignore_index=True)
    vc = "Activity Value [uM]"
    if vc not in d.columns or "Activity Name" not in d.columns:
        return pd.DataFrame()
    d = d[d["Target Accession"].astype(str).str.upper() == acc.upper()]
    d = d[d["Activity Name"].astype(str).isin(TYPES)]
    d = d[d["Activity Outcome"].astype(str).str.lower() == "active"]
    d["uM"] = pd.to_numeric(d[vc], errors="coerce")
    d = d.dropna(subset=["uM", "CID"])
    d = d[d.uM > 0]
    if d.empty:
        return pd.DataFrame()
    cids = sorted({int(c) for c in d.CID.dropna()})
    print(f"    활성 레코드 {len(d):,}건 / 고유 CID {len(cids):,} -> SMILES 조회")
    smi = {}
    for k in range(0, len(cids), 100):
        blk = ",".join(str(c) for c in cids[k:k + 100])
        t = get(f"{PUBCHEM}/compound/cid/{blk}/property/SMILES,CanonicalSMILES/CSV",
                text=True, tries=3, timeout=90)
        if not t:
            continue
        try:
            p = pd.read_csv(io.StringIO(t))
            col = next((c for c in ("SMILES", "CanonicalSMILES", "ConnectivitySMILES")
                        if c in p.columns), None)
            if col:
                smi.update(dict(zip(p.CID.astype(int), p[col].astype(str))))
        except Exception:
            pass
        time.sleep(0.22)
    d["smiles"] = d.CID.astype(int).map(smi)
    d = d.dropna(subset=["smiles"])
    return pd.DataFrame({"smiles": d.smiles, "value_nM": d.uM * 1000.0,
                         "act_type": d["Activity Name"],
                         "src_id": "CID" + d.CID.astype(int).astype(str),
                         "source": "PubChem"})


# ---- 3. BindingDB ----------------------------------------------------------------
def from_bindingdb(acc):
    r = get(BDB, {"uniprot": acc, "code": 0, "response": "application/json"},
            timeout=180, tries=3)
    if r is None:
        return pd.DataFrame()
    try:
        j = r.json()
    except Exception:
        return pd.DataFrame()
    aff = None
    for v in j.values():
        if isinstance(v, dict) and "affinities" in v:
            aff = v["affinities"]
            break
    if not aff:
        return pd.DataFrame()
    d = pd.DataFrame(aff)
    scol = next((c for c in ("smile", "smiles", "SMILES") if c in d.columns), None)
    acol = next((c for c in ("affinity", "affinity_value") if c in d.columns), None)
    if not scol or not acol:
        return pd.DataFrame()
    d["v"] = pd.to_numeric(d[acol].astype(str).str.replace(r"[<>=~ ]", "", regex=True),
                           errors="coerce")
    # BindingDB affinity는 nM 단위
    d = d.dropna(subset=["v", scol])
    d = d[d.v > 0]
    at = d["affinity_type"] if "affinity_type" in d.columns else "BindingDB"
    return pd.DataFrame({"smiles": d[scol], "value_nM": d.v, "act_type": at,
                         "src_id": "BDB" + d.get("monomerid", pd.Series(
                             range(len(d)))).astype(str), "source": "BindingDB"})


# ---- 수집 -----------------------------------------------------------------------
frames = []
for gene, (acc, tid) in TARGETS.items():
    print(f"\n{'=' * 78}\n{gene}  (UniProt {acc} / {tid})\n{'=' * 78}")
    for nm, fn, arg in (("ChEMBL", from_chembl, tid),
                        ("PubChem", from_pubchem, acc),
                        ("BindingDB", from_bindingdb, acc)):
        try:
            d = fn(arg)
        except Exception as e:
            print(f"  {nm:10s} 실패: {type(e).__name__}: {e}")
            continue
        if d is None or d.empty:
            print(f"  {nm:10s} 레코드 0")
            continue
        d["gene"] = gene
        frames.append(d)
        print(f"  {nm:10s} 레코드 {len(d):,}건")

raw = pd.concat(frames, ignore_index=True)
os.makedirs(os.path.dirname(OUT_RAW), exist_ok=True)
raw.to_csv(OUT_RAW, index=False, encoding="utf-8-sig")
print(f"\n수집 원본 {len(raw):,}건 -> {OUT_RAW}")

# ---- 구조 정규화 + 천연물 판정 -------------------------------------------------------
print("\nInChIKey 계산 중")
uniq = raw.drop_duplicates("smiles")[["smiles"]].copy()
blk, can = [], []
for s in uniq.smiles:
    b, c = ik_block(s)
    blk.append(b); can.append(c)
uniq["ik_block"] = blk
uniq["canonical_smiles"] = can
uniq = uniq.dropna(subset=["ik_block"])
raw = raw.merge(uniq, on="smiles", how="inner")
raw["is_np"] = raw.ik_block.isin(NP_BLOCKS)
print(f"  구조 해석 성공 {raw.ik_block.nunique():,}종 / 천연물 "
      f"{raw[raw.is_np].ik_block.nunique():,}종")

# ---- 화합물 단위 집계 ------------------------------------------------------------
comp = (raw.groupby(["gene", "ik_block"])
           .agg(canonical_smiles=("canonical_smiles", "first"),
                value_nM=("value_nM", "median"),
                n_records=("value_nM", "size"),
                sources=("source", lambda s: "|".join(sorted(set(s)))),
                act_types=("act_type", lambda s: "|".join(sorted(set(map(str, s))))),
                is_np=("is_np", "first"))
           .reset_index())
npset = comp[comp.is_np].copy()
npset["potent_1uM"] = (npset.value_nM <= 1000).astype(int)
npset["potent_10uM"] = (npset.value_nM <= 10000).astype(int)
os.makedirs(os.path.dirname(OUT_SET), exist_ok=True)
npset.sort_values(["gene", "value_nM"]).to_csv(OUT_SET, index=False,
                                               encoding="utf-8-sig")

# ---- 집계 ----------------------------------------------------------------------
print("\n" + "=" * 78)
print("천연물 기준물 — 유전자별")
print("=" * 78)
rows = []
for g, s in npset.groupby("gene"):
    r = {"gene": g, "천연물_전체": len(s),
         "1uM이하": int(s.potent_1uM.sum()), "10uM이하": int(s.potent_10uM.sum()),
         "ChEMBL포함": int(s.sources.str.contains("ChEMBL").sum()),
         "PubChem포함": int(s.sources.str.contains("PubChem").sum()),
         "BindingDB포함": int(s.sources.str.contains("BindingDB").sum())}
    rows.append(r)
    print(f"  {g:9s} 천연물 {r['천연물_전체']:4d}종 | <=1uM {r['1uM이하']:3d} | "
          f"<=10uM {r['10uM이하']:3d} | 출처 C{r['ChEMBL포함']} P{r['PubChem포함']} "
          f"B{r['BindingDB포함']}")
sm = pd.DataFrame(rows)
os.makedirs(os.path.dirname(OUT_SUM), exist_ok=True)
sm.to_csv(OUT_SUM, index=False, encoding="utf-8-sig")

print("\n" + "=" * 78)
print("17bHSD 1/2/3 합계 (유전자 중복 제거 후 고유 분자)")
print("=" * 78)
t = npset[npset.gene != "HSD17B13"]
for col, lab in (("potent_1uM", "<= 1 uM"), ("potent_10uM", "<= 10 uM")):
    u = t[t[col] == 1].ik_block.nunique()
    print(f"  {lab:9s} 고유 분자 {u:3d}종   (현재 기준물 22종)")
h13 = npset[npset.gene == "HSD17B13"]
print(f"\n  HSD17B13 자신의 천연물: {len(h13)}종 "
      f"(<=1uM {int(h13.potent_1uM.sum()) if len(h13) else 0}, "
      f"<=10uM {int(h13.potent_10uM.sum()) if len(h13) else 0})")
if len(h13):
    print(h13[["canonical_smiles", "value_nM", "sources", "act_types"]].to_string(index=False))

print(f"\n저장 -> {OUT_SET}")
print(f"저장 -> {OUT_SUM}")
