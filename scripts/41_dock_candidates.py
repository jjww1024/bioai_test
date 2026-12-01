# -*- coding: utf-8 -*-
"""8G9V 도킹 — 유사도 순위와 독립적인 두 번째 예측.

왜 도킹인가:
  38번에서 확인했듯 리간드 기반 방법으로는 본 타깃 적합성을 측정할 수 없다
  (HSD17B13 실측 분자와 기준물의 최근접 Tanimoto 최대 0.382, 0.4 이상 0종).
  도킹은 HSD17B13 자신의 포켓 구조(8G9V)를 직접 쓰므로 '근연 효소 리간드'
  가정을 거치지 않는다. 두 방법의 약점이 서로 달라 교차 확인이 성립한다.

수용체:
  8G9V (사람 HSD17B13). 재도킹 RMSD 0.84 A로 검증 완료 (통상 기준 < 2.0 A).
  8G89(개 구조)는 RMSD 3.17 A로 실패했으므로 사용하지 않는다.

이 스크립트의 핵심 설계 — 도킹 점수를 믿기 전에 도킹을 검증한다:
  이 프로젝트에서 반복된 실패는 모두 '지표를 검증 없이 믿은 것'이었다.
  AUC 0.998, decoy 벤치마크 BEDROC 1.000, 무작위 분할 EF 57배가 모두 그랬다.
  도킹 점수도 같은 방식으로 틀릴 수 있다. 그래서 도킹 자체의 검증 세트를
  같은 실행에 넣는다.

      hsd13_active     HSD17B13 합성 활성 (IC50 최저 순)      60종
      hsd13_inactive   HSD17B13 실측 비활성 (IC50 >= 20 uM)   60종

  두 집단은 같은 특허 시리즈라 화학 영역이 같다. 도킹이 활성을 비활성보다
  높게 세우지 못하면, 후보들의 도킹 점수도 해석할 근거가 없다.
  이 경우 결과를 '도킹 측정 불가'로 보고하고 끝낸다.

순위 상관 — 유사도 순위가 도킹과 일치하는가:
      cand_top     유사도 순위 1~100 중 실사용 가능분
      band_mid     유사도 순위 1,400~1,600
      band_low     유사도 순위 2,850~3,000
      random_np    무작위 천연물 (순위 무관)
  단조 감소하면 두 독립적 방법이 서로를 지지한다. 평평하면 둘 중 하나
  (또는 둘 다)가 신호를 담고 있지 않다.

실사용 가능분의 정의 (37번 결과 기준):
  비스테로이드 (상위 100의 31%가 스테로이드 — 건강기능식품 적용 불가)
  비할로겐 · 카탈로그 ID 이름 아님 (COCONUT 혼입 합성물 의심분 배제)

출력:
  data/interim/docking_261201/ligands_*.sdf   준비된 리간드
  data/interim/docking_261201/out_*.sdf       포즈
  data/reports/261201_docking_scores.csv      전체 점수
  data/reports/261201_docking_summary.csv     세트별 집계 + 검증 판정
"""
import sys
try:
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
except Exception:
    pass

import os
import re
import glob
import shutil
import subprocess
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors
from rdkit.ML.Scoring import Scoring
from sklearn.metrics import roc_auc_score
from scipy.stats import mannwhitneyu, spearmanr

RDLogger.DisableLog("rdApp.*")

SMINA = r"C:\Users\jjww1\miniconda3\envs\dock\Library\bin\smina.exe"
RECEPTOR = "data/interim/docking_8G9V/receptor/receptor.pdbqt"
REF_LIG = "data/interim/docking_8G9V/receptor/ref_ligand.pdb"
CANDS = "data/screening/261130_hsd17b_candidates.csv"
LIGANDS = "data/processed/261010_curated_ligands.csv"
SCREEN = "data/screening/261124_screen_full_ranked.csv.gz"
WORK = "data/interim/docking_261201"
REPDIR = "data/reports"
SEED = 42
CPU = 14
EXHAUST = 8
NMODES = 9
AUTOBOX_ADD = 4
MAXATOM = 70          # ETKDG가 현실적으로 다루는 상한. 초과분은 제외하고 기록한다

CAT = re.compile(r"^(MLS|CID |SPECTRUM|NSC|ZINC|SCHEMBL|BRD-|CHEMBL)"
                 r"|^[0-9]{2,7}-[0-9]{2}-[0-9]$", re.I)
STEROID = {"Androstane steroids", "Estrane steroids", "Pregnane steroids",
           "Cholestane steroids"}


# ---- 리간드 세트 구성 --------------------------------------------------------------
def usable(d):
    """실사용 가능분 — 스테로이드·할로겐·카탈로그ID 배제."""
    cat = d.name.fillna("").astype(str).str.strip().str.match(CAT)
    ster = d.np_classifier_class.isin(STEROID)
    hal = d.has_halogen.fillna(False).astype(bool)
    return d[~cat & ~ster & ~hal]


print("=" * 78)
print("리간드 세트 구성")
print("=" * 78)
sets = {}

cd = pd.read_csv(CANDS)
u = usable(cd)
sets["cand_top"] = u[u["rank"] <= 100][["id", "canonical_smiles", "rank",
                                        "sim_hsd17b", "np_classifier_class"]]
sets["band_mid"] = u[(u["rank"] >= 1400) & (u["rank"] <= 1600)].head(30)[
    ["id", "canonical_smiles", "rank", "sim_hsd17b", "np_classifier_class"]]
sets["band_low"] = u[(u["rank"] >= 2850) & (u["rank"] <= 3000)].head(30)[
    ["id", "canonical_smiles", "rank", "sim_hsd17b", "np_classifier_class"]]

lig = pd.read_csv(LIGANDS, low_memory=False)
act = lig[lig.label == "active"].head(0)   # 자리만
# 활성은 IC50 정보가 curated_ligands에 없으므로 무작위 표본으로 한다 (편향 방지)
rng = np.random.default_rng(SEED)
a = lig[lig.label == "active"].sample(60, random_state=SEED)
i = lig[lig.label == "inactive"].sample(60, random_state=SEED)
sets["hsd13_active"] = a.assign(id=["ACT%03d" % k for k in range(len(a))],
                                rank=np.nan, sim_hsd17b=np.nan,
                                np_classifier_class="(합성 활성)")[
    ["id", "canonical_smiles", "rank", "sim_hsd17b", "np_classifier_class"]]
sets["hsd13_inactive"] = i.assign(id=["INA%03d" % k for k in range(len(i))],
                                  rank=np.nan, sim_hsd17b=np.nan,
                                  np_classifier_class="(합성 비활성)")[
    ["id", "canonical_smiles", "rank", "sim_hsd17b", "np_classifier_class"]]

scr = pd.read_csv(SCREEN, usecols=["id", "canonical_smiles"], low_memory=False)
top_ids = set(cd.id.astype(str))
rnd = scr[~scr.id.astype(str).isin(top_ids)].sample(80, random_state=SEED + 5)
sets["random_np"] = rnd.assign(rank=np.nan, sim_hsd17b=np.nan,
                               np_classifier_class="(무작위 천연물)").head(60)[
    ["id", "canonical_smiles", "rank", "sim_hsd17b", "np_classifier_class"]]

for k, v in sets.items():
    print(f"  {k:16s} {len(v):4d}종")


# ---- 3D 생성 -----------------------------------------------------------------------
def embed(smi):
    m = Chem.MolFromSmiles(str(smi))
    if m is None:
        return None, "SMILES 해석 실패"
    if m.GetNumHeavyAtoms() > MAXATOM:
        return None, f"중원자 {m.GetNumHeavyAtoms()} > {MAXATOM}"
    m = Chem.AddHs(m)
    p = AllChem.ETKDGv3()
    p.randomSeed = SEED
    if AllChem.EmbedMolecule(m, p) != 0:
        p.useRandomCoords = True
        if AllChem.EmbedMolecule(m, p) != 0:
            return None, "3D 생성 실패"
    try:
        AllChem.MMFFOptimizeMolecule(m, maxIters=500)
    except Exception:
        try:
            AllChem.UFFOptimizeMolecule(m, maxIters=500)
        except Exception:
            pass
    return m, None


os.makedirs(WORK, exist_ok=True)
print("\n" + "=" * 78)
print("3D 구조 생성 (ETKDGv3 + MMFF)")
print("=" * 78)
prepared, skipped = {}, []
for name, df in sets.items():
    path = f"{WORK}/ligands_{name}.sdf"
    w = Chem.SDWriter(path)
    n = 0
    for lid, smi, rk, sim, cls in df.itertuples(index=False):
        m, err = embed(smi)
        if m is None:
            skipped.append(dict(set=name, id=lid, reason=err))
            continue
        m.SetProp("_Name", str(lid))
        m.SetProp("lig_set", name)
        m.SetProp("sim_rank", "" if pd.isna(rk) else str(int(rk)))
        m.SetProp("sim", "" if pd.isna(sim) else f"{sim:.4f}")
        m.SetProp("np_class", str(cls))
        w.write(m)
        n += 1
    w.close()
    prepared[name] = (path, n)
    print(f"  {name:16s} {n:4d}종 준비  (제외 "
          f"{sum(1 for s in skipped if s['set'] == name)}종)")
if skipped:
    pd.DataFrame(skipped).to_csv(f"{WORK}/skipped.csv", index=False,
                                 encoding="utf-8-sig")
    print(f"  제외 전체 {len(skipped)}종 -> {WORK}/skipped.csv")


# ---- 도킹 -------------------------------------------------------------------------
def dock(inp, out, log):
    cmd = [SMINA, "-r", RECEPTOR, "-l", inp,
           "--autobox_ligand", REF_LIG, "--autobox_add", str(AUTOBOX_ADD),
           "-o", out, "--seed", str(SEED), "--cpu", str(CPU),
           "--exhaustiveness", str(EXHAUST), "--num_modes", str(NMODES)]
    with open(log, "w", encoding="utf-8", errors="replace") as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    return r.returncode


print("\n" + "=" * 78)
print(f"도킹 실행 — smina / 8G9V / exhaustiveness {EXHAUST} / cpu {CPU} / seed {SEED}")
print("=" * 78)
if not os.path.exists(RECEPTOR):
    sys.exit(f"수용체 없음: {RECEPTOR}")
for name, (path, n) in prepared.items():
    if n == 0:
        continue
    out = f"{WORK}/out_{name}.sdf"
    log = f"{WORK}/log_{name}.txt"
    print(f"  {name:16s} {n:4d}종 ...", end="", flush=True)
    rc = dock(path, out, log)
    print(f" 완료 (rc={rc})")


# ---- 점수 수집 ----------------------------------------------------------------------
print("\n" + "=" * 78)
print("점수 수집")
print("=" * 78)
rows = []
for name in prepared:
    out = f"{WORK}/out_{name}.sdf"
    if not os.path.exists(out):
        continue
    supp = Chem.SDMolSupplier(out, removeHs=False, sanitize=False)
    best = {}
    for m in supp:
        if m is None:
            continue
        lid = m.GetProp("_Name") if m.HasProp("_Name") else None
        try:
            sc = float(m.GetProp("minimizedAffinity"))
        except Exception:
            try:
                sc = float(m.GetProp("CNNaffinity"))
            except Exception:
                continue
        # 세트 정보는 입력 SDF의 속성이 보존되지 않을 수 있으므로 파일명으로 쓴다
        if lid not in best or sc < best[lid][0]:
            props = {k: m.GetProp(k) for k in ("sim_rank", "sim", "np_class")
                     if m.HasProp(k)}
            best[lid] = (sc, props)
    for lid, (sc, props) in best.items():
        rows.append(dict(lig_set=name, id=lid, affinity=sc,
                         sim_rank=props.get("sim_rank") or np.nan,
                         sim=props.get("sim") or np.nan,
                         np_class=props.get("np_class", "")))
    print(f"  {name:16s} {len(best):4d}종 점수 확보")

if not rows:
    sys.exit("점수가 수집되지 않았다 — 로그를 확인하라")
d = pd.DataFrame(rows)
d["sim_rank"] = pd.to_numeric(d.sim_rank, errors="coerce")
d["sim"] = pd.to_numeric(d.sim, errors="coerce")
os.makedirs(REPDIR, exist_ok=True)
d.to_csv(f"{REPDIR}/261201_docking_scores.csv", index=False, encoding="utf-8-sig")


# ---- 1단계: 도킹 자체의 검증 -----------------------------------------------------------
def bedroc(y, s, alpha=20.0):
    o = np.argsort(-np.asarray(s))
    return Scoring.CalcBEDROC([[int(v)] for v in np.asarray(y)[o]], 0, alpha)


def ef(y, s, frac=0.01):
    y = np.asarray(y)
    k = max(int(round(len(y) * frac)), 1)
    o = np.argsort(-np.asarray(s))[:k]
    return y[o].mean() / y.mean()


print("\n" + "=" * 78)
print("1단계 — 도킹이 이 타깃에서 작동하는가 (HSD17B13 실측 활성 대 비활성)")
print("=" * 78)
A = d[d.lig_set == "hsd13_active"].affinity.to_numpy()
I = d[d.lig_set == "hsd13_inactive"].affinity.to_numpy()
valid = False
if len(A) >= 10 and len(I) >= 10:
    y = np.r_[np.ones(len(A), int), np.zeros(len(I), int)]
    s = -np.r_[A, I]                      # 친화도는 낮을수록 강함 -> 부호 반전
    auc = roc_auc_score(y, s)
    u, p = mannwhitneyu(A, I, alternative="less")   # 활성이 더 낮은(강한) 쪽인가
    print(f"  활성 {len(A)}종 친화도 중앙값 {np.median(A):+.2f} kcal/mol")
    print(f"  비활성 {len(I)}종 친화도 중앙값 {np.median(I):+.2f} kcal/mol")
    print(f"  AUC {auc:.3f}   BEDROC {bedroc(y, s):.3f}   "
          f"EF 1% {ef(y, s):.1f}x   p(Mann-Whitney) {p:.2e}")
    valid = (auc >= 0.60) and (p < 0.05)
    print(f"\n  판정: {'도킹 점수 해석 가능' if valid else '도킹 점수 해석 불가'}"
          f"  (기준 AUC >= 0.60 and p < 0.05)")
    if not valid:
        print("  -> 이 타깃·이 설정에서 도킹은 활성/비활성을 가르지 못한다.")
        print("     후보들의 도킹 점수를 근거로 쓸 수 없다. 2단계는 참고용으로만 본다.")
else:
    print("  검증 세트가 부족하다")

# ---- 2단계: 유사도 순위와 도킹의 일치 ----------------------------------------------------
print("\n" + "=" * 78)
print("2단계 — 유사도 순위와 도킹 점수의 일치 여부")
print("=" * 78)
order = ["cand_top", "band_mid", "band_low", "random_np"]
summ = []
for nm in order + ["hsd13_active", "hsd13_inactive"]:
    v = d[d.lig_set == nm].affinity
    if not len(v):
        continue
    summ.append(dict(세트=nm, n=len(v), 중앙값=v.median(), 평균=v.mean(),
                     최저=v.min(), 상위10퍼센타일=v.quantile(0.10)))
    print(f"  {nm:16s} n={len(v):3d}  중앙값 {v.median():+.2f}  "
          f"평균 {v.mean():+.2f}  최저 {v.min():+.2f}  "
          f"상위10% {v.quantile(0.10):+.2f}")

# 단조성 검정: cand_top > band_mid > band_low > random_np 인가
med = {r["세트"]: r["중앙값"] for r in summ}
have = [n for n in order if n in med]
mono = all(med[have[k]] <= med[have[k + 1]] for k in range(len(have) - 1))
print(f"\n  순위 밴드 단조성 (낮을수록 강함): "
      f"{' <= '.join(f'{med[n]:+.2f}' for n in have)}  "
      f"{'일치' if mono else '불일치'}")

ct = d[d.lig_set == "cand_top"].affinity
rn = d[d.lig_set == "random_np"].affinity
if len(ct) and len(rn):
    u, p = mannwhitneyu(ct, rn, alternative="less")
    print(f"  cand_top 대 random_np:  중앙값 차 "
          f"{ct.median() - rn.median():+.2f} kcal/mol   p={p:.2e}")

sub = d[d.sim_rank.notna()]
if len(sub) > 10:
    rho, pr = spearmanr(sub.sim_rank, sub.affinity)
    print(f"  유사도 순위 대 친화도 Spearman rho {rho:+.3f}  p={pr:.3f}  "
          f"(n={len(sub)}, 양수면 순위가 낮을수록 강함 = 일치)")

pd.DataFrame(summ).to_csv(f"{REPDIR}/261201_docking_summary.csv", index=False,
                          encoding="utf-8-sig")

# ---- 상위 후보 ---------------------------------------------------------------------
print("\n" + "=" * 78)
print("도킹 상위 후보 (cand_top / band_mid / band_low 중)")
print("=" * 78)
cands = d[d.lig_set.isin(order[:3])].sort_values("affinity")
print(cands.head(20)[["lig_set", "id", "affinity", "sim_rank", "sim",
                      "np_class"]].to_string(index=False))

print(f"\n저장 -> {REPDIR}/261201_docking_scores.csv")
print(f"저장 -> {REPDIR}/261201_docking_summary.csv")
print(f"포즈 -> {WORK}/out_*.sdf")
if not valid:
    print("\n[경고] 1단계 검증을 통과하지 못했다. 위 순위를 후보 선정 근거로 쓰지 말라.")
