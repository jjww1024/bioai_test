# -*- coding: utf-8 -*-
"""[도킹 3단계] 개(8G89) vs 사람(8G9V) 수용체 도킹 결과 대조.

redocking 검증에서 8G89은 3.17 Å로 실패하고 8G9V만 0.84 Å로 통과했으므로,
후보 랭킹의 근거는 **사람 구조(8G9V) 결과**다. 이 스크립트는 두 결과를 나란히 놓고
순위가 얼마나 바뀌었는지, 개 구조 기준으로 고른 상위 후보가 사람 구조에서도
유지되는지를 확인한다.

주의 — 두 수용체의 REF_cocrystal 대조군은 서로 다른 화합물이다
      (8G9V=YYC, 8G89=YXW). 점수를 직접 비교하지 말고 각 수용체 안에서
      기준선으로만 쓴다.

출력: data/reports/docking_receptor_comparison.csv
"""
import os
import sys
import pandas as pd

# 웈도우 cp949 콘소에서 긴 대심표 등이 지워지지 않게
try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

DOG = "data/interim/docking/results/docking_scores.csv"
HUM = "data/interim/docking_8G9V/results/docking_scores.csv"
MANIFEST = "data/interim/docking/docking_manifest.csv"
OUT = "data/reports/docking_receptor_comparison.csv"
os.makedirs(os.path.dirname(OUT), exist_ok=True)

for p in (DOG, HUM):
    if not os.path.exists(p):
        raise SystemExit(f"[중단] 결과 파일 없음: {p}")

dog = pd.read_csv(DOG)
hum = pd.read_csv(HUM)


def tidy(df, tag):
    df = df.copy()
    df["affinity"] = pd.to_numeric(df["affinity"], errors="coerce")
    df = df.dropna(subset=["affinity"])
    # 후보 안에서의 순위(1위 = 가장 강함)
    cand = df[df.type == "candidate"].sort_values("affinity")
    df = df.merge(
        cand.assign(**{f"rank_{tag}": range(1, len(cand) + 1)})[["id", f"rank_{tag}"]],
        on="id", how="left")
    return df.rename(columns={"affinity": f"aff_{tag}"})[
        ["id", "type", f"aff_{tag}", f"rank_{tag}", "active_prob", "max_sim_known"]]


d, h = tidy(dog, "dog"), tidy(hum, "hum")
m = h.merge(d.drop(columns=["type", "active_prob", "max_sim_known"]), on="id", how="outer")
m["type"] = m["type"].fillna("control")
m["delta"] = m["aff_hum"] - m["aff_dog"]          # 음수 = 사람 구조에서 더 강함
m["rank_shift"] = m["rank_dog"] - m["rank_hum"]   # 양수 = 사람 구조에서 순위 상승

# 충원자 수 / 리간드 효울(LE) — Vina 계엄 점수는 분자가 커지면
# 그만큰 낮아지므로, 크기 보정 없이 줄 줐우면 중분자가 유리해진다.
# LE = -affinity / 충원자수 (클수록 우수, 통상 0.3 이상을 보기 좋다고 본다)
if os.path.exists(MANIFEST):
    try:
        from rdkit import Chem
        from rdkit import RDLogger
        RDLogger.DisableLog("rdApp.*")
        man = pd.read_csv(MANIFEST)
        ha = {}
        for _, r in man.iterrows():
            mol = Chem.MolFromSmiles(str(r.get("canonical_smiles", "")))
            if mol is not None:
                ha[str(r["np_id"])] = mol.GetNumHeavyAtoms()
        m["heavy"] = m["id"].map(ha)
        m["LE_hum"] = (-m["aff_hum"] / m["heavy"]).round(3)
    except ImportError:
        pass

cand = m[m.type == "candidate"].sort_values("aff_hum")

# 기준선: 각 수용체의 대조군 중 가장 약한(=덜 음수) 값
def baseline(df, col):
    c = df[df.type == "control"][col].dropna()
    return c.max() if len(c) else None


b_hum, b_dog = baseline(m, "aff_hum"), baseline(m, "aff_dog")
if b_hum is not None:
    cand = cand.assign(pass_hum=cand["aff_hum"] <= b_hum)

m.sort_values(["type", "aff_hum"]).to_csv(OUT, index=False, encoding="utf-8-sig")

pd.set_option("display.width", 160)
print("=== 대조군 (수용체별 기준선 — 화합물이 달라 서로 비교 불가) ===")
print(m[m.type == "control"][["id", "aff_hum", "aff_dog"]].to_string(index=False))
print(f"\n기준선  사람 8G9V {b_hum}   개 8G89 {b_dog}  (kcal/mol, 낮을수록 강함)")

print(f"\n=== 후보 {len(cand)}개 — 사람 구조(8G9V) 기준 랭킹 ===")
cols = ["id", "aff_hum", "rank_hum", "aff_dog", "rank_dog", "delta", "rank_shift",
        "active_prob"]
for extra in ("heavy", "LE_hum"):
    if extra in cand:
        cols.append(extra)
if "pass_hum" in cand:
    cols.append("pass_hum")
print(cand[cols].to_string(index=False))

print("\n=== 요약 ===")
print(f"사람 구조에서 더 강하게 결합한 후보: {(cand.delta < 0).sum()} / {len(cand)}")
print(f"평균 Δ(사람−개): {cand.delta.mean():+.2f} kcal/mol")
if "pass_hum" in cand:
    print(f"사람 구조 기준선({b_hum:.1f}) 이하로 결합한 후보: {int(cand.pass_hum.sum())}개")
if "LE_hum" in cand:
    print("\n— 크기 보정(리간드 효율) 상위 8개 — 원점수 상위와 다르면 점수가 크기를 반영한 것")
    print(cand.nlargest(8, "LE_hum")[["id", "aff_hum", "rank_hum", "heavy", "LE_hum"]]
          .to_string(index=False))

top_dog = set(d[d.type == "candidate"].nsmallest(10, "aff_dog")["id"])
top_hum = set(cand.nsmallest(10, "aff_hum")["id"])
print(f"상위 10위 교집합(개 ∩ 사람): {len(top_dog & top_hum)}개  "
      f"→ 개 구조로만 고르면 {len(top_dog - top_hum)}개를 잘못 고름")
print(f"\n저장: {OUT}")
