"""회귀 테스트의 역방향 시험.

    python tests/selftest_mutations.py      # 표준 라이브러리만 쓴다

테스트가 모두 통과한다는 사실만으로는 그 테스트가 무언가를 실제로 막고 있는지 알 수 없다.
이 스크립트는 엔진 코드·결과 CSV·README 를 임시 폴더로 복사해 한 곳씩 일부러 어긋나게 바꾸고,
`tests/test_detectability.py` 를 그대로 돌려 **어긋남이 FAIL 로 보고되는지** 확인한다.
보고되지 않는 변경은 테스트가 덮지 못하는 범위이므로 표에 남긴다.

원본 파일은 바꾸지 않는다. 각 사례는 임시 폴더에서만 적용된다.
"""
from __future__ import annotations

import csv
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NEEDED = ["src/detectability.py", "tests/test_detectability.py",
          "results/rmsd_pairs.csv", "results/boltz_iptm.csv", "README.md"]


# --------------------------------------------------------------------------- 바꾸는 방법

def patch(tmp: Path, rel: str, old: str, new: str) -> None:
    p = tmp / rel
    src = p.read_text(encoding="utf-8")
    assert src.count(old) == 1, f"{rel}: 바꿀 대상이 1개가 아니다 ({src.count(old)}개)"
    p.write_text(src.replace(old, new), encoding="utf-8", newline="")


def read_csv(tmp: Path, rel: str):
    with open(tmp / rel, encoding="utf-8", newline="") as fh:
        r = csv.DictReader(fh)
        return list(r.fieldnames), list(r)


def write_csv(tmp: Path, rel: str, fields, rows) -> None:
    with open(tmp / rel, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def m_prng_not_fixed(tmp):
    """고정 시드 PRNG 를 매번 달라지는 난수로 바꾼다."""
    patch(tmp, "src/detectability.py",
          "        return ((t ^ (t >> 14)) & M32) / 4294967296",
          "        import random; return random.random()")


def m_never_exact(tmp):
    """분할 수가 적어도 전수 열거를 쓰지 않게 한다."""
    patch(tmp, "src/detectability.py", "    if math.comb(N, n1) <= exact_limit:", "    if False:")


def m_no_complement_fix(tmp):
    """전수 열거에서 여집합 대칭 제거를 빼 분할 수가 126 에서 252 로 늘어난다."""
    patch(tmp, "src/detectability.py",
          "            if 0 not in pick:\n                continue",
          "            if False:\n                continue")


def m_stat_label_dependent(tmp):
    """통계량을 노이즈 절반만 쓰도록 바꿔 A/B 라벨 교환 불변성을 깬다."""
    patch(tmp, "src/detectability.py",
          "    return median(signal) - median(noise)",
          "    return median(signal) - median(noise[:max(1, len(noise) // 2)])")


def m_alpha_loose(tmp):
    """감별 기준 alpha 를 0.05 에서 0.5 로 느슨하게 한다."""
    patch(tmp, "src/detectability.py",
          "def verdict_from_scalars(a: list[float], b: list[float], alpha: float = 0.05) -> dict:",
          "def verdict_from_scalars(a: list[float], b: list[float], alpha: float = 0.5) -> dict:")


def m_tail_flipped(tmp):
    """전수 열거의 꼬리 방향을 뒤집는다(단측 검정의 부등호)."""
    patch(tmp, "src/detectability.py",
          "            if pair_stat(D, N, lab) >= obs:",
          "            if pair_stat(D, N, lab) <= obs:")


def m_rmsd_value(tmp):
    """PILRA 신호 쌍 하나의 국소 RMSD 를 바꾼다."""
    fields, rows = read_csv(tmp, "results/rmsd_pairs.csv")
    row = next(r for r in rows if r["gene"] == "PILRA" and r["comparison"] == "signal_WT_vs_MUT")
    row["rmsd_local8A"] = f"{float(row['rmsd_local8A']) + 0.5:.4f}"
    write_csv(tmp, "results/rmsd_pairs.csv", fields, rows)


def m_rmsd_row_missing(tmp):
    """CD33 쌍 한 줄을 지운다(쌍 행렬이 불완전해진다)."""
    fields, rows = read_csv(tmp, "results/rmsd_pairs.csv")
    drop = next(r for r in rows if r["gene"] == "CD33")
    rows.remove(drop)
    write_csv(tmp, "results/rmsd_pairs.csv", fields, rows)


def m_iptm_value(tmp):
    """TREM2 WT 구조 하나의 ipTM 을 바꾼다."""
    fields, rows = read_csv(tmp, "results/boltz_iptm.csv")
    row = next(r for r in rows if r["gene"] == "TREM2" and r["allele"] == "WT")
    row["iptm"] = str(min(0.999, float(row["iptm"]) + 0.2))
    write_csv(tmp, "results/boltz_iptm.csv", fields, rows)


def m_iptm_row_missing(tmp):
    """PILRA G78 구조 한 줄을 지운다(쌍 개수가 90 에서 줄어든다)."""
    fields, rows = read_csv(tmp, "results/boltz_iptm.csv")
    drop = next(r for r in rows if r["gene"] == "PILRA" and r["allele"] == "G78")
    rows.remove(drop)
    write_csv(tmp, "results/boltz_iptm.csv", fields, rows)


def m_readme_structure_p(tmp):
    """README 국소 지표 표에서 CD33 의 p 를 0.65 에서 0.05 로 바꾼다."""
    patch(tmp, "README.md",
          "| CD33 | 0.124 Å | 0.120 Å | 0.97× | 0.65 | H0 기각 실패 |",
          "| CD33 | 0.124 Å | 0.120 Å | 0.97× | 0.05 | H0 기각 실패 |")


def m_readme_binding_pairs(tmp):
    """README 결합 축 표에서 TREM2 노이즈 쌍 개수를 210 에서 200 으로 바꾼다."""
    text = (tmp / "README.md").read_text(encoding="utf-8")
    old = "0.046 (210쌍)"
    assert text.count(old) == 1, f"바꿀 대상이 1개가 아니다 ({text.count(old)}개)"
    (tmp / "README.md").write_text(text.replace(old, "0.046 (200쌍)"), encoding="utf-8", newline="")


# (ID, 바꾼 내용, 적용 함수, 기대)
CASES = [
    ("M01", "고정 시드 PRNG 를 난수로 바꿈", m_prng_not_fixed, "잡힘"),
    ("M02", "전수 열거를 쓰지 않게 함", m_never_exact, "잡힘"),
    ("M03", "여집합 대칭 제거를 빼 분할 252 개", m_no_complement_fix, "잡힘"),
    ("M04", "통계량을 라벨 교환에 의존하게 함", m_stat_label_dependent, "잡힘"),
    ("M05", "감별 기준 alpha 0.05 를 0.5 로", m_alpha_loose, "잡힘"),
    ("M06", "단측 검정의 부등호를 뒤집음", m_tail_flipped, "잡힘"),
    ("M07", "PILRA 신호 쌍 RMSD 하나를 +0.5", m_rmsd_value, "잡힘"),
    ("M08", "CD33 쌍 한 줄을 지움", m_rmsd_row_missing, "잡힘"),
    ("M09", "TREM2 WT ipTM 하나를 +0.2", m_iptm_value, "잡힘"),
    ("M10", "PILRA G78 구조 한 줄을 지움", m_iptm_row_missing, "잡힘"),
    ("M11", "README 국소 표의 p 를 바꿈", m_readme_structure_p, "잡힘"),
    ("M12", "README 결합 표의 쌍 개수를 바꿈", m_readme_binding_pairs, "잡힘"),
]


# --------------------------------------------------------------------------- 실행

def make_copy() -> Path:
    tmp = Path(tempfile.mkdtemp(prefix="af3_selftest_"))
    for rel in NEEDED:
        dst = tmp / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / rel, dst)
    return tmp


def run_tests(tmp: Path):
    r = subprocess.run([sys.executable, str(tmp / "tests" / "test_detectability.py")],
                       capture_output=True, text=True, encoding="utf-8", errors="replace", cwd=str(tmp))
    return re.findall(r"^FAIL  (\S+)", r.stdout, re.M), r.stdout + r.stderr


def main() -> int:
    base = make_copy()
    try:
        failed, out = run_tests(base)
        if failed:
            print("바꾸지 않은 상태에서 이미 FAIL 이 있다:", failed)
            print(out[-2000:])
            return 1
    finally:
        shutil.rmtree(base, ignore_errors=True)

    rows = []
    for cid, desc, mutate, expect in CASES:
        tmp = make_copy()
        try:
            mutate(tmp)
            failed, out = run_tests(tmp)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        rows.append((cid, desc, expect, "잡힘" if failed else "덮이지 않음", failed))

    width = max(len(d) for _, d, *_ in rows)
    print("회귀 테스트 역방향 시험: 일부러 어긋나게 바꿨을 때의 결과\n")
    print(f"{'ID':4s} {'바꾼 내용':{width}s} {'기대':8s} {'관측':8s} 잡아낸 테스트")
    for cid, desc, expect, got, failed in rows:
        names = ", ".join(n.replace("test_", "") for n in failed[:2]) or "-"
        if len(failed) > 2:
            names += f" 외 {len(failed) - 2}개"
        print(f"{cid:4s} {desc:{width}s} {expect:8s} {got:8s} {names}")

    wrong = [r for r in rows if r[2] != r[3]]
    print(f"\n{len(rows)}개 중 {sum(1 for r in rows if r[3] == '잡힘')}개를 테스트가 잡아냈다. "
          f"기대와 다른 사례 {len(wrong)}개.")
    for cid, desc, expect, got, _ in wrong:
        print(f"  - {cid} {desc}: 기대 {expect}, 관측 {got}")
    return 1 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
