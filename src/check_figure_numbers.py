# -*- coding: utf-8 -*-
"""그림에 적힌 숫자를 results/ 의 CSV 로 다시 계산해 대조합니다.

그림은 한 번 만들어 두면 자료가 바뀌어도 그대로 남습니다. 눈으로는 어긋난 것이 보이지 않으므로
그림 안의 글자를 긁어 기댓값과 맞춰 봅니다. 기댓값은 src/detectability.py 로 다시 계산한 값이며
그림을 만든 스크립트의 출력이 아닙니다.

  python src/check_figure_numbers.py              대조 (0 = 통과, 1 = 미달, 2 = 확인 불가)
  python src/check_figure_numbers.py --selftest   이 대조 자체의 역방향 시험
  python src/check_figure_numbers.py --root DIR   다른 폴더의 results/·figures/ 를 봅니다

⚠️ 종료 코드를 보고용으로만 쓰지 않습니다. 항목이 하나라도 어긋나면 1 로 끝납니다.
   값을 셀 수 없으면(파일 없음 등) 통과가 아니라 2 로 끝납니다.
"""

from __future__ import annotations

import csv
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from detectability import (                                  # noqa: E402
    matrix_from_rmsd_rows, verdict_from_matrix, verdict_from_scalars,
)

GENES = ["CD33", "TREM2", "PILRA"]
MUT = {"CD33": "R69G", "TREM2": "R62H", "PILRA": "R78G"}
COMPLEXES = [("TREM2", "WT", "R62H"), ("PILRA", "G78", "R78")]
ORDER = [("CD33", "WT"), ("CD33", "R69G"), ("PILRA", "WT"), ("PILRA", "R78G"),
         ("TREM2", "WT"), ("TREM2", "R62H")]

F01, F02 = "fig01_검정설계.svg", "fig02_구조축분포.svg"
F03, F04 = "fig03_지표비교.svg", "fig04_결합축분포.svg"
F05, F06, F07 = "fig05_판정매트릭스.svg", "fig06_p값.svg", "fig07_신뢰도.svg"
TEXT = re.compile(r"<text[^>]*>(.*?)</text>", re.S)


def pfmt(p: float) -> str:
    return "%.4f" % p if p < 0.01 else "%.2f" % p


def read_texts(fig_dir: Path, name: str) -> str | None:
    path = fig_dir / name
    if not path.is_file():
        return None
    raw = path.read_text(encoding="utf-8")
    return "\n".join(m.strip() for m in TEXT.findall(raw))


def expectations(results: Path) -> list[tuple[str, str, str]]:
    """(그림, 기대 문자열, 무엇인지) 목록. CSV 에서 다시 계산합니다."""
    rows = list(csv.DictReader((results / "rmsd_pairs.csv").open(encoding="utf-8")))
    brows = list(csv.DictReader((results / "boltz_iptm.csv").open(encoding="utf-8")))
    conf = list(csv.DictReader((results / "confidence_summary.csv").open(encoding="utf-8")))
    exp: list[tuple[str, str, str]] = []

    st = {}
    for g in GENES:
        gr = [r for r in rows if r["gene"] == g]
        for key in ("rmsd_local8A", "rmsd_domain"):
            D, k = matrix_from_rmsd_rows(gr, value_key=key)
            st[(g, key)] = verdict_from_matrix(D, k, k)

    # 그림 1 — 쌍 수는 조건당 모델 수에서 따라 나옵니다
    k = max(int(r["model_b"]) for r in rows if r["gene"] == "CD33") + 1
    n_noise = 2 * (k * (k - 1) // 2)
    exp += [(F01, "%d + %d = %d쌍" % (k * (k - 1) // 2, k * (k - 1) // 2, n_noise), "음성 대조군 쌍 수"),
            (F01, "%d × %d = %d쌍" % (k, k, k * k), "처리군 쌍 수"),
            (F01, "1/126 = 0.0079", "도달 가능한 최소 p")]

    # 그림 2 — 국소 지표
    for g in GENES:
        v = st[(g, "rmsd_local8A")]
        exp += [(F02, "%.3f" % median(v["noise"]), "%s 음성 대조군 중앙값" % g),
                (F02, "%.3f" % median(v["signal"]), "%s 처리군 중앙값" % g),
                (F02, "비 %.2f×" % v["ratio"], "%s 비" % g),
                (F02, "p = %s" % pfmt(v["p"]), "%s p" % g),
                (F02, "음성 대조군 %d쌍" % len(v["noise"]), "%s 음성 대조군 쌍 수" % g),
                (F02, "처리군 %d쌍" % len(v["signal"]), "%s 처리군 쌍 수" % g),
                (F02, "H0 기각" if v["det"] else "기각 실패", "%s 판정" % g)]

    # 그림 3 — 두 지표의 비
    for g in GENES:
        for key in ("rmsd_local8A", "rmsd_domain"):
            exp.append((F03, "%.2f×" % st[(g, key)]["ratio"], "%s %s 비" % (g, key)))

    # 그림 4 — 결합 축
    bd = {}
    for gene, a_lab, b_lab in COMPLEXES:
        g = [r for r in brows if r["gene"] == gene]
        a = [float(r["iptm"]) for r in g if r["allele"] == a_lab]
        b = [float(r["iptm"]) for r in g if r["allele"] == b_lab]
        v = verdict_from_scalars(a, b)
        bd[gene] = v
        exp += [(F04, "%.3f" % median(v["noise"]), "%s 음성 대조군 중앙값" % gene),
                (F04, "%.3f" % median(v["signal"]), "%s 처리군 중앙값" % gene),
                (F04, "비 %.2f×" % v["ratio"], "%s 비" % gene),
                (F04, "p = %s" % pfmt(v["p"]), "%s p" % gene),
                (F04, "구조 %d개 (%s %d, %s %d)" % (len(a) + len(b), a_lab, len(a), b_lab, len(b)),
                 "%s 구조 수" % gene),
                (F04, "음성 대조군 %d쌍" % len(v["noise"]), "%s 음성 대조군 쌍 수" % gene),
                (F04, "처리군 %d쌍" % len(v["signal"]), "%s 처리군 쌍 수" % gene)]

    # 그림 5 — 채워진 칸에 적힌 두 축의 p
    for gene in ("TREM2", "PILRA"):
        exp.append((F05, "구조 %s · 결합 %s" % (pfmt(st[(gene, "rmsd_local8A")]["p"]), pfmt(bd[gene]["p"])),
                    "%s 교차 판정" % gene))

    # 그림 6 — 검정 5개의 p
    for g in GENES:
        exp.append((F06, pfmt(st[(g, "rmsd_local8A")]["p"]), "%s 구조 축 p" % g))
    for gene, _a, _b in COMPLEXES:
        exp.append((F06, pfmt(bd[gene]["p"]), "%s 결합 축 p" % gene))

    # 그림 7 — 모델 5개의 범위
    for gene, allele in ORDER:
        sel = [r for r in conf if r["gene"] == gene and r["allele"] == allele
               and r["construct"] == "full"]
        for key, fmt in (("ptm", "%.2f"), ("mean_plddt_domain", "%.1f"), ("plddt_at_mut", "%.1f")):
            v = [float(r[key]) for r in sel]
            mn, mx = min(v), max(v)
            s = (fmt + "~" + fmt) % (mn, mx) if mn != mx else fmt % mn
            exp.append((F07, s, "%s %s %s 범위" % (gene, allele, key)))
    return exp


def check(root: Path, quiet: bool = False) -> int:
    results, figures = root / "results", root / "figures"
    for need in (results / "rmsd_pairs.csv", results / "boltz_iptm.csv",
                 results / "confidence_summary.csv"):
        if not need.is_file():
            print("확인 불가: %s 가 없습니다" % need)
            return 2
    exp = expectations(results)
    cache: dict[str, str | None] = {}
    need: dict[tuple[str, str], list[str]] = {}
    for fig, want, what in exp:
        need.setdefault((fig, want), []).append(what)
    bad = []
    for (fig, want), whats in need.items():
        if fig not in cache:
            cache[fig] = read_texts(figures, fig)
        got = cache[fig]
        if got is None:
            bad.append((fig, want, whats[0], "그림 파일이 없습니다"))
            continue
        have = got.count(want)
        if have < len(whats):
            bad.append((fig, want, " / ".join(whats),
                        "그림에 %d번 있어야 하는데 %d번" % (len(whats), have)))
    if not quiet:
        for fig, want, what, why in bad:
            print("미달  %-24s %-28s %s (%s)" % (fig, want, what, why))
        print("대조 %d항목, 어긋남 %d개" % (len(exp), len(bad)))
    return 1 if bad else 0


MUTATIONS = [
    ("J01", "그림 2 의 중앙값 한 자리를 바꿉니다",
     lambda r: sub(r / "figures" / F02, "0.124", "0.125")),
    ("J02", "그림 6 의 p 를 0.0079 에서 0.0080 으로 바꿉니다",
     lambda r: sub(r / "figures" / F06, "0.0079", "0.0080")),
    ("J03", "그림 3 의 비 9.97× 를 9.79× 로 바꿉니다",
     lambda r: sub(r / "figures" / F03, "9.97×", "9.79×")),
    ("J04", "그림 7 을 지웁니다", lambda r: (r / "figures" / F07).unlink()),
    ("J05", "그림은 그대로 두고 신뢰도 CSV 의 값 하나를 바꿉니다",
     lambda r: sub(r / "results" / "confidence_summary.csv", "83.06", "63.06")),
    ("J06", "그림 4 의 쌍 수 표기를 바꿉니다",
     lambda r: sub(r / "figures" / F04, "처리군 225쌍", "처리군 224쌍")),
    ("J07", "그림은 그대로 두고 쌍 거리 CSV 의 중앙값을 바꿉니다",
     lambda r: sub(r / "results" / "rmsd_pairs.csv", "0.9946", "0.8946")),
    ("J08", "같은 p 가 두 번 나오는 자리에서 한 곳만 바꿉니다",
     lambda r: sub(r / "figures" / F02, "p = 0.0079", "p = 0.0080")),
]


def sub(path: Path, old: str, new: str) -> None:
    s = path.read_text(encoding="utf-8")
    if old not in s:
        raise SystemExit("역방향 시험을 걸 자리가 없습니다: %s 안의 %r" % (path.name, old))
    path.write_text(s.replace(old, new, 1), encoding="utf-8")


def selftest() -> int:
    """일부러 어긋나게 바꾼 사본에서 이 대조가 미달(1)을 내는지 봅니다.

    대조군도 같이 돌립니다. 바꾸지 않은 사본이 통과하지 않으면 시험 자체가 못 미더운 것입니다.
    """
    ok = True
    with tempfile.TemporaryDirectory() as td:
        for name, desc, mutate in [("J00", "아무것도 바꾸지 않습니다 (대조군)", None)] + MUTATIONS:
            work = Path(td) / name
            work.mkdir()
            shutil.copytree(ROOT / "results", work / "results")
            shutil.copytree(ROOT / "figures", work / "figures")
            if mutate:
                mutate(work)
            rc = subprocess.run([sys.executable, str(Path(__file__).resolve()),
                                 "--root", str(work)],
                                capture_output=True, text=True).returncode
            want = 0 if mutate is None else 1
            good = rc == want
            ok = ok and good
            print("%s  %-4s %-44s 종료 %d (기대 %d)" %
                  ("통과" if good else "미달", name, desc, rc, want))
    print("역방향 시험 %d가지 + 대조군 1가지" % len(MUTATIONS))
    return 0 if ok else 1


def main(argv: list[str]) -> int:
    if "--selftest" in argv:
        return selftest()
    root = ROOT
    if "--root" in argv:
        root = Path(argv[argv.index("--root") + 1])
    return check(root, quiet="--root" in argv)


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
