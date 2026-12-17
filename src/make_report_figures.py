# -*- coding: utf-8 -*-
"""보고서용 그림 7장을 results/ 의 CSV 에서 다시 계산해 SVG 로 그립니다.

  figures/fig01_검정설계.svg      — 음성 대조군 쌍 20개와 처리군 쌍 25개가 어떻게 생기는지
  figures/fig02_구조축분포.svg    — 단백질 3개의 국소 RMSD 분포 (음성 대조군 vs 처리군)
  figures/fig03_지표비교.svg      — 국소 지표와 도메인 지표의 비, TREM2 의 역전
  figures/fig04_결합축분포.svg    — 복합체 2개의 ipTM 쌍 차이 분포
  figures/fig05_판정매트릭스.svg  — 두 축을 합성하지 않고 교차 배치한 2x2
  figures/fig06_p값.svg           — 검정 5개의 p 와 alpha, Bonferroni 기준, 도달 가능한 최소값
  figures/fig07_신뢰도.svg        — pTM 과 pLDDT 의 모델 5개 범위

표준 라이브러리만 씁니다. 수치는 src/detectability.py 로 다시 계산한 값이며
그림에 적힌 숫자는 src/check_figure_numbers.py 가 같은 CSV 로 대조합니다.

난수·시각·경로를 쓰지 않으므로 다시 실행하면 같은 바이트가 나옵니다.
점이 겹칠 때 위아래로 미는 순서도 값 정렬만으로 정합니다 (난수 jitter 를 쓰지 않습니다).

실행: python src/make_report_figures.py
"""

from __future__ import annotations

import csv
import math
import sys
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from detectability import (                                  # noqa: E402
    matrix_from_rmsd_rows, verdict_from_matrix, verdict_from_scalars,
)

RESULTS = ROOT / "results"
FIG = ROOT / "figures"

FONT = "'Malgun Gothic','맑은 고딕','Apple SD Gothic Neo',sans-serif"
INK, SUB, GRID, PANEL = "#1d242b", "#55626e", "#dde4ec", "#f6f8fa"
NOISE, SIG = "#2a78d6", "#eb6834"      # 음성 대조군 = 파랑(배경 역할), 처리군 = 주황(주목 대상)
OK, NO = "#2f6690", "#8c97a3"

GENES = ["CD33", "TREM2", "PILRA"]     # README 결과 표와 같은 순서
MUT = {"CD33": "R69G", "TREM2": "R62H", "PILRA": "R78G"}
COMPLEXES = [("TREM2", "WT", "R62H", "TREM2 + Aβ42"),
             ("PILRA", "G78", "R78", "PILRA + NPDC1")]


def num(v: float) -> str:
    s = "%.2f" % v
    return s.rstrip("0").rstrip(".") if "." in s else s


def pfmt(p: float) -> str:
    """p 표기는 README 결과 표와 같은 자릿수를 씁니다."""
    return "%.4f" % p if p < 0.01 else "%.2f" % p


def esc(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def T(x, y, s, size=12, anchor="start", weight="400", fill=INK):
    return ('<text x="%s" y="%s" font-family="%s" font-size="%s" font-weight="%s" '
            'fill="%s" text-anchor="%s">%s</text>'
            % (num(x), num(y), FONT, size, weight, fill, anchor, esc(str(s))))


def R(x, y, w, h, fill, stroke="none", rx=0, op=1.0):
    return ('<rect x="%s" y="%s" width="%s" height="%s" fill="%s" stroke="%s" rx="%s" '
            'fill-opacity="%s"/>' % (num(x), num(y), num(w), num(h), fill, stroke, rx, op))


def L(x1, y1, x2, y2, stroke, width=1.0, op=1.0, dash=None):
    d = ' stroke-dasharray="%s"' % dash if dash else ""
    return ('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" stroke-width="%s" '
            'stroke-opacity="%s"%s/>' % (num(x1), num(y1), num(x2), num(y2),
                                         stroke, width, op, d))


def C(cx, cy, r, fill, stroke="none", width=1.0, op=1.0):
    return ('<circle cx="%s" cy="%s" r="%s" fill="%s" stroke="%s" stroke-width="%s" '
            'fill-opacity="%s"/>' % (num(cx), num(cy), num(r), fill, stroke, width, op))


def write_svg(name: str, w: int, h: int, body: list[str]) -> Path:
    out = [('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" '
            'viewBox="0 0 %d %d">') % (w, h, w, h),
           R(0, 0, w, h, "#ffffff")]
    out += body
    out.append("</svg>")
    path = FIG / name
    path.write_text("\n".join(out) + "\n", encoding="utf-8")
    return path


def swarm(vals, x_of, y0, step=7.0, binw=7.0):
    """x 가 가까운 점을 위아래로 번갈아 밀어 겹침을 줄입니다. 값 정렬만으로 자리를 정합니다."""
    seen: dict[int, int] = {}
    pts = []
    for v in sorted(vals):
        x = x_of(v)
        b = int(x // binw)
        n = seen.get(b, 0)
        seen[b] = n + 1
        k = (n + 1) // 2
        pts.append((x, y0 + (1 if n % 2 else -1) * k * step))
    return pts


def load() -> dict:
    """결과 CSV 를 읽어 검정값을 다시 계산합니다."""
    rows = list(csv.DictReader((RESULTS / "rmsd_pairs.csv").open(encoding="utf-8")))
    st = {}
    for g in GENES:
        gr = [r for r in rows if r["gene"] == g]
        for key in ("rmsd_local8A", "rmsd_domain"):
            D, k = matrix_from_rmsd_rows(gr, value_key=key)
            st[(g, key)] = verdict_from_matrix(D, k, k)

    brows = list(csv.DictReader((RESULTS / "boltz_iptm.csv").open(encoding="utf-8")))
    bd = {}
    for gene, a_lab, b_lab, _label in COMPLEXES:
        g = [r for r in brows if r["gene"] == gene]
        a = [float(r["iptm"]) for r in g if r["allele"] == a_lab]
        b = [float(r["iptm"]) for r in g if r["allele"] == b_lab]
        if not a or not b:
            sys.exit("boltz_iptm.csv 에 %s %s/%s 가 없습니다" % (gene, a_lab, b_lab))
        bd[gene] = verdict_from_scalars(a, b)
        bd[gene]["na"], bd[gene]["nb"] = len(a), len(b)
        bd[gene]["med_a"], bd[gene]["med_b"] = median(a), median(b)

    conf = list(csv.DictReader((RESULTS / "confidence_summary.csv").open(encoding="utf-8")))
    return {"st": st, "bd": bd, "conf": conf}


# ──────────────────────────────────────────────────────────── 그림 1
def fig01_design() -> Path:
    """쌍이 어떻게 생기는지. 숫자 20·25·126 은 설계에서 따라 나오는 값입니다.

    같은 군 안의 쌍은 바깥쪽 호로 그립니다. 직선으로 그리면 한 세로줄에 겹쳐
    10개가 1개로 보입니다.
    """
    W, H = 920, 430
    b = [T(24, 34, "그림 1. 음성 대조군 쌍과 처리군 쌍의 구성", 15, weight="700"),
         T(24, 56, "같은 서열을 5번 예측한 모델끼리의 거리를 '모델 진동'으로 두고, "
                   "야생형 × 변이형 거리와 견줍니다.", 11.5, fill=SUB)]
    xw, xm, y0, dy = 340, 600, 128, 40
    wt = [(xw, y0 + i * dy) for i in range(5)]
    mu = [(xm, y0 + i * dy) for i in range(5)]
    b += [T(xw, y0 - 26, "야생형 5개", 12.5, "middle", "700", NOISE),
          T(xm, y0 - 26, "변이형 5개", 12.5, "middle", "700", SIG)]
    for (x1, y1) in wt:                                     # 조건 간의 쌍 = 처리군
        for (x2, y2) in mu:
            b.append(L(x1, y1, x2, y2, SIG, 0.8, 0.28))
    for pts, side in ((wt, -1), (mu, 1)):                   # 같은 조건 안의 쌍 = 음성 대조군
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                x, yi, yj = pts[i][0], pts[i][1], pts[j][1]
                off = 16 + (j - i) * 15
                b.append('<path d="M %s %s Q %s %s %s %s" fill="none" stroke="%s" '
                         'stroke-width="1.1" stroke-opacity="0.55"/>'
                         % (num(x), num(yi), num(x + side * off), num((yi + yj) / 2),
                            num(x), num(yj), NOISE))
    for i, (x, y) in enumerate(wt):
        b += [C(x, y, 13, "#ffffff", NOISE, 2.0), T(x, y + 4.5, "W%d" % i, 10.5, "middle", "700", NOISE)]
    for i, (x, y) in enumerate(mu):
        b += [C(x, y, 13, "#ffffff", SIG, 2.0), T(x, y + 4.5, "M%d" % i, 10.5, "middle", "700", SIG)]
    b += [R(24, 118, 176, 124, PANEL, GRID, 4),
          T(36, 142, "음성 대조군", 12, weight="700", fill=NOISE),
          T(36, 164, "같은 조건 안의 쌍", 11, fill=SUB),
          T(36, 188, "10 + 10 = 20쌍", 13, weight="700"),
          T(36, 214, "커지면 모델 진동이", 10, fill=SUB),
          T(36, 230, "크다는 뜻", 10, fill=SUB),
          R(720, 118, 176, 124, PANEL, GRID, 4),
          T(732, 142, "처리군", 12, weight="700", fill=SIG),
          T(732, 164, "조건 간의 쌍", 11, fill=SUB),
          T(732, 188, "5 × 5 = 25쌍", 13, weight="700"),
          T(732, 214, "변이 효과와 진동이", 10, fill=SUB),
          T(732, 230, "섞여 있습니다", 10, fill=SUB),
          R(24, 336, 872, 76, PANEL, GRID, 4),
          T(40, 362, "통계량 = median(처리군) − median(음성 대조군)", 12.5, weight="700"),
          T(40, 388, "라벨 10개를 뒤섞은 분할을 전수 열거해 p 를 얻습니다. "
                     "0번을 한쪽에 고정하면 분할은 126가지이므로 "
                     "도달 가능한 최소 p 는 1/126 = 0.0079입니다.", 11, fill=SUB)]
    return write_svg("fig01_검정설계.svg", W, H, b)


# ──────────────────────────────────────────────────────────── 그림 2
def fig02_structure(d: dict) -> Path:
    """국소 RMSD 분포. 세 단백질을 같은 x 축에 두어 바로 견줄 수 있게 했습니다."""
    W, H = 920, 470
    x0, x1 = 196, 790
    vmax = 1.30
    xf = lambda v: x0 + min(v, vmax) / vmax * (x1 - x0)
    b = [T(24, 34, "그림 2. 변이 잔기 8 Å 이내 Cα 국소 RMSD 분포", 15, weight="700"),
         T(24, 56, "점 하나가 구조 쌍 하나입니다. 마름모는 중앙값. 같은 x 축이므로 "
                   "단백질 사이의 크기도 견줄 수 있습니다.", 11.5, fill=SUB)]
    top = 96
    for gi, g in enumerate(GENES):
        v = d["st"][(g, "rmsd_local8A")]
        gy = top + gi * 118
        b += [R(24, gy - 16, 872, 104, PANEL if gi % 2 == 0 else "#ffffff", GRID, 4),
              T(40, gy + 6, "%s %s" % (g, MUT[g]), 13, weight="700"),
              T(40, gy + 28, "비 %.2f×" % v["ratio"], 11.5, fill=SUB),
              T(40, gy + 48, "p = %s" % pfmt(v["p"]), 11.5, fill=SUB),
              T(40, gy + 70, "H0 기각" if v["det"] else "기각 실패", 11.5, weight="700",
                fill=OK if v["det"] else NO)]
        for key, col, yy, lab in (("noise", NOISE, gy + 14, "음성 대조군 20쌍"),
                                  ("signal", SIG, gy + 62, "처리군 25쌍")):
            b.append(T(x1 + 14, yy + 4, lab, 10, fill=col))
            for (px, py) in swarm(v[key], xf, yy, step=6.0, binw=7.0):
                b.append(C(px, py, 3.1, col, "#ffffff", 0.6, 0.85))
            m = xf(median(v[key]))
            b += [('<path d="M %s %s L %s %s L %s %s L %s %s Z" fill="%s" stroke="#ffffff" '
                   'stroke-width="1"/>' % (num(m), num(yy - 11), num(m + 6), num(yy),
                                           num(m), num(yy + 11), num(m - 6), num(yy), col)),
                  T(m, yy - 15, "%.3f" % median(v[key]), 9.5, "middle", "700", col)]
    ay = top + 3 * 118 - 4
    b.append(L(x0, ay, x1, ay, GRID, 1))
    for t in (0.0, 0.25, 0.50, 0.75, 1.00, 1.25):
        tx = xf(t)
        b += [L(tx, ay, tx, ay + 5, GRID, 1), T(tx, ay + 19, "%.2f" % t, 10, "middle", fill=SUB)]
    b.append(T(x1, ay + 36, "국소 RMSD (Å)", 10.5, "end", fill=SUB))
    return write_svg("fig02_구조축분포.svg", W, H, b)


# ──────────────────────────────────────────────────────────── 그림 3
def fig03_metric(d: dict) -> Path:
    """국소 지표와 도메인 지표의 비. 1.0 선 오른쪽에 있어야 처리군이 더 큽니다."""
    W, H = 920, 430
    x0, x1 = 250, 810
    lo, hi = 0.5, 12.0
    xf = lambda v: x0 + (math.log10(v) - math.log10(lo)) / (math.log10(hi) - math.log10(lo)) * (x1 - x0)
    b = [T(24, 34, "그림 3. 처리군 / 음성 대조군 중앙값 비 — 지표를 바꿀 때", 15, weight="700"),
         T(24, 56, "가로축은 로그. 1.0 선 왼쪽은 변이 쌍의 차이가 같은 서열 쌍의 차이보다 "
                   "작다는 뜻입니다.", 11.5, fill=SUB)]
    one = xf(1.0)
    b += [L(one, 86, one, 330, INK, 1.4, 0.8, "4 3"), T(one, 80, "1.0", 10.5, "middle", "700", INK)]
    for gi, g in enumerate(GENES):
        y = 104 + gi * 78
        b.append(T(40, y + 26, "%s %s" % (g, MUT[g]), 12.5, weight="700"))
        for ki, (key, col, lab) in enumerate((("rmsd_local8A", SIG, "국소 8 Å"),
                                              ("rmsd_domain", OK, "도메인 전체"))):
            v = d["st"][(g, key)]
            by, bx = y + 8 + ki * 28, xf(v["ratio"])
            b += [T(236, by + 13, lab, 10.5, "end", fill=SUB),
                  R(min(one, bx), by, max(abs(bx - one), 1.5), 17, col, "none", 2, 0.85),
                  T(bx + (8 if bx >= one else -8), by + 13, "%.2f×" % v["ratio"], 11,
                    "start" if bx >= one else "end", "700", col)]
    b.append(L(x0, 330, x1, 330, GRID, 1))
    for t in (0.5, 1, 2, 3, 5, 8, 12):
        tx = xf(t)
        b += [L(tx, 330, tx, 335, GRID, 1), T(tx, 349, "%g×" % t, 10, "middle", fill=SUB)]
    b += [R(24, 366, 872, 48, PANEL, GRID, 4),
          T(40, 395, "TREM2 는 국소 1.53× 에서 도메인 0.90× 로 1.0 선을 넘어옵니다. "
                     "지표를 미리 정했다는 전제에서만 기각이 성립합니다.", 11.5, fill=SUB)]
    return write_svg("fig03_지표비교.svg", W, H, b)


# ──────────────────────────────────────────────────────────── 그림 4
def fig04_binding(d: dict) -> Path:
    """ipTM 은 구조당 스칼라이므로 쌍 차이 |ipTM_i − ipTM_j| 로 바꿔 구조 축과 같은 검정에 넣습니다.

    쌍이 210·225개라 점으로 찍으면 서로 가려집니다. 그래서 0.02 폭으로 묶은 막대로 그리고,
    쌍 수가 다른 두 군(210 vs 225, 90 vs 100)을 견줄 수 있도록 비율로 환산했습니다.
    """
    W, H = 920, 512
    x0, x1 = 196, 800
    BINW = 0.02
    vmax = max(max(d["bd"][g]["noise"] + d["bd"][g]["signal"]) for g, *_ in COMPLEXES)
    vmax = math.ceil(vmax / BINW) * BINW
    xf = lambda v: x0 + v / vmax * (x1 - x0)
    bw = (x1 - x0) * BINW / vmax

    def hist(vals):
        n = int(round(vmax / BINW))
        cnt = [0] * n
        for v in vals:
            k = min(int(v / BINW), n - 1)
            cnt[k] += 1
        return [c / len(vals) * 100 for c in cnt]

    b = [T(24, 34, "그림 4. 결합 축 ipTM 쌍 차이 분포", 15, weight="700"),
         T(24, 56, "세로는 그 군의 쌍 중 몇 %가 그 구간에 들어가는지. 두 복합체 모두 처리군 "
                   "중앙값이 음성 대조군 중앙값보다 작습니다.", 11.5, fill=SUB)]
    top = 100
    for ci, (gene, a_lab, b_lab, label) in enumerate(COMPLEXES):
        v = d["bd"][gene]
        base = top + ci * 170 + 74
        hn, hs = hist(v["noise"]), hist(v["signal"])
        hmax = max(max(hn), max(hs))
        sc = 56 / hmax
        b += [R(24, base - 74, 872, 150, PANEL if ci % 2 == 0 else "#ffffff", GRID, 4),
              T(40, base - 54, label, 13, weight="700"),
              T(40, base - 34, "구조 %d개 (%s %d, %s %d)" % (v["na"] + v["nb"], a_lab, v["na"],
                                                           b_lab, v["nb"]), 10.5, fill=SUB),
              T(40, base - 14, "비 %.2f×" % v["ratio"], 11, fill=SUB),
              T(40, base + 8, "p = %s" % pfmt(v["p"]), 11, fill=SUB),
              T(40, base + 30, "구분 안 됩니다" if not v["det"] else "H0 기각", 11,
                weight="700", fill=NO if not v["det"] else OK),
              T(x1 + 12, base - 44, "음성 대조군 %d쌍" % len(v["noise"]), 10, fill=NOISE),
              T(x1 + 12, base + 54, "처리군 %d쌍" % len(v["signal"]), 10, fill=SIG)]
        for k, (cn, cs) in enumerate(zip(hn, hs)):
            x = x0 + k * bw
            if cn:
                b.append(R(x, base - cn * sc, bw - 0.8, cn * sc, NOISE, "none", 0, 0.80))
            if cs:
                b.append(R(x, base, bw - 0.8, cs * sc, SIG, "none", 0, 0.80))
        b.append(L(x0, base, x1, base, "#ffffff", 1.2))
        for key, col, sign in (("noise", NOISE, -1), ("signal", SIG, 1)):
            m = xf(median(v[key]))
            b += [L(m, base, m, base + sign * 58, col, 2.0),
                  T(m, base + (-62 if sign < 0 else 72), "%.3f" % median(v[key]),
                    9.5, "middle", "700", col)]
    ay = top + 2 * 170 + 40
    b.append(L(x0, ay, x1, ay, GRID, 1))
    t = 0.0
    while t <= vmax + 1e-9:
        tx = xf(t)
        b += [L(tx, ay, tx, ay + 5, GRID, 1), T(tx, ay + 19, "%.2f" % t, 10, "middle", fill=SUB)]
        t += 0.05
    b.append(T(x1, ay + 36, "|ipTM 차이|", 10.5, "end", fill=SUB))
    return write_svg("fig04_결합축분포.svg", W, H, b)


# ──────────────────────────────────────────────────────────── 그림 5
def fig05_matrix(d: dict) -> Path:
    """두 축을 하나의 점수로 합치지 않은 이유가 이 배치에 들어 있습니다."""
    W, H = 920, 414
    b = [T(24, 34, "그림 5. 구조 축 × 결합 축 교차 판정", 15, weight="700"),
         T(24, 56, "측정 대상이 구조 편차와 결합 신뢰도로 달라 하나의 점수로 합치지 않았습니다. "
                   "어느 축에서 막혔는지가 다음에 할 일을 가릅니다.", 11.5, fill=SUB)]
    cx, cy, cw, ch = 250, 110, 320, 100
    b += [T(cx + cw / 2, cy - 14, "결합 축: 변동성 초과", 11.5, "middle", "700", SUB),
          T(cx + cw * 1.5 + 10, cy - 14, "결합 축: 변동성 내", 11.5, "middle", "700", SUB)]
    rows = ["구조 축: 변동성 초과", "구조 축: 변동성 내"]
    tre = d["st"][("TREM2", "rmsd_local8A")]
    pil = d["st"][("PILRA", "rmsd_local8A")]
    cells = [["해당 사례 없음",
              "TREM2 R62H  (구조 %.4f · 결합 %.2f)\nPILRA R78G  (구조 %.4f · 결합 %.2f)"
              % (tre["p"], d["bd"]["TREM2"]["p"], pil["p"], d["bd"]["PILRA"]["p"])],
             ["해당 사례 없음", "해당 사례 없음"]]
    for ri in range(2):
        b.append(T(cx - 16, cy + ri * (ch + 14) + ch / 2 + 4, rows[ri], 11.5, "end", "700", SUB))
        for ci in range(2):
            x = cx + ci * (cw + 10)
            y = cy + ri * (ch + 14)
            filled = bool(cells[ri][ci] != "해당 사례 없음")
            b.append(R(x, y, cw, ch, "#fdf1ea" if filled else PANEL,
                       SIG if filled else GRID, 4))
            if filled:
                for li, line in enumerate(cells[ri][ci].split("\n")):
                    b.append(T(x + 16, y + 36 + li * 26, line, 11.5, weight="700"))
                b.append(T(x + 16, y + 88, "구조는 초과, 결합은 미감별", 10.5, fill=SUB))
            else:
                b.append(T(x + cw / 2, y + ch / 2 + 5, "해당 사례 없음", 11.5, "middle", fill=NO))
    b += [R(24, 338, 872, 62, PANEL, GRID, 4),
          T(40, 362, "CD33 R69G 는 결합 파트너가 시알산이라 단백질-단백질 예측 설계 범위 밖입니다. "
                     "미측정은 미감별과 다른 상태이므로 칸에 넣지 않았습니다.", 11, fill=SUB),
          T(40, 386, "TREM2 는 도메인 전체 지표로는 구조 축도 변동성 내이므로, "
                     "이 칸에 확실히 놓이는 사례는 PILRA 하나입니다.", 11, fill=SUB)]
    return write_svg("fig05_판정매트릭스.svg", W, H, b)


# ──────────────────────────────────────────────────────────── 그림 6
def fig06_pvalues(d: dict) -> Path:
    """검정 5개의 p 를 한 축에 놓고 alpha·Bonferroni·도달 가능한 최소값을 같이 그립니다."""
    W, H = 920, 400
    x0, x1 = 300, 800
    lo, hi = 0.005, 1.0
    xf = lambda v: x0 + (math.log10(v) - math.log10(lo)) / (math.log10(hi) - math.log10(lo)) * (x1 - x0)
    items = [("%s %s · 구조 축" % (g, MUT[g]), d["st"][(g, "rmsd_local8A")]["p"],
              d["st"][(g, "rmsd_local8A")]["det"]) for g in GENES]
    items += [("%s · 결합 축" % label, d["bd"][gene]["p"], d["bd"][gene]["det"])
              for gene, _a, _b, label in COMPLEXES]
    b = [T(24, 34, "그림 6. 검정 5개의 p 값", 15, weight="700"),
         T(24, 56, "가로축은 로그. 구조 축 3개와 결합 축 2개로 검정은 모두 5개이므로 "
                   "Bonferroni 기준은 0.05 / 5 = 0.01 입니다.", 11.5, fill=SUB)]
    for v, lab, col, ly in ((0.05, "α = 0.05", SUB, 86), (0.01, "Bonferroni 0.01", INK, 86),
                            (1 / 126, "도달 가능한 최소 1/126", NO, 296)):
        tx = xf(v)
        b += [L(tx, 92, tx, 300, col, 1.3, 0.75, "4 3"),
              T(tx - (0 if ly < 200 else 6), ly, lab, 10, "middle" if ly < 200 else "end",
                "700", col)]
    for i, (lab, p, det) in enumerate(items):
        y = 120 + i * 36
        col = OK if det else NO
        b += [T(x0 - 18, y + 4, lab, 11.5, "end", "700"),
              L(x0, y, xf(p), y, col, 1.2, 0.5),
              C(xf(p), y, 6.5, col, "#ffffff", 1.5),
              T(xf(p) + (14 if p < 0.3 else -14), y + 4, pfmt(p), 11,
                "start" if p < 0.3 else "end", "700", col),
              T(896, y + 4, "기각" if det else "기각 실패", 10.5, "end", "700", col)]
    b.append(L(x0, 300, x1, 300, GRID, 1))
    for t in (0.005, 0.01, 0.05, 0.1, 0.5, 1.0):
        tx = xf(t)
        b += [L(tx, 300, tx, 305, GRID, 1), T(tx, 319, "%g" % t, 10, "middle", fill=SUB)]
    b += [R(24, 336, 872, 46, PANEL, GRID, 4),
          T(40, 362, "기각된 두 사례의 p 는 도달 가능한 최소값에 붙어 있습니다. "
                     "그보다 작은 p 를 주장하려면 조건당 모델 5개를 늘려야 합니다.", 11.5, fill=SUB)]
    return write_svg("fig06_p값.svg", W, H, b)


# ──────────────────────────────────────────────────────────── 그림 7
def fig07_confidence(d: dict) -> Path:
    """pTM 이 낮은 것과 변이 도메인이 또렷한 것이 같이 보여야 합니다. 그래서 두 칸으로 나눴습니다.

    두 지표는 눈금이 달라(0~1 과 0~100) 한 축에 못 올립니다.
    """
    W, H = 920, 430
    order = [("CD33", "WT"), ("CD33", "R69G"), ("PILRA", "WT"), ("PILRA", "R78G"),
             ("TREM2", "WT"), ("TREM2", "R62H")]
    rows = d["conf"]

    def rng(gene, allele, key):
        v = [float(r[key]) for r in rows
             if r["gene"] == gene and r["allele"] == allele and r["construct"] == "full"]
        return min(v), max(v)

    b = [T(24, 34, "그림 7. 모델 5개의 신뢰도 범위", 15, weight="700"),
         T(24, 56, "막대는 모델 5개의 최소~최대. pTM 이 0.44~0.60 으로 낮은 것은 무질서 구간 "
                   "때문이고, 변이가 있는 Ig 도메인은 또렷합니다.", 11.5, fill=SUB)]
    panels = [(118, 290, "pTM (전장)", [("ptm", SIG, "")], 0.40, 0.65, "%.2f", "%.2f", 0.05),
              (560, 250, "pLDDT", [("mean_plddt_domain", OK, "도메인 전체"),
                                   ("plddt_at_mut", SIG, "변이 부위")], 78.0, 100.0, "%.1f", "%.0f", 5.0)]
    for px, pw, title, keys, lo, hi, lfmt, tfmt, tick in panels:
        xf = lambda v, px=px, pw=pw, lo=lo, hi=hi: px + (v - lo) / (hi - lo) * pw
        b.append(T(px, 90, title, 12.5, weight="700"))
        for i, (gene, allele) in enumerate(order):
            y = 116 + i * 38
            if keys[0][0] == "ptm":
                b.append(T(px - 16, y + 10, "%s %s" % (gene, allele), 11, "end", "700"))
            for ki, (key, col, _lab) in enumerate(keys):
                mn, mx = rng(gene, allele, key)
                yy = y + ki * 15
                b += [L(xf(mn), yy, max(xf(mx), xf(mn) + 2.5), yy, col, 7.0, 0.85),
                      T(xf(mx) + 10, yy + 4,
                        (lfmt + "~" + lfmt) % (mn, mx) if mn != mx else lfmt % mn,
                        9.5, weight="700", fill=col)]
        ay = 116 + 6 * 38 + 6
        b.append(L(px, ay, px + pw, ay, GRID, 1))
        t = lo
        while t <= hi + 1e-9:
            tx = xf(t)
            b += [L(tx, ay, tx, ay + 5, GRID, 1), T(tx, ay + 19, tfmt % t, 10, "middle", fill=SUB)]
            t += tick
        for ki, (_key, col, lab) in enumerate(keys):
            if lab:
                b += [R(px + ki * 110, ay + 34, 16, 7, col, "none", 2),
                      T(px + ki * 110 + 22, ay + 41, lab, 10.5, weight="700", fill=col)]
    b.append(T(24, 410, "TREM2 R62H 의 도메인 pLDDT 최소값 83.1 은 모델 하나에서 나온 값입니다. "
                        "그 모델이 구조 축 처리군의 큰 값과 같은 모델입니다.", 10.5, fill=SUB))
    return write_svg("fig07_신뢰도.svg", W, H, b)


def main() -> int:
    if not RESULTS.is_dir():
        print("results/ 가 없습니다")
        return 1
    FIG.mkdir(exist_ok=True)
    d = load()
    made = [fig01_design(), fig02_structure(d), fig03_metric(d), fig04_binding(d),
            fig05_matrix(d), fig06_pvalues(d), fig07_confidence(d)]
    for p in made:
        print("%-28s %6d bytes" % (p.name, p.stat().st_size))
    print("그림 %d장" % len(made))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
