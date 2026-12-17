"""재실행 일치 확인 - 같은 입력으로 두 번 돌려 같은 표가 나오는지 봅니다.

실행
    python src/repro_check.py                  # 테스트만 (표준 라이브러리)
    python src/repro_check.py --full           # 저장소의 예측 결과로 집계를 두 번
    python src/repro_check.py --full --write-report

왜 두 번 돌리는지
    seed 를 박는 것이 목적이 아니라 "같은 입력에 같은 결과"가 목적입니다. 파일을 glob 으로
    모아 집계하는 코드는 사전 순회 순서나 경로가 결과에 섞이면 평균·순위가 흔들립니다.
    그래서 두 번째 실행은 조건을 하나 바꿉니다 - PYTHONHASHSEED 를 다른 값으로 두고,
    코드와 데이터를 복사한 임시 폴더 경로도 다르게 합니다.

비교 범위 (--full)
    collect_confidence.py  data/alphafold3 의 AlphaFold3 예측 결과 -> confidence_summary.csv
    make_slide_tables.py   위 CSV 와 RMSD·Boltz 표 -> slide_tables.md
    두 실행의 산출물을 바이트로 비교하고, 저장소에 커밋된 파일과도 대조합니다.

덮지 못하는 범위
    rmsd_analysis.py 는 PyMOL(별도 conda 환경)에서 구조를 정렬해 RMSD 를 계산합니다. 이 확인에는
    넣지 않고, 커밋된 rmsd_pairs.csv 를 입력으로 씁니다.
    analyze_boltz.py 의 입력(Boltz-2 실행 결과 폴더)은 용량 때문에 저장소에 없습니다. 커밋된
    boltz_iptm.csv 를 입력으로 씁니다.
    예측 자체(AlphaFold3 서버, Boltz-2 GPU 추론)는 재실행 대상이 아닙니다. 대신 저장소에 포함된
    예측 결과의 sha256 을 적어 둡니다.
    그림(PNG)은 생성 시각이 바이트에 섞여 재실행마다 달라지므로 비교하지 않습니다.
"""
import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

NL_JOIN = chr(10)
ROOT = Path(__file__).resolve().parents[1]
# 집계 스크립트가 입력으로 쓰는, 저장소에 들어 있는 파일
SEED_FILES = [
    ("results/rmsd_pairs.csv", "app/data/rmsd_pairs.csv"),
    ("results/boltz_iptm.csv", "app/data/boltz_iptm.csv"),
]
STEPS = ["collect_confidence.py", "make_slide_tables.py"]
# (생성물, 저장소의 대조 상대)
PRODUCTS = [
    ("results/confidence_summary.csv", "app/data/confidence_summary.csv"),
    ("results/slide_tables.md", "results/slide_tables.md"),
]


def run(args, cwd, hashseed):
    env = dict(os.environ)
    env["PYTHONHASHSEED"] = str(hashseed)
    env["PYTHONIOENCODING"] = "utf-8"
    env["MPLBACKEND"] = "Agg"
    p = subprocess.run([sys.executable, *[str(a) for a in args]], cwd=str(cwd), env=env,
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    return p.returncode, p.stdout, p.stderr


def norm(path):
    """줄바꿈만 맞춘 바이트."""
    return Path(path).read_bytes().replace(b"\r\n", b"\n")


def sha_dir(folder):
    """폴더 안 모든 파일의 내용을 경로 순서로 해시. 예측 결과의 무결성 기록용."""
    h = hashlib.sha256()
    for p in sorted(Path(folder).rglob("*")):
        if p.is_file():
            h.update(p.relative_to(folder).as_posix().encode())
            h.update(p.read_bytes())
    return h.hexdigest()


PATH_LIKE = re.compile(r"(?:[A-Za-z]:[\\/]|/)[^\s\"'()]{6,}")


ROW = re.compile(r"^[A-Z]\d{2} ")


def norm_out(text):
    """출력에서 경로와, 역방향 시험 표의 마지막 칸을 지웁니다.

    경로 - 두 조건을 서로 다른 임시 폴더에서 돌리므로, 출력에 임시 경로가 섞이면 내용이
    같아도 문자열이 달라집니다.

    마지막 칸 - selftest_mutations.py 의 "잡아낸 테스트" 칸은 실행마다 달라질 수 있습니다.
    M01 은 고정 시드 PRNG 를 난수로 바꾸는 변경이라, 그 상태에서 어느 테스트가 먼저
    걸리는지가 실행마다 다릅니다(변경 자체가 난수를 넣기 때문). 흔들리면 안 되는 것은
    기대·관측 판정이고, 그 판정은 앞 칸들에 있습니다. 그래서 판정까지만 비교합니다.
    """
    out = []
    for line in PATH_LIKE.sub("<경로>", text).strip().splitlines():
        if ROW.match(line):
            cols = re.split(r" {2,}", line.strip())
            line = " | ".join(cols[:4])
        out.append(line)
    return NL_JOIN.join(out)


def without_data(bad, report):
    for script in ("tests/test_detectability.py", "tests/selftest_mutations.py"):
        outs = []
        for hashseed in ("0", "12345"):
            d = Path(tempfile.mkdtemp(prefix="repro_nodata_"))
            try:
                rc, so, se = run([ROOT / script], d, hashseed)
                outs.append((rc, norm_out(so)))
            finally:
                shutil.rmtree(d, ignore_errors=True)
        if outs[0] != outs[1]:
            a, b = outs[0][1].splitlines(), outs[1][1].splitlines()
            where = next((f"{i + 1}번째 줄: {x!r} != {y!r}"
                          for i, (x, y) in enumerate(zip(a, b)) if x != y),
                         f"줄 수가 다름({len(a)} 대 {len(b)})")
            bad.append(f"{script} 의 판정이나 출력이 조건에 따라 달라짐 "
                       f"(종료 코드 {outs[0][0]}/{outs[1][0]}) - {where}")
        elif outs[0][0] != 0:
            # 두 실행이 서로 같아도 검사 자체가 실패(0 아님)했다면 통과로 적으면 안 됩니다.
            bad.append(f"{script} 가 두 조건에서 똑같이 실패함(종료 코드 {outs[0][0]}) "
                       "- 검사가 통과하지 못하는 상태다")
        else:
            report.append(f"{script} 를 두 조건(PYTHONHASHSEED 0/12345, 서로 다른 작업 폴더)으로 "
                          "돌려 종료 코드 0 와 출력 일치(경로 제외)")


def stage(dst):
    shutil.copytree(ROOT / "src", dst / "src",
                    ignore=shutil.ignore_patterns("__pycache__", "repro_check.py"))
    shutil.copytree(ROOT / "data" / "alphafold3", dst / "data" / "alphafold3")
    (dst / "results").mkdir(parents=True, exist_ok=True)
    for rel, src_rel in SEED_FILES:
        src = ROOT / src_rel
        if not src.is_file():
            return f"입력 파일을 찾지 못함: {src}"
        shutil.copy2(src, dst / rel)
    return None


def full(bad, report):
    report.append(f"`data/alphafold3` (AlphaFold3 예측 결과 126개 파일) 내용 해시 "
                  f"`{sha_dir(ROOT / 'data' / 'alphafold3')}`")
    tmp = Path(tempfile.mkdtemp(prefix="repro_"))
    runs = {}
    try:
        for name, hashseed in (("A", "0"), ("B", "12345")):
            d = tmp / f"run{name}_{hashseed}"
            err = stage(d)
            if err:
                bad.append(err)
                return
            for script in STEPS:
                rc, so, se = run([d / "src" / script], d, hashseed)
                if rc != 0:
                    bad.append(f"run{name} {script} 실패(코드 {rc})\n{se[-1200:]}")
                    return
            runs[name] = {rel: norm(d / rel) for rel, _ in PRODUCTS if (d / rel).is_file()}
            print(f"  run{name} 완료 (PYTHONHASHSEED={hashseed}, 산출물 {len(runs[name])}개)")

        a, b = runs["A"], runs["B"]
        off = [k for k in sorted(set(a) | set(b)) if a.get(k) != b.get(k)]
        if off:
            bad.append(f"두 실행의 산출물이 다름: {off}")
        else:
            report.append(f"collect_confidence.py + make_slide_tables.py 2회 실행 - 산출물 "
                          f"{len(a)}개가 바이트 단위로 일치")

        same, diff = [], []
        for rel, committed in PRODUCTS:
            if rel not in a:
                continue
            c = ROOT / committed
            if not c.is_file():
                continue
            (same if norm(c) == a[rel] else diff).append(committed)
        if diff:
            bad.append(f"커밋된 파일과 다름: {diff}"
                       " - 커밋된 산출물이 지금 코드의 결과와 어긋납니다")
        else:
            report.append(f"커밋된 파일 {len(same)}개와 바이트 단위로 일치: {same}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--write-report", action="store_true")
    ap.add_argument("--selftest", action="store_true",
                    help="이 검사 자체의 역방향 시험 - 일부러 고장 내고 미달이 뜨는지 봅니다")
    args = ap.parse_args()
    if args.selftest:
        return selftest()

    bad, report = [], []
    print("=== 재실행 일치 확인 ===")
    print(f"환경: python {sys.version.split()[0]}")

    print("\n[표준 라이브러리만 쓰는 범위]")
    without_data(bad, report)

    if args.full:
        print("\n[저장소의 예측 결과로 집계를 두 번]")
        full(bad, report)
    else:
        report.append("--full 을 주지 않아 집계 재실행은 건너뜀")

    print("\n=== 결과 ===")
    for line in report:
        print("  " + line)
    if bad:
        print("\n=== 어긋난 항목 ===")
        for line in bad:
            print("  " + line)
        print(f"\n재실행 일치 실패 - {len(bad)}건")
    else:
        print("\n재실행 일치 확인됨")

    if args.write_report and args.full:
        from datetime import date
        out = ROOT / "results" / "repro_report.md"
        lines = [
            "# 재실행 일치 확인 결과", "",
            f"확인 날짜 {date.today().isoformat()}. 생성 도구 `src/repro_check.py`.", "",
            "같은 입력으로 두 번 실행해 산출물을 바이트 단위로 비교한 기록. 두 번째 실행은 조건을 "
            "하나 바꿈 - `PYTHONHASHSEED` 를 다른 값으로 두고, 코드와 데이터를 복사한 임시 폴더 "
            "경로도 다르게 둠.", "",
            f"| 항목 | 값 |", "| --- | --- |", f"| python | {sys.version.split()[0]} |", "",
            "## 비교 결과", "", *[f"- {line}" for line in report], "",
        ]
        if bad:
            lines += ["## 어긋난 항목", "", *[f"- {line}" for line in bad], ""]
        lines += [
            "## 덮지 못한 범위", "",
            "- **예측 자체는 재실행 대상이 아닙니다.** AlphaFold3 는 외부 서버(AlphaFold Server)에서, "
            "Boltz-2 는 GPU 추론으로 얻은 결과임. 대신 저장소에 포함된 예측 결과의 내용 해시를 "
            "위에 적어 둠.",
            "- `src/rmsd_analysis.py` 는 PyMOL(별도 conda 환경)에서 구조를 정렬해 RMSD 를 계산합니다. "
            "이 확인에는 넣지 않고 커밋된 `rmsd_pairs.csv` 를 입력으로 씁니다.",
            "- `src/analyze_boltz.py` 의 입력(Boltz-2 실행 결과 폴더)은 용량 때문에 저장소에 없습니다. "
            "커밋된 `boltz_iptm.csv` 를 입력으로 씁니다.",
            "- 그림(PNG)과 PyMOL 렌더링은 생성 시각·렌더러 버전이 결과에 섞여 비교하지 않습니다.",
            "", ]
        out.write_text("\n".join(lines), encoding="utf-8")
        print(f"\n기록: {out}")

    return 1 if bad else 0



# ---------------------------------------------------------------- 이 검사의 역방향 시험

SELFTEST_CHECKER = "tests/test_detectability.py"   # without_data 가 두 조건으로 돌리는 대조 도구
SELFTEST_SELF = "src/repro_check.py"     # 이 파일의 저장소 안 경로


def _selftest_copy(dst):
    """git 이 추적하는 파일만 복사합니다. 데이터·가상환경·.git 은 빠집니다."""
    out = subprocess.run(["git", "-C", str(ROOT), "ls-files", "-z"],
                         capture_output=True, text=True, encoding="utf-8")
    if out.returncode != 0:
        raise RuntimeError("git ls-files 실패 - 저장소 안에서 실행해야 합니다")
    for rel in [r for r in out.stdout.split(chr(0)) if r]:
        src, tgt = ROOT / rel, dst / rel
        if not src.is_file():
            continue
        tgt.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, tgt)


def selftest():
    """일부러 고장 내고 이 검사가 미달을 내는지 봅니다.

    왜 필요한지
        재실행 일치 확인이 "통과" 라고 적는 것만 봐서는 그 판정이 실제로 작동하는지
        알 수 없습니다. 2026-12-06 에 대조 도구가 두 번 똑같이 실패해도 "종료 코드 1 과
        출력 일치" 가 통과 항목으로 적히고 전체 판정이 통과(0)로 끝나는 구멍이 있었습니다.
        실패를 두 번 똑같이 재현했다는 이유로 통과가 되는 셈이었습니다.

    대조(변조하지 않은 상태가 통과하는지)
        이 스크립트를 변조 없이 돌리는 것이 곧 대조이고, CI 가 그 실행을 이미 합니다.
        그래서 여기서는 변조한 쪽만 돌립니다. 둘을 같이 봐야 "변조를 잡습니다" 가 성립합니다.
    """
    cases = [
        ("S01 대조 도구가 0 이 아닌 코드로 끝남",
         ["raise SystemExit(3)"],
         "두 조건에서 똑같이 실패함"),
        ("S02 대조 도구의 출력이 조건에 따라 달라짐",
         ["import os as _o",
          "print('HASHSEED', _o.environ.get('PYTHONHASHSEED'))",
          "raise SystemExit(0)"],
         "조건에 따라 달라짐"),
    ]
    results = []
    for name, inject, expect in cases:
        d = Path(tempfile.mkdtemp(prefix="repro_selftest_"))
        try:
            _selftest_copy(d)
            target = d / SELFTEST_CHECKER
            if not target.is_file():
                results.append((name, False, f"대조 도구를 찾지 못함: {SELFTEST_CHECKER}"))
                continue
            # 대조 도구를 짧은 대체본으로 통째로 바꿉니다. 앞에 끼우는 방식은 쓰지 않습니다 -
            # 대상 파일에 from __future__ 가 있으면 "맨 앞에 와야 한다" 는 SyntaxError 가
            # 나고, 그러면 의도한 분기가 아니라 '종료 코드 0 아님' 분기로 떨어집니다
            # (marswalk/pipeline_selftest.py 20행에서 실제로 그렇게 됐습니다). 여기서 보는 것은
            # 대조 도구의 내용이 아니라 종료 코드와 출력이므로 대체본으로 충분합니다.
            target.write_text(chr(10).join(inject) + chr(10), encoding="utf-8")
            env = dict(os.environ)
            env["PYTHONHASHSEED"] = "0"
            p = subprocess.run([sys.executable, str(d / SELFTEST_SELF)], cwd=str(d), env=env,
                               capture_output=True, text=True, encoding="utf-8",
                               errors="replace")
            said = expect in (p.stdout + p.stderr)
            ok = p.returncode != 0 and said
            why = f"종료 코드 {p.returncode}"
            if not said:
                why += f', 기대 문구 "{expect}" 가 출력에 없음'
            results.append((name, ok, why))
        finally:
            shutil.rmtree(d, ignore_errors=True)

    print("=== 재실행 일치 검사의 역방향 시험 ===")
    print("변조한 사본에서 미달(종료 코드 0 아님)이 떠야 통과입니다.")
    print("")
    for name, ok, why in results:
        mark = "잡아냄" if ok else "놓침"
        print(f"  [{mark}] {name} - {why}")
    n = sum(1 for _, ok, _ in results if ok)
    print("")
    print(f"{n} / {len(results)} 통과")
    return 0 if n == len(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
