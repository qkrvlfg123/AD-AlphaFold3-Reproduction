"""재실행 일치 확인 - 같은 입력으로 두 번 돌려 같은 표가 나오는지 본다.

실행
    python src/repro_check.py                  # 테스트만 (표준 라이브러리)
    python src/repro_check.py --full           # 저장소의 예측 결과로 집계를 두 번
    python src/repro_check.py --full --write-report

왜 두 번 돌리는지
    seed 를 박는 것이 목적이 아니라 "같은 입력에 같은 결과"가 목적이다. 파일을 glob 으로
    모아 집계하는 코드는 사전 순회 순서나 경로가 결과에 섞이면 평균·순위가 흔들린다.
    그래서 두 번째 실행은 조건을 하나 바꾼다 - PYTHONHASHSEED 를 다른 값으로 두고,
    코드와 데이터를 복사한 임시 폴더 경로도 다르게 한다.

비교 범위 (--full)
    collect_confidence.py  data/alphafold3 의 AlphaFold3 예측 결과 -> confidence_summary.csv
    make_slide_tables.py   위 CSV 와 RMSD·Boltz 표 -> slide_tables.md
    두 실행의 산출물을 바이트로 비교하고, 저장소에 커밋된 파일과도 대조한다.

덮지 못하는 범위
    rmsd_analysis.py 는 PyMOL(별도 conda 환경)에서 구조를 정렬해 RMSD 를 계산한다. 이 확인에는
    넣지 않고, 커밋된 rmsd_pairs.csv 를 입력으로 쓴다.
    analyze_boltz.py 의 입력(Boltz-2 실행 결과 폴더)은 용량 때문에 저장소에 없다. 커밋된
    boltz_iptm.csv 를 입력으로 쓴다.
    예측 자체(AlphaFold3 서버, Boltz-2 GPU 추론)는 재실행 대상이 아니다. 대신 저장소에 포함된
    예측 결과의 sha256 을 적어 둔다.
    그림(PNG)은 생성 시각이 바이트에 섞여 재실행마다 달라지므로 비교하지 않는다.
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
    """출력에서 경로와, 역방향 시험 표의 마지막 칸을 지운다.

    경로 - 두 조건을 서로 다른 임시 폴더에서 돌리므로, 출력에 임시 경로가 섞이면 내용이
    같아도 문자열이 달라진다.

    마지막 칸 - selftest_mutations.py 의 "잡아낸 테스트" 칸은 실행마다 달라질 수 있다.
    M01 은 고정 시드 PRNG 를 난수로 바꾸는 변경이라, 그 상태에서 어느 테스트가 먼저
    걸리는지가 실행마다 다르다(변경 자체가 난수를 넣기 때문). 흔들리면 안 되는 것은
    기대·관측 판정이고, 그 판정은 앞 칸들에 있다. 그래서 판정까지만 비교한다.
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
            # 두 실행이 서로 같아도 검사 자체가 실패(0 아님)했다면 통과로 적으면 안 된다.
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
                       " - 커밋된 산출물이 지금 코드의 결과와 어긋난다")
        else:
            report.append(f"커밋된 파일 {len(same)}개와 바이트 단위로 일치: {same}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--write-report", action="store_true")
    args = ap.parse_args()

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
            "- **예측 자체는 재실행 대상이 아님.** AlphaFold3 는 외부 서버(AlphaFold Server)에서, "
            "Boltz-2 는 GPU 추론으로 얻은 결과임. 대신 저장소에 포함된 예측 결과의 내용 해시를 "
            "위에 적어 둠.",
            "- `src/rmsd_analysis.py` 는 PyMOL(별도 conda 환경)에서 구조를 정렬해 RMSD 를 계산함. "
            "이 확인에는 넣지 않고 커밋된 `rmsd_pairs.csv` 를 입력으로 씀.",
            "- `src/analyze_boltz.py` 의 입력(Boltz-2 실행 결과 폴더)은 용량 때문에 저장소에 없음. "
            "커밋된 `boltz_iptm.csv` 를 입력으로 씀.",
            "- 그림(PNG)과 PyMOL 렌더링은 생성 시각·렌더러 버전이 결과에 섞여 비교하지 않음.",
            "", ]
        out.write_text("\n".join(lines), encoding="utf-8")
        print(f"\n기록: {out}")

    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
