# 재실행 일치 확인 결과

확인 날짜 2026-12-06. 생성 도구 `src/repro_check.py`.

같은 입력으로 두 번 실행해 산출물을 바이트 단위로 비교한 기록. 두 번째 실행은 조건을 하나 바꿈 - `PYTHONHASHSEED` 를 다른 값으로 두고, 코드와 데이터를 복사한 임시 폴더 경로도 다르게 둡니다.

| 항목 | 값 |
| --- | --- |
| python | 3.14.5 |

## 비교 결과

- tests/test_detectability.py 를 두 조건(PYTHONHASHSEED 0/12345, 서로 다른 작업 폴더)으로 돌려 종료 코드 0 와 출력 일치
- tests/selftest_mutations.py 를 두 조건(PYTHONHASHSEED 0/12345, 서로 다른 작업 폴더)으로 돌려 종료 코드 0 와 출력 일치
- `data/alphafold3` (AlphaFold3 예측 결과 126개 파일) 내용 해시 `30822653379ad813317f49b5b58e25ecd1b165df2a733653d0fe9c104b69c7e6`
- collect_confidence.py + make_slide_tables.py 2회 실행 - 산출물 2개가 바이트 단위로 일치
- 커밋된 파일 2개와 바이트 단위로 일치: ['app/data/confidence_summary.csv', 'results/slide_tables.md']

## 덮지 못한 범위

- **예측 자체는 재실행 대상이 아닙니다.** AlphaFold3 는 외부 서버(AlphaFold Server)에서, Boltz-2 는 GPU 추론으로 얻은 결과입니다. 대신 저장소에 포함된 예측 결과의 내용 해시를 위에 적어 둡니다.
- `src/rmsd_analysis.py` 는 PyMOL(별도 conda 환경)에서 구조를 정렬해 RMSD 를 계산합니다. 이 확인에는 넣지 않고 커밋된 `rmsd_pairs.csv` 를 입력으로 씁니다.
- `src/analyze_boltz.py` 의 입력(Boltz-2 실행 결과 폴더)은 용량 때문에 저장소에 없습니다. 커밋된 `boltz_iptm.csv` 를 입력으로 씁니다.
- 그림(PNG)과 PyMOL 렌더링은 생성 시각·렌더러 버전이 결과에 섞여 비교하지 않습니다.
