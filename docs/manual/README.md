# OCRT user manual

Start with the [English user manual (PDF)](OCRT_Manual_EN.pdf). Its LaTeX chapters are the source for the published manual. For newer features, see the [Rayleigh LUT workflow](examples/RAYLEIGH_LUT_350_1100_EN.md) and the [coupled inelastic build and run guide](../technical/OCRT_INELASTIC_INSTALL.md).

| Document | File |
|---|---|
| English PDF | [OCRT_Manual_EN.pdf](OCRT_Manual_EN.pdf) |
| Korean PDF | [OCRT_Manual_KO.pdf](OCRT_Manual_KO.pdf) |
| Sources and build instructions | [latex/README.md](latex/README.md) |
| English entry point | [latex/ocrt_manual_en.tex](latex/ocrt_manual_en.tex) |
| Korean entry point | [latex/ocrt_manual_ko.tex](latex/ocrt_manual_ko.tex) |
| Executable examples | [examples/](examples/) |
| Rayleigh LUT workflow | [Build the 350–1100 nm Rayleigh LUT](examples/RAYLEIGH_LUT_350_1100_EN.md) |
| C solver reference | [Optical inputs, phase functions and output variables](../../code/OCRT_C/docs/README.md) |

## Updating

Write and maintain the complete English chapter in `latex/en/`. Korean translation is optional for new documentation. When a translation exists in `latex/ko/`, update it alongside the English chapter. Run this command from the repository root to rebuild from the LaTeX sources and stored figure data.

```bash
python docs/manual/latex/build.py
```

On Linux, use `python3` if `python` is unavailable. See the [build instructions](latex/README.md) for XeLaTeX, fonts and Windows/WSL support. Both PDFs are written to this directory. Keep option names, units and defaults consistent between editions, and review the rendered pages after updates.

## Contents

The opening **Quick start** covers minimal setup, one calculation, a 12-row Rayleigh LUT, and expected success checks, with Linux/WSL and Windows PowerShell commands.

1. Concepts and viewing geometry, including the RAA convention
2. Installation and first run
3. Complete C option reference
4. Input files and batch CSV contracts
5. Output formats and interpretation
6. Verification, troubleshooting and provenance

Detailed applications and the introduction and usage of code calling OCRT are collected in the appendices. Short option syntax and file-format samples remain with their definitions in the main chapters.

| Appendix | Contents |
|---|---|
| A | Worked examples and LUT generation |
| B | Python and batch data generation |
| C | 10 core worked examples |
| D | C LUT example utility |
| E | Environment-variable source index |

The manual includes 12 vector figures covering SZA, VZA and RAA, the sea surface, direct glint, pressure and gases, the AOD reference wavelength, water models, output grids and internal numerical resolution, and output levels and normalization. The editable figures and plotted data are under [latex/figures/](latex/figures/README.md). The azimuth plot uses C solver output and can be regenerated with [generate_figure_data.py](examples/generate_figure_data.py). Appendix C and the [examples guide](examples/README.md) describe the core examples and their runner.

The current Appendix C and default runner catalogue contain **10 examples and 13 C invocations**: R01, R02, R07, R21, R26, R28, R36, R38, R39 and R40. The [verification summary](examples/verification_core_examples.json) selects unchanged commands from execution records dated 2026-09-11; it does not claim new solver runs on 2026-09-12. Execution and output checks are distinct from establishing physical accuracy for all conditions.

The [review list](review/README.md) describes all original 40 examples. The other 30 are deferred and excluded from the current manual and default runner catalogue; add them after review. Original LaTeX, the full catalogue and the historical 49-invocation record are preserved under `review/recipes_2026-09-12/`. The `review/` directory is not a PDF build input.

**OCRT RAA=180° is the direct-sunglint branch.** Read Chapter 1 to confirm the angle conversions and the sign of Stokes U.

The source baseline is `54861c68e35ec5aaa3938fad53e93dc2dfa7eb1d`, C documentation release v1.11.1. The original manual draft of 2026-09-11 used numbered Markdown files (`01_*.md` through `08_*.md`) and `03_environment_index.md`. Update the LaTeX sources and rebuild the PDFs for future editions.

---

# OCRT 사용자 매뉴얼

[영문 사용자 매뉴얼 (PDF)](OCRT_Manual_EN.pdf)에서 시작한다. 배포하는 매뉴얼의 원본은 LaTeX로 작성한 각 장이다. 이후 추가된 기능은 [Rayleigh LUT 생성 방법](examples/RAYLEIGH_LUT_350_1100_KO.md)과 [비탄성 결합 모델 빌드·실행 안내](../technical/OCRT_INELASTIC_INSTALL.md)를 참조한다.

| 문서 | 파일 |
|---|---|
| 영문판 PDF | [OCRT_Manual_EN.pdf](OCRT_Manual_EN.pdf) |
| 한글판 PDF | [OCRT_Manual_KO.pdf](OCRT_Manual_KO.pdf) |
| LaTeX 원본과 빌드 안내 | [latex/README.md](latex/README.md) |
| 영문판 진입 파일 | [latex/ocrt_manual_en.tex](latex/ocrt_manual_en.tex) |
| 한글판 진입 파일 | [latex/ocrt_manual_ko.tex](latex/ocrt_manual_ko.tex) |
| 실행 가능한 예시 | [examples/](examples/) |
| Rayleigh LUT 생성 방법 | [350–1100 nm Rayleigh LUT 생성](examples/RAYLEIGH_LUT_350_1100_KO.md) |
| C 계산기 참고 문서 | [광학 입력, 위상함수와 출력 변수](../../code/OCRT_C/docs/README.md) |

## 업데이트

`latex/en/`에서 해당 장의 내용을 영어로 빠짐없이 작성하고 유지한다. 새 문서의 한글 번역은 선택 사항이다. `latex/ko/`에 번역이 있으면 영문 수정과 함께 갱신한다. 저장소 최상위에서 다음 명령을 실행해 LaTeX 원본과 저장된 그림 자료로 PDF를 다시 생성한다.

```bash
python docs/manual/latex/build.py
```

Linux에서 `python`이 없으면 `python3`를 사용한다. XeLaTeX와 글꼴 설치, Windows/WSL 실행 방법은 [빌드 안내](latex/README.md)를 따른다. 출력은 이 디렉토리의 한글·영문 PDF다. 옵션·단위·기본값을 바꾸면 두 언어판을 함께 수정하고 페이지 배치도 확인한다.

## 구성

매뉴얼 앞부분의 **빠른 시작(Quick start)**은 최소 준비, 단일 계산, 12행 Rayleigh LUT 생성과 정상 실행 확인을 안내한다. Linux/WSL과 Windows PowerShell 명령을 함께 제공한다.

1. 기본 개념과 관측 기하
2. 설치와 첫 실행
3. C 실행 프로그램 전체 옵션
4. 입력 파일과 배치 CSV 계약
5. 출력 형식과 결과 해석
6. 검증·문제 해결·문서 근거

상세 활용 예시와 OCRT를 호출하는 코드의 소개·사용법은 부록에 모았다. 본문의 짧은 옵션 문법과 파일 형식 샘플은 해당 기능 설명에 포함된다.

| 부록 | 내용 |
|---|---|
| A | 상세 실행 예시와 LUT 제작 |
| B | Python 사용과 배치 자료 생성 |
| C | 핵심 사용 예시 10개 |
| D | C LUT 예시 도구 |
| E | 환경변수 소스 색인 |

관측기하와 주요 옵션, 출력 높이·정규화를 설명하는 벡터 그림 12개를 포함한다. SZA/VZA와 RAA, 해면 경계, 직달 글린트, 압력과 기체, AOD 기준 파장, 수중 모델, 출력 격자와 내부 계산을 그림으로 구분한다. 실제 C 계산에서 얻은 RAA 곡선과 재생성 도구도 함께 제공한다.

현재 부록 C와 기본 실행 목록은 R01, R02, R07, R21, R26, R28, R36, R38, R39, R40의 **10개 예시·13개 C 호출**이다. [검증 요약](examples/verification_core_examples.json)은 2026-09-11의 실행 기록에서 변경 없는 13개 명령을 선별한 것으로, 2026-09-12에 새로 실행했다는 뜻은 아니다. 실행 및 출력 검사는 모든 조건의 물리적 정확도 검증과 구분한다.

원래 40개 각각의 설명과 유지·보류 상태는 [검토 목록](review/README.md)에 있다. 나머지 30개는 현재 매뉴얼과 기본 실행 목록에서 제외했으며 검토 후 추가한다. 원본 LaTeX, 전체 카탈로그와 49건의 과거 검증 기록은 `review/recipes_2026-09-12/`에 보존한다. `review/`는 PDF 빌드 입력이 아니다.

**OCRT RAA=180°는 선글린트 가지다.** 각도 변환과 Stokes U의 부호는 1장을 읽고 확인한다.

기준 소스는 `54861c68e35ec5aaa3938fad53e93dc2dfa7eb1d`, C 문서 릴리스는 v1.11.1이다. 기존 `01_*.md`부터 `08_*.md`, `03_environment_index.md`는 2026-09-11의 최초 Markdown 초안 기록이다. 앞으로는 LaTeX 원본과 PDF를 갱신한다.
