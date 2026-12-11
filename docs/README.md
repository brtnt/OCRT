# OCRT documentation guide

Start with the [OCRT user manual (English PDF)](manual/OCRT_Manual_EN.pdf) to install and run OCRT. The [manual index](manual/README.md) lists worked examples and the [LaTeX sources](manual/latex/README.md). A [Korean translation (PDF)](manual/OCRT_Manual_KO.pdf) is also available.

| Directory | Contents | When to read |
|---|---|---|
| [manual/](manual/README.md) | English and Korean PDFs and the LaTeX sources. Basic concepts, angle conventions, installation, the complete option reference, examples, input/output formats, Python batch processing | When installing for the first time, or when producing calculations and LUTs |
| [technical/](technical/) | Technical records on the physical model, spectral data, algorithm changes and performance improvements | When the implementation rationale or the background of a model change is needed |
| [validation/](validation/) | Validation records by feature: comparison experiments, error analyses, the IPSS replacement record and figures, and others | When checking the validation conditions and limits of a specific result, or looking for the record of an individual development task |
| [status/](status/README.md) | Development status log (cumulative) and the work hand-over note (inventory of what is in git and what stays local, build and gate procedure, open items) | When continuing development, or when checking what is still open |

`technical/`, `validation/` and `status/` record the state at the time they were written. For the current usage, consult the manual together with the source of the corresponding version. Do not assume that the options and defaults in older documents match the current code.

## Writing and publishing documentation

English is the default for all user documentation. Write and maintain each new or revised guide in English, including prerequisites, commands, expected results and troubleshooting. A Korean translation is optional. Place it after the complete English text or in a separate Korean edition, and keep it in sync when the English instructions change.

Publish the user manual, its PDFs, LaTeX sources and worked examples on GitHub. Keep unpublished manuscript drafts, their source files, figures and manuscript-specific handover notes in the private local `docs/paper/` directory.

## Related locations

- [Repository guide](../README.md)
- [Technical documents inside the C code](../code/OCRT_C/docs/)
- [Python code and documents](../code/OCRT_Python/)
- [Development status record](status/OCRT_MIGRATION_STATUS_2026-08-23.md)
- [Work handover and data inventory](status/MIGRATION_README_2026-09-05_KO.md)

When adding a new document, put execution procedures for users in `manual/`, implementation descriptions in `technical/`, and comparison conditions, numerical results and the records of individual work items in `validation/`.

---

# OCRT 문서 안내

OCRT의 설치와 실행은 [사용자 매뉴얼 (영문 PDF)](manual/OCRT_Manual_EN.pdf)에서 시작한다. [매뉴얼 색인](manual/README.md)에서 실행 예제와 [LaTeX 원본](manual/latex/README.md)을 찾을 수 있다. [한글 번역판 (PDF)](manual/OCRT_Manual_KO.pdf)도 제공한다.

| 디렉토리 | 내용 | 읽는 시점 |
|---|---|---|
| [manual/](manual/README.md) | 영문·한글 PDF와 LaTeX 원본. 기본 개념, 각도 규약, 설치, 전체 옵션, 예시, 입출력 형식, Python 배치 | 처음 설치하거나 계산·LUT를 만들 때 |
| [technical/](technical/) | 물리 모델, 스펙트럼 자료, 알고리즘 변경, 성능 개선에 관한 기술 기록 | 구현 근거나 모델 변경의 배경이 필요할 때 |
| [validation/](validation/) | 비교 실험, 오류 분석, IPSS 교체 기록과 그림 등 기능별 검증 기록 | 특정 결과의 검증 조건과 한계를 확인하거나 개별 개발 작업의 기록을 찾을 때 |
| [status/](status/README.md) | 개발 상태 문서(누적)와 작업 인계 문서(git 에 있는 것과 로컬에만 있는 것의 목록, 빌드·게이트 절차, 남은 과제) | 개발을 이어가거나 미결 항목을 확인할 때 |

`technical/`, `validation/`, `status/`는 작성 당시 상태를 기록한 자료다. 현재 실행법은 매뉴얼과 해당 버전 소스를 함께 확인한다. 과거 문서의 옵션·기본값이 현재 코드와 같다고 가정하지 않는다.

## 문서 작성과 공개

모든 사용자 문서의 기본 언어는 영어다. 문서를 새로 쓰거나 고칠 때는 준비 사항, 실행 명령, 예상 결과, 오류 해결 방법까지 영어로 작성하고 유지한다. 한글 번역은 선택 사항이다. 제공할 때는 영문 설명이 끝난 뒤에 덧붙이거나 별도 한글판으로 두고, 영문 사용법이 바뀌면 번역도 갱신한다.

사용자 매뉴얼과 그 PDF, LaTeX 원본, 실행 예제는 GitHub에 공개한다. 작성 중인 논문과 그 원본, 그림, 논문 전용 인계 문서는 로컬 비공개 디렉터리 `docs/paper/`에 보관한다.

## 관련 위치

- [저장소 전체 안내](../README.md)
- [C 코드 내부 기술 문서](../code/OCRT_C/docs/)
- [Python 코드와 문서](../code/OCRT_Python/)
- [개발 상태 기록](status/OCRT_MIGRATION_STATUS_2026-08-23.md)
- [작업 인계 및 자료 목록](status/MIGRATION_README_2026-09-05_KO.md)

새 문서를 추가할 때는 사용자에게 필요한 실행 절차는 `manual/`, 구현 설명은 `technical/`, 비교 조건·수치 결과와 개별 작업 기록은 `validation/`에 둔다.
