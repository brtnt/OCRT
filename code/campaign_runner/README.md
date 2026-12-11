# Polarization-sensitivity campaign runner

This directory documents the 22 August 2026 OCRT campaign package. With its archived runtime and data installed, you can run the 15-case pure-Rayleigh reference or use a recovered command matrix to reproduce the historical polarization campaign. For a new installation of the current OCRT release, use the [repository quick start](../../QUICKSTART.md).

Start with the [campaign run guide](README_FIRST_KO.md). Its English instructions cover file placement, setup, Windows/WSL and Linux commands, output, and resuming a campaign. The Korean edition follows the English text in the same file.

| Task | Guide |
| --- | --- |
| Locate the core archives and required data parts | [Package layout](PACKAGE_LAYOUT.md) |
| Check PSSA, water phase functions and worker settings | [Scientific and numerical settings](docs/SOURCE_BASIS.md) |
| Recover the missing 8,045-case command matrix | [Historical matrix recovery](docs/EXACT_HISTORICAL_MATRIX_BLOCKER.md) |
| Read results, check provenance and estimate storage | [Output storage and verification](docs/OUTPUT_STORAGE_POLICY.md) |

The packaged 15-case matrix can be inspected in [matrices/PURE_RAYLEIGH_15RUN_MATRIX.csv](matrices/PURE_RAYLEIGH_15RUN_MATRIX.csv). The full historical matrix was not included. The Git checkout also omits the original core runtime archives and external data parts required by the setup commands.

## 한국어

2026년 8월 22일 캠페인의 [실행 안내](README_FIRST_KO.md)는 영문 뒤에 한국어 전문을 제공합니다. [배포 파일 구성](PACKAGE_LAYOUT_KO.md), [계산 설정](docs/SOURCE_BASIS_KO.md), [행렬 복원](docs/EXACT_HISTORICAL_MATRIX_BLOCKER_KO.md), [결과 저장](docs/OUTPUT_STORAGE_POLICY_KO.md)의 한국어 원본도 볼 수 있습니다.
