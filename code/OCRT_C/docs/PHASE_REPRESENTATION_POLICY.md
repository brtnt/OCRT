# Phase-function representation in OCRT

This policy, recorded on August 18, 2026, governs changes to phase-function code, input data and validation gates.

## Representation and acceptance

Use linear interpolation in scattering angle on a tabulated grid that resolves the forward peak. FR631 and the direct-truncation implementations follow this policy. Keep the validated expansion order in any remaining generalized or Legendre moment paths. Increasing the order of a finite expansion can produce Gibbs oscillations and negative reconstructed phase values.

Evaluate new or extended phase data on the stored grid and through the linear-interpolation consumer. Require normalized P11, P11 ≥ 0, |P12| ≤ P11 and |P33| ≤ P11. A reconstruction check such as positivity at L = 200 is a secondary criterion specific to a consumer that uses moments.

## Evidence behind the policy

The 330–1100 nm candidate `Detritus_Stramski2001_330_1100_CANDIDATE_REJECTED_L200.mie` passed the physical checks on its stored grid. The then-current constituent-mixture path reconstructed it at L = 200. Backward-angle P11 reached about −8.07 × 10⁻², and the successive-orders-of-scattering solver failed to converge and returned an error. The August 14 adoption decision recorded this limitation of the consumer in `DETRITUS_CANDIDATE_DECISION_KO.md`.

The August 14 audit in `05_DIAGNOSTICS/OCRT_PHASE_OSCILLATION_AUDIT_2026-08-14/` also found high-frequency oscillations, negative values and amplified errors in moment reconstructions of aerosol, EAP and detritus blocks whose stored values passed their checks.

Direct truncation handles the forward peak and renormalizes optical depth. The remaining angular distribution is read by linear interpolation on the dense grid. Interpolating between two nonnegative values yields a nonnegative value within their range.

## Operational rules

- Address a mismatch or performance issue by improving the linear-interpolation path. Keep the validated Greek-coefficient order. The policy specifically excludes raising L from 200 to 400 as a remedy.
- For new phase files, check physical bounds on the stored grid, the forward-angle density and actual results through the linear consumer. Apply the relevant reference-case bitwise checks, identities and cross-validation. A moment reconstruction failure alone does not invalidate the original table.
- Existing validated L = 200 paths, including constituent mixing where applicable, may retain their current representation. Attribute reconstruction failures to that representation where the raw table is sound. A move to linear interpolation must pass the same gates.
- Update this policy and record the reason whenever a change affects the phase representation.

## References

- `src/rt_value_phase.c` implements the value kernel. `src/rt_eap_mie_phase.c` reads the files. Source comments under `DIRECT_TRUNCATION` document truncation.
- The August 14 data revision under `02_ORIGINAL_REFERENCE_ARCHIVES` includes the detritus decision. `05_DIAGNOSTICS` contains the oscillation audit.
- `src/rt_spectral_contract.h` and `inputs/water_iop/SPECTRAL_SUPPORT_330_1100.json` document the 330–1100 nm spectral contract and its out-of-range checks.

[Korean translation](PHASE_REPRESENTATION_POLICY_KO.md)
