# Coverage ratchet

The full-package gate blocks at the floor recorded in
[`reports/coverage_ratchet_2026-10-27.json`](reports/coverage_ratchet_2026-10-27.json).
The default in `scripts/package/test.sh` (`COVERAGE_MINIMUM`) must match that
receipt; `tests/quality/test_coverage_ratchet.py` enforces the agreement so the
gate cannot drift from its measured basis.

## Receipt and current step

| Field | Value |
| --- | --- |
| Hosted receipt | GitHub Actions `Test Suite`, run `40594851520` (2026-10-27) |
| Measured aggregate coverage | 75.91% |
| Previous blocking floor | 74.90% |
| Current blocking floor | **75.90%** |
| Next announced floor | 80.00% (requires a fresh hosted receipt) |
| Module waivers | none |

Raising the floor from 74.90% to 75.90% is the announced ratchet step: a
regression below the measured hosted baseline now fails the default coverage
gate. Coverage below 75.90% cannot pass locally or in CI.

## Incremental plan toward 90%

| Step | Floor | Required evidence before raising |
| --- | ---: | --- |
| 1 | 74.90% → 75.90% | Recorded hosted receipt 40594851520: 75.91% (this step) |
| 2 | 75.90% → 80.00% | New hosted full-suite receipt and added maintained-domain tests; record per-domain receipts below |
| 3 | 80.00% → 85.00% | Hosted receipt with maintained-domain increments and reviewed module status |
| 4 | 85.00% → 90.00% | Hosted receipt reaching the 90% baseline or explicit reviewed module waivers |

Per-domain receipts are attached to the release PR/release evidence when each
step is raised. Until then the next floor is announced but not blocking.
Scientific accuracy limits are tracked separately in
[`SCIENTIFIC_ACCURACY_LIMITS.md`](SCIENTIFIC_ACCURACY_LIMITS.md).

## How to raise the floor

1. Run the hosted full-suite coverage job and record its run id and measured
   percentage in a new `docs/reports/coverage_ratchet_YYYY-MM-DD.json` receipt.
2. Update `COVERAGE_MINIMUM` in `scripts/package/test.sh`, this page,
   [`tests/README.md`](../tests/README.md), [`docs/testing.md`](testing.md) and
   `.github/workflows/README.md` together.
3. Add or update per-domain receipts for the tests that justify the step and
   run `pytest tests/quality/test_coverage_ratchet.py`.
