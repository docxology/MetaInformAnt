"""Read-only technology audit with verified quantification reuse."""

from pathlib import Path

from metainformant.rna.engine.cohort import (
    CohortError,
    audit_cohort_technology,
    verify_cohort_configs,
    verify_species_reference,
)
from metainformant.rna.engine.provenance import (
    REUSABLE_QUANT_STATUSES,
    build_species_reuse_context,
)


def audit_verified_reuse(
    cohort,
    config_dir,
    data_root,
    species,
    *,
    requantification_policy="preserve",
):
    """Accept flagged technology only for deeply verified reusable outputs.

    Does not modify cohort membership, exclusions, or progress state.
    Other requantification policies retain the strict technology audit.
    """

    if requantification_policy not in (
        "preserve", "version-drift", "all"
    ):
        raise ValueError("Invalid requantification policy")

    config_dir = Path(config_dir)
    data_root = Path(data_root)

    baseline = audit_cohort_technology(cohort, species)

    verify_cohort_configs(
        cohort, config_dir, baseline["species"]
    )

    inactive = set()
    evidence = []
    contexts = {}

    if requantification_policy == "preserve":

        for record in baseline["records"]:

            if record["status"] == "supported":
                continue

            name = record["species"]
            accession = record["accession"]

            if name not in contexts:

                reference = verify_species_reference(
                    cohort, data_root, name
                )

                if not reference.ok:
                    raise CohortError(
                        f"{name}: {reference.reason}"
                    )

                entry = cohort.entry(name)

                contexts[name] = build_species_reuse_context(
                    name,
                    config_dir / entry.config_name,
                    cohort_id=cohort.cohort_id,
                    reference_index_sha256=entry.index_sha256,
                    reference_index_name=entry.index_name,
                )

            sample_dir = (
                data_root / name / "work" / "quant" / accession
            )

            if sample_dir.is_symlink() or not sample_dir.is_dir():
                result = {
                    "status": "unavailable",
                    "reason": "No regular sample directory",
                }
            else:
                result = contexts[name].classify(
                    sample_dir,
                    accession,
                    verify_content=True,
                )

            accepted = result["status"] in REUSABLE_QUANT_STATUSES

            if accepted:
                inactive.add((name, accession))

            evidence.append({
                "species": name,
                "accession": accession,
                "technology_status": record["status"],
                "quantification_status": result["status"],
                "reason": result.get("reason"),
                "quantification_file": result.get(
                    "quantification_file"
                ),
                "accepted_for_reuse": accepted,
            })

    report = audit_cohort_technology(
        cohort,
        baseline["species"],
        inactive_tasks=inactive,
    )

    report["original_counts"] = baseline["counts"]
    report["verified_technology_reuse"] = evidence
    report["requantification_policy"] = requantification_policy

    return report


def main():
    """Read-only launcher entry point."""
    import argparse
    import json
    import sys

    from metainformant.rna.engine.cohort import load_frozen_cohort

    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--cohort-definition")
    parser.add_argument("--cohort-definition-sha256", required=True)
    parser.add_argument("--config-dir", required=True)
    parser.add_argument("--data-root", required=True)
    parser.add_argument("--species", action="append")
    parser.add_argument(
        "--requantification-policy",
        choices=("preserve", "version-drift", "all"),
        default="preserve",
    )
    args = parser.parse_args()

    try:
        cohort = load_frozen_cohort(
            args.cohort,
            definition_path=args.cohort_definition,
            expected_definition_sha256=args.cohort_definition_sha256,
        )
        report = audit_verified_reuse(
            cohort,
            args.config_dir,
            args.data_root,
            args.species,
            requantification_policy=args.requantification_policy,
        )
    except (CohortError, OSError, ValueError) as error:
        print(str(error), file=sys.stderr)
        return 2

    problems = [
        row for row in report["records"]
        if row["status"] not in {"supported", "inactive"}
    ]

    print(json.dumps({
        "ok": report["ok"],
        "original_counts": report["original_counts"],
        "counts": report["counts"],
        "verified_technology_reuse": report["verified_technology_reuse"],
        "problems": problems,
    }, indent=2))

    return 0 if report["ok"] else 3


if __name__ == "__main__":
    raise SystemExit(main())
