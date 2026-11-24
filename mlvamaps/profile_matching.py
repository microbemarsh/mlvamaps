from __future__ import annotations

import math

import numpy as np
from .allele_inference import CONFIDENCE_FIELDS


def repeat_is_comparable(row):
    """Only accepted observations are compared; legacy/assembly rows remain usable."""
    return (str(row.get("prior_only", "")).lower() not in {"true", "yes", "1"}
            and str(row.get("call_accepted", "")).lower() not in {"false", "no", "0"})


def _comparison_fingerprint(fingerprint, allele_rows):
    excluded = {str(row["locus_id"]) for row in allele_rows or [] if not repeat_is_comparable(row)}
    return {locus: value for locus, value in fingerprint.items() if locus not in excluded}


RESERVED_PROFILE_COLUMNS = {"profile_id", "strain_id", "metadata"}

PROFILE_MATCH_LOCUS_FIELDS = [
    "sample_id",
    "rank",
    "profile_id",
    "strain_id",
    "metadata",
    "locus_id",
    "called_repeat_count",
    "profile_repeat_count",
    "absolute_difference",
    "match_status",
    "profile_allele_probability",
]


def build_fingerprint(sample_id: str, allele_rows: list[dict], loci: list) -> tuple[list[dict], list[dict]]:
    by_locus = {row["locus_id"]: row for row in allele_rows}
    fingerprint = {"sample_id": sample_id}
    probabilistic = []
    for locus in loci:
        call = by_locus.get(locus.locus_id, {})
        value = call.get("called_repeat_count", "")
        fingerprint[locus.locus_id] = value
        probabilistic.append(
            {
                "sample_id": sample_id,
                "locus_id": locus.locus_id,
                "repeat_count": value,
                "posterior_probability": call.get("posterior_probability", 0.0),
                **{field: call[field] for field in CONFIDENCE_FIELDS if field in call},
            }
        )
    return [fingerprint], probabilistic


def _allele_probability_map(row: dict) -> dict[float, float]:
    probabilities = {}
    for entry in filter(None, str(row.get("allele_distribution", "")).split(";")):
        try:
            allele, probability = entry.rsplit(":", 1)
            probabilities[float(allele)] = float(probability)
        except (TypeError, ValueError):
            continue
    return probabilities


def match_profiles(
    sample_id: str,
    fingerprint: dict,
    profiles: list[dict],
    allele_rows: list[dict] | None = None,
) -> list[dict]:
    if not profiles:
        return []
    fingerprint = _comparison_fingerprint(fingerprint, allele_rows)
    probability_by_locus = {
        str(row["locus_id"]): _allele_probability_map(row)
        for row in allele_rows or [] if repeat_is_comparable(row)
    }
    locus_columns = [col for col in profiles[0] if col not in RESERVED_PROFILE_COLUMNS]
    # Numeric profile distance is the dominant path.  Compute the complete
    # profiles x loci matrix in NumPy and retain the scalar loop only for TSV
    # formatting and categorical compatibility.
    query_numeric = np.asarray(
        [float(fingerprint.get(locus)) if fingerprint.get(locus) not in ("", None) else np.nan for locus in locus_columns],
        dtype=np.float64,
    )
    profile_numeric = np.full((len(profiles), len(locus_columns)), np.nan)
    numeric = np.ones_like(profile_numeric, dtype=bool)
    for row_index, profile in enumerate(profiles):
        for column_index, locus in enumerate(locus_columns):
            value = profile.get(locus, "")
            if value in ("", None):
                continue
            try:
                profile_numeric[row_index, column_index] = float(value)
            except (TypeError, ValueError):
                numeric[row_index, column_index] = False
    comparable = np.isfinite(profile_numeric) & np.isfinite(query_numeric)[None, :] & numeric
    numeric_differences = np.abs(profile_numeric - query_numeric[None, :])
    vector_distances = np.where(comparable, numeric_differences, 0.0).sum(axis=1)
    rows = []
    locus_indexes = {locus: index for index, locus in enumerate(locus_columns)}
    for profile_index, profile in enumerate(profiles):
        matched = 0
        matched_locus_ids = []
        mismatched = []
        uncompared = []
        query_alleles = []
        profile_alleles = []
        locus_differences = []
        distance = float(vector_distances[profile_index])
        compared = 0
        negative_log_likelihood = 0.0
        scored_loci = 0
        for locus in locus_columns:
            called = fingerprint.get(locus, "")
            expected = profile.get(locus, "")
            if called not in ("", None):
                query_alleles.append(f"{locus}={called}")
            if expected not in ("", None):
                profile_alleles.append(f"{locus}={expected}")
            if called in ("", None) or expected in ("", None):
                uncompared.append(locus)
                continue
            compared += 1
            try:
                delta = abs(float(called) - float(expected))
            except ValueError:
                delta = 0.0 if str(called) == str(expected) else 1.0
            if delta == 0:
                matched += 1
                matched_locus_ids.append(locus)
            else:
                mismatched.append(locus)
                if not numeric[profile_index, locus_indexes[locus]]:
                    distance += delta
            locus_differences.append(f"{locus}={round(delta, 6)}")
            distribution = probability_by_locus.get(locus, {})
            if distribution:
                scored_loci += 1
                try:
                    probability = distribution.get(float(expected), 1e-9)
                except ValueError:
                    probability = 1.0 if str(called) == str(expected) else 1e-9
                negative_log_likelihood -= math.log(max(probability, 1e-9))
        confidence = matched / compared if compared else 0.0
        mean_nll = negative_log_likelihood / scored_loci if scored_loci else float("inf")
        rows.append(
            {
                "sample_id": sample_id,
                "match_type": "mlva_profile",
                "profile_id": profile.get("profile_id", ""),
                "reference_id": "",
                "best_profile_id": profile.get("profile_id", ""),
                "strain_id": profile.get("strain_id", ""),
                "metadata": profile.get("metadata", ""),
                "distance": round(distance, 4) if compared else "",
                "match_status": ("NO_OVERLAP" if not compared else "MISMATCH" if mismatched
                                 else "PARTIAL_MATCH" if uncompared else "FULL_MATCH"),
                "matched_loci": matched,
                "matched_locus_ids": ",".join(matched_locus_ids),
                "mismatched_loci": ",".join(mismatched),
                "uncompared_loci": ",".join(uncompared),
                "confidence": round(confidence, 6),
                "compared_loci": compared,
                "query_alleles": ";".join(query_alleles),
                "profile_alleles": ";".join(profile_alleles),
                "locus_differences": ";".join(locus_differences),
                "mean_negative_log_likelihood": (
                    round(mean_nll, 6) if math.isfinite(mean_nll) else ""
                ),
                "profile_probability_score": (
                    round(math.exp(-mean_nll), 6) if math.isfinite(mean_nll) else ""
                ),
            }
        )
    def score(row):
        return (row["distance"] if row["compared_loci"] else math.inf, -row["matched_loci"],
                row["mean_negative_log_likelihood"] if row["mean_negative_log_likelihood"] != "" else math.inf)

    ranked = sorted(rows, key=lambda row: (score(row), str(row["profile_id"])))
    previous = None
    unique_best = ranked[0]["compared_loci"] and (len(ranked) == 1 or score(ranked[0]) != score(ranked[1]))
    for position, row in enumerate(ranked, start=1):
        current = score(row)
        if current != previous:
            rank = position
        row["rank"] = rank if row["compared_loci"] else ""
        row["is_best_match"] = "yes" if position == 1 and unique_best else "no"
        previous = current
    return ranked


def best_profile_match(match_rows):
    """Return the unique closest profile when at least one locus was compared."""
    return match_rows[0] if match_rows and match_rows[0].get("is_best_match", "yes") == "yes" else {}


def sequence_reference_match_rows(rows: list[dict]) -> list[dict]:
    """Normalize alignment-based reference support for profile_matches.tsv."""
    normalized = []
    for fallback_rank, source in enumerate(rows, start=1):
        row = dict(source)
        reference_id = str(source.get("reference_id", ""))
        rank = source.get("rank", fallback_rank)
        compared = _numeric_count(source.get("compared_loci"))
        distance = source.get("distance", "")
        metadata = ";".join(
            f"{key}={source[key]}"
            for key in ("collection_date", "location", "source")
            if source.get(key) not in ("", None)
        )
        row.update(
            {
                "sample_id": source.get("sample_id", ""),
                "match_type": "mapping_reference",
                "profile_id": reference_id,
                "best_profile_id": reference_id,
                "reference_id": reference_id,
                "is_best_match": "yes" if _numeric_count(rank) == 1 else "no",
                "strain_id": "",
                "metadata": metadata,
                "distance": distance,
                "matched_loci": "",
                "matched_locus_ids": "",
                "mismatched_loci": "",
                "uncompared_loci": "",
                "confidence": source.get("locus_balanced_fraction", ""),
                "compared_loci": compared,
                "mean_negative_log_likelihood": "",
                "profile_probability_score": "",
                "query_alleles": "",
                "profile_alleles": "",
                "locus_differences": "",
                "rank": rank,
            }
        )
        normalized.append(row)
    return normalized


def _numeric_count(value) -> int:
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return 0


def profile_match_locus_rows(
    sample_id: str,
    fingerprint: dict,
    profiles: list[dict],
    match_rows: list[dict],
    allele_rows: list[dict] | None = None,
) -> list[dict]:
    """Expand ranked profile comparisons to one machine-readable row per locus."""
    fingerprint = _comparison_fingerprint(fingerprint, allele_rows)
    profile_by_id = {
        str(profile.get("profile_id", "")): profile for profile in profiles
    }
    probability_by_locus = {
        str(row["locus_id"]): _allele_probability_map(row)
        for row in allele_rows or [] if repeat_is_comparable(row)
    }
    rows = []
    for match in match_rows:
        profile_id = str(match.get("best_profile_id", ""))
        profile = profile_by_id.get(profile_id, {})
        for locus in (
            column
            for column in profile
            if column not in RESERVED_PROFILE_COLUMNS
        ):
            called = fingerprint.get(locus, "")
            expected = profile.get(locus, "")
            difference: float | str = ""
            status = "NOT_COMPARED"
            if called not in ("", None) and expected not in ("", None):
                try:
                    difference = abs(float(called) - float(expected))
                    status = "MATCH" if difference == 0 else "MISMATCH"
                except (TypeError, ValueError):
                    status = "MATCH" if str(called) == str(expected) else "MISMATCH"
                    difference = 0.0 if status == "MATCH" else 1.0
            expected_probability: float | str = ""
            if expected not in ("", None):
                try:
                    expected_probability = probability_by_locus.get(
                        locus, {}
                    ).get(float(expected), "")
                except (TypeError, ValueError):
                    expected_probability = ""
            rows.append(
                {
                    "sample_id": sample_id,
                    "rank": match.get("rank", ""),
                    "profile_id": profile_id,
                    "strain_id": profile.get("strain_id", ""),
                    "metadata": profile.get("metadata", ""),
                    "locus_id": locus,
                    "called_repeat_count": called,
                    "profile_repeat_count": expected,
                    "absolute_difference": difference,
                    "match_status": status,
                    "profile_allele_probability": expected_probability,
                }
            )
    return rows
