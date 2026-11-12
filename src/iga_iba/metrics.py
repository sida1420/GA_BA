"""Membership evaluation without inventing a clustering partition."""

from .types import Bicluster


def cell_jaccard(predicted: Bicluster, reference: Bicluster) -> float:
    intersection = len(set(predicted.rows) & set(reference.rows)) * len(
        set(predicted.columns) & set(reference.columns)
    )
    union = (
        len(predicted.rows) * len(predicted.columns)
        + len(reference.rows) * len(reference.columns)
        - intersection
    )
    if union == 0:
        raise ValueError("Cell Jaccard requires a nonempty union")
    return intersection / union


def result_metrics(predicted: Bicluster, reference: Bicluster | None) -> dict[str, object]:
    metrics = {}
    for name in ("fmi", "ari", "silhouette", "davies_bouldin"):
        reason = (
            "No reference partition is defined"
            if name in ("fmi", "ari")
            else "One bicluster does not define a multi-cluster partition"
        )
        metrics[name] = {"value": None, "status": "unavailable", "reason": reason}
    metrics["cell_jaccard"] = (
        {"value": cell_jaccard(predicted, reference), "status": "available", "reason": None}
        if reference is not None
        else {"value": None, "status": "unavailable", "reason": "No known bicluster membership"}
    )
    return metrics
