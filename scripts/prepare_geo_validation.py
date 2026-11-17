"""Freeze fresh GEO matrices with reproducible probe-to-ORF mappings."""

import csv
import gzip
import hashlib
import io
import math
from collections import Counter
from pathlib import Path

from scripts.prepare_geo_holdout import ORF

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo"
SERIES = {
    "GSE28": ("GPL57", ("GSM888", "GSM890", "GSM891", "GSM892", "GSM887", "GSM889", "GSM893")),
    "GSE13097": ("GPL4565", tuple(f"GSM{i}" for i in range(327769, 327776))),
}


def read_table(path, label):
    metadata, values = {}, []
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        for row in rows:
            if row == [f"!{label}_table_begin"]:
                break
            if row and row[0].startswith("!"):
                metadata.setdefault(row[0], row[1:])
        else:
            raise ValueError(f"Missing {label} table in {path.name}")
        for row in rows:
            if row == [f"!{label}_table_end"]:
                break
            if row:
                values.append(row)
        else:
            raise ValueError(f"Missing {label} table end in {path.name}")
    if len(values) < 2 or any(len(row) != len(values[0]) for row in values):
        raise ValueError(f"Incomplete {label} table in {path.name}")
    return metadata, values[0], values[1:]


def eligible_rows(rows, probe_to_orf, columns):
    # Count all mapped occurrences before checking their expression values.
    mapped = [(probe_to_orf.get(row[0], ""), row) for row in rows]
    counts = Counter(orf for orf, _ in mapped)
    eligible = []
    for orf, row in mapped:
        if not ORF.fullmatch(orf) or counts[orf] != 1:
            continue
        try:
            values = [float(row[index + 1]) for index in columns]
        except ValueError:
            continue
        if all(math.isfinite(v) for v in values) and max(values) - min(values) > 1e-12:
            eligible.append((orf, row[0], values))
    return eligible


def freeze_matrix(accession, platform, selected_samples, *, directory=DATA):
    from iga_iba.data import load_expression
    from iga_iba.results import dataset_fingerprint
    from scripts.tune_optimizer_variants import freeze_json

    raw = directory / f"{accession}_series_matrix.txt.gz"
    annotation = directory / f"{platform}_family.soft.gz"
    metadata, headers, rows = read_table(raw, "series_matrix")
    _, fields, probes = read_table(annotation, "platform")
    id_index, orf_index = fields.index("ID"), fields.index("ORF")
    ids = Counter(row[id_index] for row in probes)
    probe_to_orf = {
        row[id_index]: row[orf_index].strip().upper() for row in probes if ids[row[id_index]] == 1
    }
    samples = metadata["!Sample_geo_accession"]
    if headers != ["ID_REF", *samples] or len(set(samples)) != len(samples):
        raise ValueError(f"Mismatched sample headers in {accession}")
    title_by_sample = dict(zip(samples, metadata["!Sample_title"], strict=True))
    platform_by_sample = dict(zip(samples, metadata["!Sample_platform_id"], strict=True))
    if any(platform_by_sample[sample] != platform for sample in selected_samples):
        raise ValueError(f"Selected samples do not use {platform}")
    indices = [samples.index(sample) for sample in selected_samples]
    eligible = eligible_rows(rows, probe_to_orf, indices)
    if len(eligible) < 256:
        raise ValueError(f"Only {len(eligible)} eligible genes in {accession}")
    selected = sorted(
        sorted(eligible, key=lambda row: hashlib.sha256(f"{accession}|{row[0]}".encode()).digest())[
            :256
        ]
    )
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(["gene_id", *selected_samples])
    writer.writerows(
        (orf, *(format(value, ".17g") for value in values)) for orf, _, values in selected
    )
    payload = buffer.getvalue().encode("utf-8")
    target = directory / f"{accession.lower()}_orf256.csv"
    if target.exists() and target.read_bytes() != payload:
        raise ValueError(f"Prepared matrix differs from {target.name}")
    target.write_bytes(payload)
    data = load_expression(target)
    provenance = {
        "accession": accession,
        "platform": platform,
        "title": metadata["!Series_title"][0],
        "series_url": f"{GEO}/series/GSE{accession[3:-3]}nnn/{accession}/matrix/{raw.name}",
        "platform_url": f"{GEO}/platforms/GPL{platform[3:-3]}nnn/{platform}/soft/{annotation.name}",
        "raw_file": raw.name,
        "platform_file": annotation.name,
        "raw_sha256": hashlib.sha256(raw.read_bytes()).hexdigest(),
        "platform_sha256": hashlib.sha256(annotation.read_bytes()).hexdigest(),
        "processed_sha256": hashlib.sha256(payload).hexdigest(),
        "matrix_fingerprint": dataset_fingerprint(data),
        "shape": list(data.values.shape),
        "samples": [
            {"accession": sample, "title": title_by_sample[sample]} for sample in selected_samples
        ],
        "eligible_orfs": len(eligible),
        "probe_mapping": {orf: probe for orf, probe, _ in selected},
        "row_rule": "Require a unique probe and unique ORF, finite values and range above 1e-12. Take 256 lowest SHA-256(accession|ORF) ranks, then sort by ORF.",
        "values": "Submitted GEO values without additional normalization or imputation.",
        "submitted_sample_processing": metadata.get("!Sample_data_processing"),
    }
    freeze_json(target.with_suffix(".provenance.json"), provenance)
    print(
        f"{accession}: {data.values.shape[0]} × {data.values.shape[1]} from {len(eligible)} eligible ORFs"
    )


if __name__ == "__main__":
    for accession, (platform, samples) in SERIES.items():
        freeze_matrix(accession, platform, samples)
