"""Freeze local GEO series files into reproducible biological holdout subsets."""

import csv
import gzip
import hashlib
import io
import json
import math
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ORF = re.compile(r"Y[A-P][LR]\d{3}[WC](?:-[A-Z])?")
SERIES = {
    "GSE4987": (
        re.compile(r"^Yeast cell cycle-time point (\d+) min\s+2001-08-(?:17|22)_"),
        list(range(0, 121, 5)),
    ),
    "GSE15147": (
        re.compile(r"^DBY8268 (\d+) min vs DBY8268 T0 - 25C to 37C heat shock$"),
        [5, 15, 30, 45, 60, 120],
    ),
}


def freeze_matrix(accession, pattern, expected_times):
    from iga_iba.data import load_expression
    from iga_iba.results import dataset_fingerprint

    raw_path = ROOT / "data" / f"{accession}_series_matrix.txt.gz"
    raw_bytes = raw_path.read_bytes()
    text = gzip.decompress(raw_bytes).decode("utf-8")
    metadata = {}
    table = []
    inside = False
    for row in csv.reader(io.StringIO(text), delimiter="\t"):
        if not row:
            continue
        if row[0] == "!series_matrix_table_begin":
            inside = True
        elif row[0] == "!series_matrix_table_end":
            inside = False
        elif inside:
            table.append(row)
        elif row[0].startswith("!Sample_") or row[0] == "!Series_title":
            metadata.setdefault(row[0], []).append(row[1:])
    titles = metadata["!Sample_title"][0]
    accessions = metadata["!Sample_geo_accession"][0]
    if table[0][1:] != accessions or len(titles) != len(accessions):
        raise ValueError("Series sample metadata and table columns differ")
    columns = []
    for index, title in enumerate(titles):
        match = pattern.search(title)
        if match:
            columns.append((int(match[1]), index, accessions[index], title))
    columns.sort()
    if [time for time, *_ in columns] != expected_times:
        raise ValueError(f"Unexpected sample time coverage for {accession}")
    counts = Counter(row[0] for row in table[1:])
    eligible = []
    missing_values = 0
    duplicate_ids = 0
    for row in table[1:]:
        gene = row[0]
        if ORF.fullmatch(gene) is None:
            continue
        if counts[gene] != 1:
            duplicate_ids += 1
            continue
        try:
            values = [float(row[index + 1]) for _, index, _, _ in columns]
        except ValueError:
            missing_values += 1
            continue
        if not all(math.isfinite(value) for value in values):
            missing_values += 1
            continue
        if max(values) - min(values) <= 1e-12:
            continue
        eligible.append((gene, values))
    if len(eligible) < 256:
        raise ValueError(f"Only {len(eligible)} eligible complete ORF rows in {accession}")
    selected = sorted(
        sorted(
            eligible,
            key=lambda row: hashlib.sha256(f"{accession}|{row[0]}".encode()).digest(),
        )[:256]
    )
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(["gene_id", *[sample for _, _, sample, _ in columns]])
    writer.writerows(
        (gene, *[format(value, ".17g") for value in values]) for gene, values in selected
    )
    processed = buffer.getvalue().encode("utf-8")
    path = ROOT / "data" / f"{accession.lower()}_orf256.csv"
    if path.exists() and path.read_bytes() != processed:
        raise ValueError(f"Frozen subset differs from existing file {path}")
    path.write_bytes(processed)
    data = load_expression(path)
    if data.values.shape != (256, len(expected_times)):
        raise ValueError("Processed holdout dimensions differ from the declared subset")
    provenance = {
        "accession": accession,
        "title": metadata["!Series_title"][0][0],
        "source_url": (
            f"https://ftp.ncbi.nlm.nih.gov/geo/series/{accession[:-3]}nnn/{accession}"
            f"/matrix/{accession}_series_matrix.txt.gz"
        ),
        "raw_sha256": hashlib.sha256(raw_bytes).hexdigest(),
        "raw_bytes": len(raw_bytes),
        "processed_sha256": hashlib.sha256(processed).hexdigest(),
        "dataset_fingerprint": dataset_fingerprint(data),
        "processed_file": path.name,
        "shape": list(data.values.shape),
        "id_namespace": "Saccharomyces cerevisiae nuclear systematic ORF identifiers",
        "sample_title_pattern": pattern.pattern,
        "samples": [
            {"minutes": time, "accession": sample, "title": title}
            for time, _, sample, title in columns
        ],
        "source_data_processing": metadata["!Sample_data_processing"],
        "eligible_orf_rows": len(eligible),
        "orf_rows_rejected_for_missing_values": missing_values,
        "orf_rows_rejected_for_duplicate_id": duplicate_ids,
        "row_selection": "Take 256 lowest SHA-256(accession|gene_id), then sort by gene_id",
        "missingness_rule": "Reject rows missing a selected time point. No imputation.",
        "normalization": "Keep the published normalized log expression ratios",
        "constant_rule": "Reject range <= 1e-12 across selected samples",
    }
    target = path.with_suffix(".provenance.json")
    payload = json.dumps(provenance, indent=2, allow_nan=False) + "\n"
    if target.exists() and target.read_text(encoding="utf-8") != payload:
        raise ValueError(f"Frozen provenance differs for {accession}")
    target.write_text(payload, encoding="utf-8")
    print(
        f"{accession}: {data.values.shape}, eligible {len(eligible)}, {provenance['dataset_fingerprint']}"
    )


def main():
    for accession, (pattern, expected_times) in SERIES.items():
        freeze_matrix(accession, pattern, expected_times)


if __name__ == "__main__":
    main()
