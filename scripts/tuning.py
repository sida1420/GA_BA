"""Shared staged parameter search with training selection and held-out evaluation."""

import csv
import json
import os
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
from statistics import mean


def evaluate(pool, candidates, names, cases, budget, path, *, run_trial):
    jobs = [(name, candidates[name], *case, budget) for name, case in product(names, cases)]
    rows = []
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = None
        for index, row in enumerate(pool.map(run_trial, jobs), start=1):
            if writer is None:
                writer = csv.DictWriter(stream, fieldnames=row)
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
            rows.append(row)
            if index % len(cases) == 0:
                group = rows[-len(cases) :]
                print(
                    f"{budget:5} {index:3}/{len(jobs)} {row['configuration']:>22} "
                    f"mean cost {mean(record['final_cost'] for record in group):.6f}",
                    flush=True,
                )
    return rows


def rank(rows):
    costs = {}
    for row in rows:
        costs.setdefault(row["configuration"], []).append(row["final_cost"])
    return sorted(costs, key=lambda name: (mean(costs[name]), name))


def write_json(path, payload):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(payload, stream, indent=2, allow_nan=False)
        stream.write("\n")


def run_study(
    *,
    candidates,
    references,
    train,
    validation,
    stages,
    run_trial,
    output,
    workers,
    eligible_references=(),
    on_selected=None,
):
    """Persist the training-selected configuration before evaluating held-out cases."""
    if workers < 1:
        raise ValueError("workers must be positive")
    output = Path(output)
    output.mkdir(exist_ok=False, parents=True)
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    write_json(output / "configurations.json", candidates)
    write_json(
        output / "protocol.json",
        {
            "train": train,
            "validation": validation,
            "stages": stages,
            "references": references,
            "eligible_references": list(eligible_references),
        },
    )
    names = list(candidates)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for budget, keep in stages:
            rows = evaluate(
                pool,
                candidates,
                names,
                train,
                budget,
                output / f"train_{budget}.csv",
                run_trial=run_trial,
            )
            finalists = [
                name for name in rank(rows) if name not in references or name in eligible_references
            ][:keep]
            names = list(dict.fromkeys(references + finalists))
            print(f"Training at {budget} selected {finalists}", flush=True)
        winner = finalists[0]
        write_json(
            output / "selected.json",
            {"configuration": winner, "overrides": candidates[winner]},
        )
        if on_selected is not None:
            on_selected(winner, candidates[winner])
        evaluate(
            pool,
            candidates,
            names,
            validation,
            stages[-1][0],
            output / "holdout.csv",
            run_trial=run_trial,
        )
    return winner
