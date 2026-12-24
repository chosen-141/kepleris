"""Materialize only the columns used in the offline DR25 explorer."""
import csv
import json
from pathlib import Path

root = Path(__file__).resolve().parents[1]
metrics = json.loads((root / "research/catalog_metrics.json").read_text())
with (root / "research/catalog_rank.csv").open() as f:
    rows = [
        [int(r["kepid"]), float(r["score"]), float(r["peer_ratio"]), int(r["eb_match"] == "True")]
        for r in csv.DictReader(f)
    ]
assert len(rows) == metrics["shortlist"]
assert sum(r[-1] for r in rows) == metrics["kirk_matches_top_500"]["score"]
out = {"eligible": metrics["eligible"], "columns": ["kepid", "score", "peer_ratio", "eb_match"],
       "rows": rows}
(root / "docs/rank.json").write_text(json.dumps(out, separators=(",", ":"), allow_nan=False) + "\n")
