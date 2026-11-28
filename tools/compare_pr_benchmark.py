"""Run both revisions on one runner and report medians from interleaved samples."""
import csv
import io
import os
from pathlib import Path
import statistics
import subprocess

result = Path("results")
revisions = ("base", "head")
shas = {revision: os.environ[f"{revision.upper()}_SHA"] for revision in revisions}
with (result / "environment.txt").open("w") as output:
    for revision, sha in shas.items():
        print(f"{revision} {sha}", file=output)
    for command in (["g++", "--version"], ["lscpu"], ["dpkg-query", "-W", "libgmp-dev"]):
        print(subprocess.check_output(command, text=True), file=output)

samples = {revision: [] for revision in revisions}
for repeat in range(5):
    for revision in (revisions if repeat % 2 == 0 else reversed(revisions)):
        out = subprocess.check_output([str(result / revision)], text=True)
        rows = list(csv.DictReader(io.StringIO(out)))
        if not rows:
            raise RuntimeError(f"no benchmark rows for {revision}")
        samples[revision].extend(dict(row, repeat=repeat + 1) for row in rows)

for revision, rows in samples.items():
    with (result / f"{revision}.csv").open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

fixtures = {(r["fixture"], r["vertices"], r["queries"]) for r in samples["base"]}
if fixtures != {(r["fixture"], r["vertices"], r["queries"]) for r in samples["head"]}:
    raise RuntimeError("base and head ran different fixtures")

def median(revision, fixture, vertices, queries, metric):
    values = [int(r[metric]) for r in samples[revision]
              if (r["fixture"], r["vertices"], r["queries"]) == (fixture, vertices, queries)]
    if len(values) != 5 or min(values) <= 0:
        raise RuntimeError(f"invalid samples for {revision}/{fixture}/{metric}")
    return statistics.median(values)

with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as summary:
    print("## PR performance", file=summary)
    print(f"Base `{shas['base']}` and head `{shas['head']}`. Five interleaved runs on one runner.", file=summary)
    print("\n| Fixture | Metric | Base | Head | Change |", file=summary)
    print("|---|---|---:|---:|---:|", file=summary)
    for fixture, vertices, queries in sorted(fixtures):
        for metric, label, scale in (("build_ns", "build (µs)", 1000),
                                     ("query_ns", "vertex ray (ns)", int(queries)),
                                     ("faces_visited", "faces/edges per ray", int(queries))):
            before = median("base", fixture, vertices, queries, metric)
            after = median("head", fixture, vertices, queries, metric)
            print(f"| {fixture} ({vertices}) | {label} | {before / scale:.2f} | "
                  f"{after / scale:.2f} | {100 * (after / before - 1):+.1f}% |", file=summary)
