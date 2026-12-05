"""Run both revisions on one runner and report medians from interleaved samples."""
import csv
import io
import os
from pathlib import Path
import statistics
import subprocess

result = Path("results")
revisions = ("base", "head")
repeat_count = 5
shas = {revision: os.environ[f"{revision.upper()}_SHA"] for revision in revisions}
with (result / "environment.txt").open("w") as output:
    for revision, sha in shas.items():
        print(f"{revision} {sha}", file=output)
    for command in (["g++", "--version"], ["lscpu"], ["dpkg-query", "-W", "libgmp-dev"]):
        print(subprocess.check_output(command, text=True), file=output)

samples = {revision: [] for revision in revisions}
for repeat in range(1, repeat_count + 1):
    for revision in (revisions if repeat % 2 else reversed(revisions)):
        out = subprocess.check_output([str(result / revision)], text=True)
        rows = list(csv.DictReader(io.StringIO(out)))
        if not rows:
            raise RuntimeError(f"no benchmark rows for {revision}")
        samples[revision].extend(dict(row, repeat=repeat) for row in rows)

for revision, rows in samples.items():
    with (result / f"{revision}.csv").open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def fixture_key(row):
    return row["workload"], row["fixture"], int(row["vertices"]), int(row["queries"])


fixtures = {fixture_key(row) for row in samples["base"]}
if fixtures != {fixture_key(row) for row in samples["head"]}:
    raise RuntimeError("base and head ran different fixtures")
if {workload for workload, _, _, _ in fixtures} != {"ray", "visibility"}:
    raise RuntimeError("expected both ray and visibility workloads")


def fixture_samples(revision, fixture):
    rows = [row for row in samples[revision] if fixture_key(row) == fixture]
    if sorted(row["repeat"] for row in rows) != list(range(1, repeat_count + 1)):
        raise RuntimeError(f"expected one sample per run for {revision}/{fixture}")
    return rows


def median(rows, metric):
    values = [int(row[metric]) for row in rows]
    if min(values) <= 0:
        raise RuntimeError(f"invalid {metric} samples for {fixture_key(rows[0])}")
    return statistics.median(values)


def visibility_signature(row):
    points = int(row["chain_points"])
    hidden = int(row["hidden_points"])
    checksum = int(row["chain_checksum"])
    if points <= 0 or not 0 <= hidden <= points or not 0 <= checksum < 2**64:
        raise RuntimeError(f"invalid visibility output counters for {fixture_key(row)}")
    return points, hidden, checksum


def verify_visibility(base, head):
    expected = visibility_signature(base[0])
    for revision, rows in zip(revisions, (base, head)):
        for row in rows:
            actual = visibility_signature(row)
            if actual != expected:
                raise RuntimeError(
                    f"visibility output differs for {row['fixture']} ({row['vertices']} vertices), "
                    f"{revision} repeat {row['repeat']}: "
                    f"expected (chain points, hidden points, checksum) {expected}, got {actual}"
                )
    return expected[:2]


with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as summary:
    print("## PR performance", file=summary)
    print(f"Base `{shas['base']}` and head `{shas['head']}`. "
          f"{repeat_count} interleaved runs on one runner.", file=summary)
    print("\n| Workload | Fixture | Metric | Base | Head | Change |", file=summary)
    print("|---|---|---|---:|---:|---:|", file=summary)
    for fixture in sorted(fixtures):
        workload, name, vertices, queries = fixture
        base = fixture_samples("base", fixture)
        head = fixture_samples("head", fixture)
        row_prefix = f"| {workload} | {name} ({vertices}) |"
        if workload == "ray":
            metrics = (("build_ns", "build (µs)", 1000),
                       ("query_ns", "vertex ray (ns)", queries),
                       ("faces_visited", "faces/edges per ray", queries))
        else:
            chain_points, hidden_points = verify_visibility(base, head)
            metrics = (("build_ns", "polygon build (µs)", 1000),
                       ("query_ns", "all viewpoints (ms)", 1_000_000))
        for metric, label, scale in metrics:
            before = median(base, metric)
            after = median(head, metric)
            print(f"{row_prefix} {label} | {before / scale:.2f} | {after / scale:.2f} | "
                  f"{100 * (after / before - 1):+.1f}% |", file=summary)
        if workload == "visibility":
            counts = f"{chain_points:,} / {hidden_points:,}"
            print(f"{row_prefix} chain points / hidden | {counts} | {counts} | match |", file=summary)
