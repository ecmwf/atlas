#!/usr/bin/env python3
# scaling_tables.py <results.tsv>: throughput with n simultaneous fields, and S(n) = throughput(n) / throughput(1)
import collections
import csv
import sys

rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t") if r["grid"] != "grid"]
rows = [r for r in rows if r["matrix_multiply"] == "default"]  # (matrix results also have other backends)

table = collections.OrderedDict()  # (grid, T) -> (kind, n) -> {"local", "fp64", "fp32": time}
for r in rows:
    kind, n = ("scalars", int(r["fields"])) if r["vordiv"] == "0" else ("wind pairs", int(r["vordiv"]))
    cell = table.setdefault((r["grid"], r["T"]), collections.OrderedDict()).setdefault((kind, n), {})
    cell["mp " + r["legendre_precision"]] = float(r["invtrans_min_s"])
    if float(r["reference_min_s"]) > 0:
        cell["local fp64"] = float(r["reference_min_s"])

COLUMNS = ["local fp64", "mp fp64", "mp fp32"]
for (grid, T), cells in table.items():
    print(f"\n### T{T} to {grid}\n")
    print("| n | " + " | ".join(f"{c}: per s | S(n)" for c in COLUMNS) + " |")
    print("|---|" + "---|---|" * len(COLUMNS))
    for kind in ("scalars", "wind pairs"):
        one = cells[(kind, 1)]
        for (k, n), cell in cells.items():
            if k != kind:
                continue
            out = [f"{n} {kind}" if n == 1 else str(n)]
            for c in COLUMNS:
                rate = n / cell[c]
                out += [f"{rate:.2f}", f"{rate * one[c]:.2f}"]
            print("| " + " | ".join(out) + " |")
