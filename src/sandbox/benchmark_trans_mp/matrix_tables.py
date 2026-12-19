#!/usr/bin/env python3
# matrix_tables.py <results.tsv> [--compact]: throughput tables (fields/s, wind pairs/s) and factors vs "local"
import collections
import csv
import sys

rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t") if r["grid"] != "grid"]
compact = "--compact" in sys.argv

VARIANTS = [
    ("mp fp64", lambda r: r["legendre_precision"] == "fp64" and r["matrix_multiply"] == "default"),
    ("fp64 builtin-kernel", lambda r: r["legendre_precision"] == "fp64" and r["matrix_multiply"] == "builtin-kernel"),
    ("fp64 blas", lambda r: r["legendre_precision"] == "fp64" and r["matrix_multiply"] == "blas"),
    ("fp64 lapack", lambda r: r["legendre_precision"] == "fp64" and r["matrix_multiply"] == "lapack"),
    ("mp fp32", lambda r: r["legendre_precision"] == "fp32" and r["matrix_multiply"] == "default"),
]

table = collections.OrderedDict()  # (grid, T) -> (kind, n) -> {variant: time, "local": time}
for r in rows:
    kind, n = ("scalars", int(r["fields"])) if r["vordiv"] == "0" else ("wind pairs", int(r["vordiv"]))
    cell = table.setdefault((r["grid"], r["T"]), collections.OrderedDict()).setdefault((kind, n), {})
    for name, match in VARIANTS:
        if match(r):
            cell[name] = float(r["invtrans_min_s"])
    if float(r["reference_min_s"]) > 0:
        cell["local"] = float(r["reference_min_s"])

for (grid, T), cells in table.items():
    print(f"\n### T{T} to {grid}\n")
    head = ["", "local"] + [name for name, _ in VARIANTS]
    print("| " + " | ".join(head) + " |")
    print("|" + "---|" * len(head))
    for (kind, n), cell in sorted(cells.items(), key=lambda kv: (kv[0][0] != "scalars", kv[0][1])):
        if compact and n not in (1, 2, 4, 8, 16):
            continue
        local = cell.get("local")
        unit = "f/s" if kind == "scalars" else "p/s"
        out = [f"{n} {kind}", f"{n / local:.2f} {unit}" if local else "-"]
        for name, _ in VARIANTS:
            t = cell.get(name)
            out.append(f"{n / t:.2f} ({local / t:.2f}x)" if t and local else "-")
        print("| " + " | ".join(out) + " |")
