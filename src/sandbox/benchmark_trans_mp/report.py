#!/usr/bin/env python3
# report.py <output-dir> <label>=<suite-dir>...: results of several machines and suites, consolidated
#
#   <output-dir>/all.tsv     every result, with its label (machine) and suite (directory name): for further processing
#   <output-dir>/report.md   per grid: throughput and factor against "local" on the same machine, S(n) (throughput of
#                            n fields over that of 1, per variant), and where the time goes (from the trace reports)
#
# A suite directory is one of run-suite.sh (results.tsv, logs, meta.txt); its meta.txt heads its section.
import collections
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

out = sys.argv[1]
sources = [arg.split("=", 1) for arg in sys.argv[2:]]
os.makedirs(out, exist_ok=True)


def variant(r):
    mm = r["matrix_multiply"]
    where = "mp" if mm in ("default", "streaming", "lapack") else mm
    return f"{where} {r['legendre_precision']}"


rows = []
for label, d in sources:
    suite = os.path.basename(os.path.normpath(d))
    for r in csv.DictReader(open(os.path.join(d, "results.tsv")), delimiter="\t"):
        if r["grid"] != "grid":
            rows.append({"label": label, "suite": suite, **r})

fields = ["label", "suite"] + [k for k in rows[0] if k not in ("label", "suite")]
with open(os.path.join(out, "all.tsv"), "w") as f:
    w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)

# (grid, T) -> (kind, n) -> {(label, variant): seconds}; "local" per label from the reference timings
table = collections.OrderedDict()
columns = collections.OrderedDict()
for r in rows:
    kind, n = ("scalars", int(r["fields"])) if r["vordiv"] == "0" else ("wind pairs", int(r["vordiv"]))
    cell = table.setdefault((r["grid"], r["T"]), collections.OrderedDict()).setdefault((kind, n), {})
    if r["suite"] == "techniques" or r["matrix_multiply"] == "eigen":
        continue  # (techniques: their own section)
    v = variant(r)
    cell[(r["label"], v)] = float(r["invtrans_min_s"])
    columns[(r["label"], v)] = None
    if float(r["reference_min_s"]) > 0:
        cell[(r["label"], "local fp64")] = float(r["reference_min_s"])
        columns[(r["label"], "local fp64")] = None


def order(c):
    label, v = c
    return ([l for l, _ in sources].index(label), not v.startswith("local"), v.endswith("fp32"), v)


cols = sorted(columns, key=order)

# time breakdown of the timed transforms (trace reports), per log and case
SECTIONS = [("Legendre", re.compile(r"Inverse Legendre Transform")), ("FFT", re.compile(r"Inverse Fourier Transform")),
            ("FFTW calls", re.compile(r"FFTW::inverse_c2r$"))]


def breakdown(d):
    import subprocess
    tsv = subprocess.run([sys.executable, os.path.join(os.path.dirname(__file__), "trace_table.py"), d],
                         capture_output=True, text=True).stdout.splitlines()
    res = collections.defaultdict(dict)  # (log, fields, vordiv) -> {section: avg seconds per transform}
    for line in tsv[1:]:
        log, nf, nv, depth, path, count, total, avg, mn, mx = line.split("\t")
        parts = path.split(" / ")
        if len(parts) < 2 or not parts[1].startswith("invtrans ") or parts[1] == "invtrans reference":
            continue
        ntransforms = None
        for name, pat in SECTIONS:
            if pat.search(parts[-1]):
                res[(log, nf, nv)][name] = res[(log, nf, nv)].get(name, 0.) + float(total)
        if len(parts) == 2:
            res[(log, nf, nv)]["total"] = float(total)
            res[(log, nf, nv)]["count"] = int(count)
    return res


with open(os.path.join(out, "report.md"), "w") as f:
    p = lambda *a: print(*a, file=f)
    p("# Spectral to grid-point transforms: consolidated benchmarks\n")
    p("Single-threaded. Throughput in fields/s (scalars) or pairs/s (vorticity/divergence to u/v); in brackets the "
      "factor against \"local\" fp64 on the same machine.\n")
    p("## Machines\n")
    for label, d in sources:
        meta = os.path.join(d, "meta.txt")
        p(f"### {label} ({os.path.basename(os.path.normpath(d))})\n")
        p("```")
        p(open(meta).read().strip() if os.path.exists(meta) else "(no meta.txt)")
        p("```\n")

    p("## Throughput\n")
    for (grid, T), cells in table.items():
        present = [c for c in cols if any(c in cell for cell in cells.values())]
        p(f"### T{T} to {grid}\n")
        p("| n | " + " | ".join(f"{l}: {v}" for l, v in present) + " |")
        p("|---|" + "---|" * len(present))
        for (kind, n), cell in sorted(cells.items(), key=lambda kv: (kv[0][0] != "scalars", kv[0][1])):
            out_ = [f"{n} {kind}"]
            for c in present:
                t = cell.get(c)
                local = cell.get((c[0], "local fp64"))
                if t is None:
                    out_.append("-")
                elif c[1].startswith("local") or not local:
                    out_.append(f"{n / t:.2f}")
                else:
                    out_.append(f"{n / t:.2f} ({local / t:.2f}x)")
            p("| " + " | ".join(out_) + " |")
        p("")

    p("## Scalability S(n) = throughput(n) / throughput(1)\n")
    for (grid, T), cells in table.items():
        present = [c for c in cols if any(c in cell for cell in cells.values())]
        p(f"### T{T} to {grid}\n")
        p("| n | " + " | ".join(f"{l}: {v}" for l, v in present) + " |")
        p("|---|" + "---|" * len(present))
        for (kind, n), cell in sorted(cells.items(), key=lambda kv: (kv[0][0] != "scalars", kv[0][1])):
            one = cells.get((kind, 1), {})
            out_ = [f"{n} {kind}"]
            for c in present:
                out_.append(f"{(n / cell[c]) * one[c]:.2f}" if c in cell and c in one else "-")
            p("| " + " | ".join(out_) + " |")
        p("")

    p("## Techniques: each switched off, against all on (seconds per transform)\n")
    tech = [r for r in rows if r["suite"] == "techniques"]
    if tech:
        p("| machine | grid | precision | fields | all on | " + " | ".join(
            ["polar_cutoff off", "separate fields (client copies)", "separate fields (pointers)", "pocketfft"]) + " |")
        p("|---|---|---|---|---|---|---|---|---|")
        groups = collections.OrderedDict()
        for r in tech:
            k = (r["label"], f"T{r['T']} {r['grid']}", r["legendre_precision"], r["fields"])
            if r["layout"] == "interleaved" and r["polar_cutoff"] == "auto":
                name = "base"
            elif r["polar_cutoff"] != "auto":
                name = "cut"
            else:
                name = r["layout"]
            groups.setdefault(k, {})[name] = float(r["invtrans_min_s"])
        for k, g in groups.items():
            base = g.get("base")
            cell = lambda n: f"{g[n]:.3f} ({g[n] / base:.2f}x)" if n in g and base else "-"
            p("| " + " | ".join(k) + f" | {base:.3f} | " + " | ".join(
                cell(n) for n in ("cut", "separate", "pointers", "pocketfft")) + " |")
        p("")

    p("## Where the time goes (seconds per transform, from the trace reports)\n")
    p("Legendre includes splitting/merging the spectra; FFT includes packing around the FFTW calls.\n")
    for label, d in sources:
        b = breakdown(d)
        if not b:
            continue
        p(f"### {label} ({os.path.basename(os.path.normpath(d))})\n")
        names = [n for n, _ in SECTIONS]
        p("| run | fields | pairs | total | " + " | ".join(names) + " |")
        p("|---|---|---|---|" + "---|" * len(names))
        for (log, nf, nv), s in sorted(b.items()):
            if "total" not in s or (nf not in ("1", "8", "16", "0") or nv not in ("0", "1", "8")) or (nf == "0") == (nv == "0"):
                continue
            k = s["count"]
            run = re.sub(r"_(fields|vordiv)_list_[\d,]+|_niter_\d+|_reference_none", "", log.replace(".log", ""))
            p(f"| {run} | {nf} | {nv} | {s['total'] / k:.3f} | " +
              " | ".join(f"{s[n] / k:.3f}" if n in s else "-" for n in names) + " |")
        p("")

print(f"{len(rows)} results: {out}/all.tsv, {out}/report.md")
