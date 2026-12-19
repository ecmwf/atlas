#!/usr/bin/env python3
# campaign_report.py <campaign-dir>: the options/techniques/libraries campaign (run-suite.sh suites in <part>/<suite>),
# as markdown on stdout: per option axis, its effect against "local" and against mp's defaults; the combined preset;
# scalability with the number of fields; where the time goes
import collections
import csv
import os
import subprocess
import sys

root = sys.argv[1]
here = os.path.dirname(os.path.abspath(__file__))

# results: (part, grid, T, precision, matrix_multiply, polar_cutoff, layout, fields, vordiv) -> s; local per part
mp = {}
local = collections.defaultdict(dict)  # part -> (grid, T, fields, vordiv) -> s
meta = {}
for part in sorted(os.listdir(root)):
    for suite in sorted(os.listdir(os.path.join(root, part))) if os.path.isdir(os.path.join(root, part)) else []:
        d = os.path.join(root, part, suite)
        if not os.path.exists(os.path.join(d, "results.tsv")):
            continue
        if os.path.exists(os.path.join(d, "meta.txt")):
            meta[(part, suite)] = open(os.path.join(d, "meta.txt")).read()
        for r in csv.DictReader(open(os.path.join(d, "results.tsv")), delimiter="\t"):
            if r["grid"] == "grid":
                continue
            k = (part, r["grid"], r["T"], r["legendre_precision"], r["matrix_multiply"], r["polar_cutoff"], r["layout"],
                 int(r["fields"]), int(r["vordiv"]))
            mp[k] = min(float(r["invtrans_min_s"]), mp.get(k, 1e30))
            if float(r["reference_min_s"]) > 0:
                lk = (r["grid"], r["T"], int(r["fields"]), int(r["vordiv"]))
                local[part][lk] = min(float(r["reference_min_s"]), local[part].get(lk, 1e30))

GRIDS = []
for k in mp:
    if (k[1], k[2]) not in GRIDS:
        GRIDS.append((k[1], k[2]))
GRIDS.sort(key=lambda g: (-int(g[1]), "[" in g[0], g[0]))
CASES = [(1, 0, "1 scalar"), (16, 0, "16 scalars"), (0, 1, "1 wind pair"), (0, 8, "8 wind pairs")]


def t(part, grid, T, precision="fp64", mm="default", cutoff="auto", layout="interleaved", f=1, v=0):
    return mp.get((part, grid, T, precision, mm, cutoff, layout, f, v))


def cell(x, ref, base=None):
    if x is None or ref is None:
        return "-"
    s = f"{x:.3f} s ({ref / x:.2f}x"
    if base:
        s += f"; {base / x:.2f}x"
    return s + ")"


p = print
p("# mp spectral transforms: options campaign (x86, one core, RelWithDebInfo)\n")
p("Times per transform (min over iterations). In brackets: factor against \"local\" fp64 in the same run (and, where "
  "given, against mp's default for that row: fp64, matrix_multiply auto, polar_cutoff auto, interleaved fields).\n")
for (part, suite), m in sorted(meta.items()):
    if suite in ("options", "scaling"):
        lines = [l for l in m.splitlines() if l.split(":")[0] in ("host", "cpu", "preloaded", "atlas", "CMAKE_CXX_FLAGS_RELWITHDEBINFO")]
        p(f"- {part}/{suite}: " + "; ".join(lines))
p("")

D = "defaults"


def axis(title, rows, part=D, note=""):
    p(f"## {title}\n")
    if note:
        p(note + "\n")
    for grid, T in GRIDS:
        if t(part, grid, T) is None and all(t(rp, grid, T, **kw) is None for _, rp, kw in rows):
            continue
        p(f"### T{T} to {grid}\n")
        p("| variant | " + " | ".join(c[2] for c in CASES) + " |")
        p("|---|" + "---|" * len(CASES))
        for name, rp, kw in rows:
            out = []
            for f, v, _ in CASES:
                base = t(D, grid, T, f=f, v=v)
                out.append(cell(t(rp, grid, T, f=f, v=v, **kw), local[rp].get((grid, T, f, v)) or
                                local[D].get((grid, T, f, v)), base if (rp, kw) != (D, {}) else None))
            if any(o != "-" for o in out):
                p(f"| {name} | " + " | ".join(out) + " |")
        p("")


axis("Precision (working precision of the structured transforms)",
     [("fp64 (default)", D, {}), ("fp32", D, {"precision": "fp32"})])
axis("Legendre matrix multiplications (matrix_multiply)",
     [("fp64 auto (default)", D, {}), ("fp64 builtin-kernel", D, {"mm": "builtin-kernel"}),
      ("fp64 blas", D, {"mm": "blas"}), ("fp32 auto", D, {"precision": "fp32"}),
      ("fp32 builtin-kernel", D, {"precision": "fp32", "mm": "builtin-kernel"}),
      ("fp32 blas", D, {"precision": "fp32", "mm": "blas"})],
     note="auto: the built-in kernel up to 4 fields (AVX2/FMA), BLAS GEMM beyond; builtin-kernel/blas: always one of "
          "them.")
axis("Polar latitudes cut where the Legendre polynomials are negligible (polar_cutoff)",
     [("fp64 auto (default)", D, {}), ("fp64 off", D, {"cutoff": "off"}),
      ("fp32 auto", D, {"precision": "fp32"}), ("fp32 off", D, {"precision": "fp32", "cutoff": "off"})])

# techniques: separate fields
p("## Field layout (interleaved, separate with client copies, separate through the pointer interface)\n")
p("| grid | precision | fields | interleaved | separate (copies) | separate (pointers) |")
p("|---|---|---|---|---|---|")
for grid, T in GRIDS:
    for prec in ("fp64", "fp32"):
        for f in (1, 8):
            vals = [t(D, grid, T, prec, layout=l, f=f) for l in ("interleaved", "separate", "pointers")]
            if vals[1] is None:
                continue
            base = vals[0]
            p(f"| T{T} {grid} | {prec} | {f} | " + " | ".join(
                f"{x:.3f} s ({base / x:.2f}x)" if x and base else "-" for x in vals) + " |")
p("")

LIBS = [("amd-fftw", "AMD FFTW 4.1"), ("mkl", "MKL 2025 BLAS"), ("amd-fftw+mkl", "AMD FFTW + MKL")]
p("## Libraries (preloaded for both local and mp): mp and local against their default-library runs\n")
p("| grid | case | library | local | mp fp64 | mp fp32 |")
p("|---|---|---|---|---|---|")
for grid, T in GRIDS:
    for f, v, name in CASES:
        for part, label in LIBS:
            l0, l1 = local[D].get((grid, T, f, v)), local[part].get((grid, T, f, v))
            a0, a1 = t(D, grid, T, f=f, v=v), t(part, grid, T, f=f, v=v)
            b0, b1 = t(D, grid, T, "fp32", f=f, v=v), t(part, grid, T, "fp32", f=f, v=v)
            if l1 is None:
                continue
            fmt = lambda x0, x1: f"{x1:.3f} s ({x0 / x1:.2f}x)" if x0 and x1 else "-"
            p(f"| T{T} {grid} | {name} | {label} | {fmt(l0, l1)} | {fmt(a0, a1)} | {fmt(b0, b1)} |")
p("")

# combined
p("## Combined: preset (fp32, matrix_multiply auto, polar_cutoff auto, blocked FFT gather) against local\n")
p("| grid | case | local (default libraries) | mp fp64 default | mp fp32 preset | mp fp32 preset, AMD FFTW + MKL "
  "(against local with them) |")
p("|---|---|---|---|---|---|")
for grid, T in GRIDS:
    for f, v, name in CASES:
        l0 = local[D].get((grid, T, f, v))
        a, b = t(D, grid, T, f=f, v=v), t(D, grid, T, "fp32", f=f, v=v)
        c, lc = t("amd-fftw+mkl", grid, T, "fp32", f=f, v=v), local["amd-fftw+mkl"].get((grid, T, f, v))
        if l0 is None:
            continue
        p(f"| T{T} {grid} | {name} | {l0:.3f} s | {cell(a, l0)} | {cell(b, l0)} | " +
          (f"{c:.3f} s ({l0 / c:.2f}x; {lc / c:.2f}x)" if c and lc else "-") + " |")
p("")

# scalability
p("## Scalability: fields per second with n fields over 1 field (wind pairs count 2 fields)\n")
for grid, T in GRIDS:
    rows = []
    for name, getter in [("local", lambda f, v: local[D].get((grid, T, f, v))),
                         ("mp fp64", lambda f, v: t(D, grid, T, f=f, v=v)),
                         ("mp fp32", lambda f, v: t(D, grid, T, "fp32", f=f, v=v))]:
        one = getter(1, 0)
        if not one:
            continue
        vals = []
        for f, v in [(2, 0), (4, 0), (8, 0), (16, 0), (0, 1), (0, 2), (0, 4), (0, 8)]:
            x = getter(f, v)
            n = f + 2 * v
            vals.append(f"{n / x * one:.2f}" if x else "-")
        rows.append((name, one, vals))
    if not rows:
        continue
    p(f"### T{T} to {grid}\n")
    p("| | 1 field | 2 | 4 | 8 | 16 | 1 pair | 2 pairs | 4 pairs | 8 pairs |")
    p("|---|---|---|---|---|---|---|---|---|---|")
    for name, one, vals in rows:
        p(f"| {name} | {1 / one:.2f} f/s | " + " | ".join(vals) + " |")
    p("")

# where the time goes
p("## Where the time goes (s per transform, defaults, trace reports)\n")
d = os.path.join(root, D, "options")
if os.path.isdir(d):
    tsv = subprocess.run([sys.executable, os.path.join(here, "trace_table.py"), d], capture_output=True,
                         text=True).stdout.splitlines()[1:]
    agg = collections.defaultdict(lambda: collections.defaultdict(float))
    cnt = {}
    for line in tsv:
        log, nf, nv, depth, path, n, total, *_ = line.split("\t")
        parts = path.split(" / ")
        if "matrix_multiply" in log or "cutoff" in log or len(parts) < 2 or parts[1] != "invtrans mp":
            continue
        key = (log, nf, nv)
        if len(parts) == 2:
            cnt[key] = int(n)
        for name, prefix in (("Legendre", "Inverse Legendre"), ("Fourier", "Inverse Fourier"),
                             ("vordiv to UV", "vordiv to UV"), ("u,v from U,V", "compute u,v")):
            if parts[-1].startswith(prefix):
                agg[key][name] += float(total)
        if len(parts) == 2:
            agg[key]["total"] += float(total)
    p("| run | fields | pairs | total | Legendre | Fourier | other |")
    p("|---|---|---|---|---|---|---|")
    for key in sorted(agg):
        log, nf, nv = key
        if (nf, nv) not in (("1", "0"), ("16", "0"), ("0", "8")):
            continue
        k = cnt[key]
        s = {n: v / k for n, v in agg[key].items()}
        other = s["total"] - s.get("Legendre", 0) - s.get("Fourier", 0)
        name = log.replace("_fields_list_1,2,4,8,16_vordiv_list_1,2,4,8", "").replace(".log", "")
        p(f"| {name} | {nf} | {nv} | {s['total']:.3f} | {s.get('Legendre', 0):.3f} | {s.get('Fourier', 0):.3f} | "
          f"{other:.3f} |")
    p("")
