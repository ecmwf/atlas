#!/usr/bin/env python3
# kernels_table.py <results.log>...: legendre-gpu results as a markdown table (milliseconds per transform's products)
import collections
import sys

rows = [dict(kv.split("=", 1) for kv in line.split()[1:]) for f in sys.argv[1:] for line in open(f)
        if line.startswith("RESULT")]
cases = collections.OrderedDict()
for r in rows:
    cases.setdefault((r["grid"], r["T"], r["precision"], int(r["fields"])), {})[r["variant"]] = r

print("| grid | precision | fields | cuBLAS (mp layout) ms | cuBLAS (transposed) ms | OpenACC ms | best GFLOP/s | "
      "best table GB/s | to device ms | to host ms | OpenACC vs cuBLAS |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
for (grid, T, precision, fields), v in cases.items():
    t = {n: float(r["products_s"]) * 1e3 for n, r in v.items()}
    best = min(t, key=t.get)
    acc = v["acc"]
    print(f"| T{T} {grid} | {precision} | {fields} | {t['cublas-N']:.2f} | {t['cublas-T']:.2f} | {t['acc']:.2f} | "
          f"{float(v[best]['gflops']):.0f} ({best}) | {float(v[best]['table_gbs']):.0f} | "
          f"{float(acc['h2d_s']) * 1e3:.2f} | {float(acc['d2h_s']) * 1e3:.2f} | "
          f"{float(acc['acc_vs_cublasT_relerr']):.0e} |")
