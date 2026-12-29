#!/usr/bin/env python3
# trace_table.py <dir>... : the trace reports of atlas-benchmark-trans-mp logs (run-sweep.sh) as one table, on stdout
#
# One row per timer of each log: the configuration (from the log name), the case (scalar fields, vorticity/divergence
# pairs) the timer is nested in, its path of sections, and its count, total, average, minimum and maximum seconds.
# The timed transforms are the "invtrans <backend>" and "invtrans reference" subtrees of each case.
import os
import re
import sys

T = r"\s*([\d.]+[smh])\s*│"  # a time: seconds, or minutes/hours beyond 60 s/min
LINE = re.compile(r"^\d+\s+:\s([│ ]*)[├└]─(.*?)\s*│\s*(\d+)\s*│" + T * 5)


def seconds(t):
    return str(float(t[:-1]) * {"s": 1, "m": 60, "h": 3600}[t[-1]])


CASE = re.compile(r"^case fields=(\d+) vordiv=(\d+)$")

print("\t".join(["log", "fields", "vordiv", "depth", "path", "count", "total_s", "avg_s", "min_s", "max_s"]))
for root in sys.argv[1:]:
    for dirpath, _, files in os.walk(root):
        for name in sorted(files):
            if not name.endswith(".log"):
                continue
            path = os.path.join(dirpath, name)
            stack = []
            case = ("", "")
            for line in open(path, errors="replace"):
                m = LINE.match(line)
                if not m:
                    continue
                depth = len(m.group(1)) // 2
                label = m.group(2)
                del stack[depth:]
                stack.append(label)
                c = CASE.match(stack[0])
                case = (c.group(1), c.group(2)) if c else ("", "")
                print("\t".join([os.path.relpath(path, root), *case, str(depth), " / ".join(stack), m.group(3),
                                 *map(seconds, m.group(4, 5, 7, 8))]))
