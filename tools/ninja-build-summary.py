#!/usr/bin/env python3

# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.

import argparse
import html
import re
import sys
from pathlib import Path


ANSI_ESCAPE = re.compile(r"\x1b\[[0-?]*[ -/]*[@-~]")
STRIPPED_ANSI_ESCAPE = re.compile(r"\[(?:\d{1,3}(?:;\d{0,3})*)?m")
FAILED_TARGET_PREFIX = re.compile(r"^\[code=\d+\]\s*")
PROGRESS_LINE = re.compile(r"^\[\d+/\d+\]\s")
DEFAULT_MAX_INPUT_BYTES = 64 * 1024 * 1024
STOP_LINES = ("ninja: build stopped", "ninja: no work to do")


def clean_diagnostics(value: str) -> str:
    value = value.replace("\r\n", "\n").replace("\r", "\n")
    value = ANSI_ESCAPE.sub("", value).replace("\x1b", "")
    value = STRIPPED_ANSI_ESCAPE.sub("", value)
    return value.replace("```", "'''")


def parse_failures(text: str):
    failures = []
    target = ""
    lines = []
    for line in text.splitlines():
        if line.startswith("FAILED: "):
            if target:
                failures.append((target, lines))
            target = FAILED_TARGET_PREFIX.sub("", line[len("FAILED: "):].strip())
            lines = []
        elif target and PROGRESS_LINE.match(line):
            failures.append((target, lines))
            target = ""
            lines = []
        elif target and not line.startswith(STOP_LINES):
            lines.append(line)
        elif target and line.startswith(STOP_LINES):
            failures.append((target, lines))
            target = ""
            lines = []
    if target:
        failures.append((target, lines))
    return failures


def render_summary(
    log_path: Path,
    package: str,
    max_failed_targets: int = 20,
    max_diagnostic_chars: int = 12000,
    max_input_bytes: int = DEFAULT_MAX_INPUT_BYTES,
) -> str:
    if max_input_bytes <= 0:
        raise ValueError("--max-input-bytes must be positive")
    if max_failed_targets < 0:
        raise ValueError("--max-failed-targets must not be negative")
    if max_diagnostic_chars < 0:
        raise ValueError("--max-diagnostic-chars must not be negative")
    if log_path.stat().st_size > max_input_bytes:
        raise ValueError(
            f"input is larger than the {max_input_bytes}-byte safety limit"
        )

    failures = parse_failures(clean_diagnostics(log_path.read_text(errors="replace")))
    if not failures:
        return (
            f"\n⚠️ **Compilation failed for `{html.escape(package)}`, but no failed "
            "Ninja targets could be extracted.**\n"
        )

    lines = [
        "",
        f"### 🛠️ Compilation failed for `{html.escape(package)}`\n\n"
        f"**{len(failures)} failed target(s).**",
    ]
    for target, output_lines in failures[:max_failed_targets]:
        output = "\n".join(output_lines).strip() or "No compiler diagnostics were captured."
        if len(output) > max_diagnostic_chars:
            output = output[:max_diagnostic_chars] + "\n... output truncated ..."
        safe_target = html.escape(target).replace("\r", " ").replace("\n", " ")
        lines.extend(
            [
                "",
                "<details>",
                f"<summary>🔎 {safe_target}</summary>",
                "",
                "```text",
                output,
                "```",
                "</details>",
            ]
        )
    if len(failures) > max_failed_targets:
        lines.append(
            f"- ... and {len(failures) - max_failed_targets} more failed target(s)"
        )
    return "\n".join(lines) + "\n"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Render verbose Ninja build failures as GitHub Markdown."
    )
    parser.add_argument("log", type=Path, help="verbose Ninja log")
    parser.add_argument("package", help="package being compiled")
    parser.add_argument(
        "--max-failed-targets",
        type=int,
        default=20,
        help="maximum failed targets to include (default: 20)",
    )
    parser.add_argument(
        "--max-diagnostic-chars",
        type=int,
        default=12000,
        help="maximum diagnostic characters per target (default: 12000)",
    )
    parser.add_argument(
        "--max-input-bytes",
        type=int,
        default=DEFAULT_MAX_INPUT_BYTES,
        help=f"maximum input size (default: {DEFAULT_MAX_INPUT_BYTES})",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    try:
        print(
            render_summary(
                args.log,
                args.package,
                max_failed_targets=args.max_failed_targets,
                max_diagnostic_chars=args.max_diagnostic_chars,
                max_input_bytes=args.max_input_bytes,
            ),
            end="",
        )
    except (OSError, UnicodeError, ValueError) as exc:
        print(f"Could not summarize {args.log}: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
