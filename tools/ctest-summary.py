#!/usr/bin/env python3

# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.

import argparse
import html
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path


ANSI_ESCAPE = re.compile(r"\x1b\[[0-?]*[ -/]*[@-~]")
NON_XML_CHAR = re.compile(r"\[NON-XML-CHAR-0x([0-9A-Fa-f]+)\]")
STRIPPED_ANSI_ESCAPE = re.compile(r"\[(?:\d{1,3}(?:;\d{0,3})*)?m")
DEFAULT_MAX_INPUT_BYTES = 64 * 1024 * 1024


def clean_diagnostics(value: str) -> str:
    def decode_non_xml(match) -> str:
        codepoint = int(match.group(1), 16)
        return chr(codepoint) if codepoint in (9, 10, 13) or 32 <= codepoint < 127 else ""

    value = value.replace("\r\n", "\n").replace("\r", "\n")
    value = NON_XML_CHAR.sub(decode_non_xml, value)
    value = ANSI_ESCAPE.sub("", value).replace("\x1b", "")
    value = STRIPPED_ANSI_ESCAPE.sub("", value)
    return value.replace("```", "'''")


def testcase_name(case: ET.Element) -> str:
    name = html.escape(case.get("name") or "<unnamed>")
    return name.replace("\r", " ").replace("\n", " ")


def testcase_diagnostics(case: ET.Element) -> str:
    diagnostics = []
    for child in case:
        if child.tag not in {"failure", "error", "system-out", "system-err"}:
            continue
        message = child.get("message") or ""
        text = child.text or ""
        combined = "\n".join(part for part in (message, text) if part)
        if combined:
            diagnostics.append(combined)
    return "\n\n".join(diagnostics) or "No diagnostic output was recorded."


def render_summary(
    junit_path: Path,
    max_failed_tests: int = 20,
    max_diagnostic_chars: int = 12000,
    max_input_bytes: int = DEFAULT_MAX_INPUT_BYTES,
) -> str:
    if max_input_bytes <= 0:
        raise ValueError("--max-input-bytes must be positive")
    if max_failed_tests < 0:
        raise ValueError("--max-failed-tests must not be negative")
    if max_diagnostic_chars < 0:
        raise ValueError("--max-diagnostic-chars must not be negative")
    if junit_path.stat().st_size > max_input_bytes:
        raise ValueError(
            f"input is larger than the {max_input_bytes}-byte safety limit"
        )

    root = ET.parse(junit_path).getroot()
    cases = list(root.iter("testcase"))
    failed = [
        case
        for case in cases
        if case.find("failure") is not None or case.find("error") is not None
    ]
    skipped = [
        case
        for case in cases
        if case.find("skipped") is not None
        or (case.get("status") or "").lower() in {"disabled", "skipped", "notrun"}
    ]
    passed = len(cases) - len(failed) - len(skipped)
    elapsed = sum(float(case.get("time") or 0) for case in cases)

    lines = [
        "",
        (
            f"🧪 **CTest:** {passed} passed, {len(failed)} failed, "
            f"{len(skipped)} skipped, {len(cases)} total ({elapsed:.1f}s)."
        ),
    ]
    if not failed:
        return "\n".join(lines) + "\n"

    lines.extend(["", "### ❌ Failed tests", ""])
    lines.extend(
        f"- `{testcase_name(case)}`" for case in failed[:max_failed_tests]
    )
    for case in failed[:max_failed_tests]:
        output = clean_diagnostics(testcase_diagnostics(case))
        if len(output) > max_diagnostic_chars:
            output = output[:max_diagnostic_chars] + "\n... output truncated ..."
        lines.extend(
            [
                "",
                "<details>",
                f"<summary>🔎 {testcase_name(case)}</summary>",
                "",
                "```text",
                output,
                "```",
                "</details>",
            ]
        )
    if len(failed) > max_failed_tests:
        lines.append(f"- ... and {len(failed) - max_failed_tests} more")
    return "\n".join(lines) + "\n"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Render a CTest JUnit XML report as GitHub Markdown."
    )
    parser.add_argument("junit", type=Path, help="CTest --output-junit XML file")
    parser.add_argument(
        "--max-failed-tests",
        type=int,
        default=20,
        help="maximum failed tests to include (default: 20)",
    )
    parser.add_argument(
        "--max-diagnostic-chars",
        type=int,
        default=12000,
        help="maximum diagnostic characters per test (default: 12000)",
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
                args.junit,
                max_failed_tests=args.max_failed_tests,
                max_diagnostic_chars=args.max_diagnostic_chars,
                max_input_bytes=args.max_input_bytes,
            ),
            end="",
        )
    except (ET.ParseError, OSError, ValueError) as exc:
        print(f"Could not summarize {args.junit}: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
