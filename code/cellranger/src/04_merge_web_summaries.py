#!/usr/bin/env python3
"""Build an index page linking to per-sample Cell Ranger Multi web summaries."""

from __future__ import annotations

import argparse
import csv
import html
import os
import sys
from pathlib import Path
from urllib.parse import quote


def read_sample_ids(samples_path: Path) -> list[str]:
    with samples_path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or "sample_id" not in reader.fieldnames:
            raise ValueError(f"samples CSV is missing required sample_id column: {samples_path}")
        sample_ids = [row.get("sample_id", "").strip() for row in reader]

    empty_rows = [str(index + 2) for index, sample_id in enumerate(sample_ids) if not sample_id]
    if empty_rows:
        raise ValueError("samples CSV has empty sample_id value(s) at row(s): " + ", ".join(empty_rows))
    duplicates = sorted({sample_id for sample_id in sample_ids if sample_ids.count(sample_id) > 1})
    if duplicates:
        raise ValueError("samples CSV has duplicate sample_id value(s): " + ", ".join(duplicates))
    return sample_ids


def report_path(cellranger_output: Path, sample_id: str) -> Path:
    return cellranger_output / sample_id / "outs" / "per_sample_outs" / sample_id / "web_summary.html"


def make_document(reports: list[dict[str, str]], missing: list[dict[str, str]]) -> str:
    report_links = "".join(
        f'<li><a href="{html.escape(quote(item["href"], safe="/"), quote=True)}" '
        f'target="_blank" rel="noopener">{html.escape(item["sample_id"])}</a></li>'
        for item in reports
    )
    missing_html = "".join(
        f"<li><code>{html.escape(item['sample_id'])}</code>: {html.escape(item['path'])}</li>"
        for item in missing
    )
    missing_section = (
        f"<section class=\"missing\"><h2>Missing reports ({len(missing)})</h2><ul>{missing_html}</ul></section>"
        if missing
        else ""
    )
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Cell Ranger Multi Web Summary Index</title>
<style>
body {{ max-width: 60rem; margin: 2rem auto; padding: 0 1rem; font-family: system-ui, sans-serif; color: #1f2937; background: #f8fafc; }}
header {{ padding: 1rem 1.25rem; background: #0f172a; color: white; border-radius: .4rem; }}
header p {{ margin: .25rem 0 0; color: #cbd5e1; }}
main {{ margin-top: 1rem; padding: 1rem 1.25rem; background: white; border: 1px solid #cbd5e1; border-radius: .4rem; }}
li {{ margin: .6rem 0; }}
a {{ color: #1d4ed8; }}
.missing {{ margin: 1rem; padding: 1rem; border: 1px solid #f59e0b; background: #fffbeb; }}
</style>
</head>
<body>
<header><h1>Cell Ranger Multi Web Summary</h1><p>{len(reports)} report link(s){"; " + str(len(missing)) + " missing" if missing else ""}</p></header>
<main><h2>Sample reports</h2><ul>{report_links}</ul></main>
{missing_section}
</body>
</html>
"""


def main() -> int:
    parser = argparse.ArgumentParser(description="Create an index linking to per-sample Cell Ranger Multi web summaries.")
    parser.add_argument("--samples", required=True, type=Path, help="samples.csv containing sample_id values")
    parser.add_argument("--cellranger-output", required=True, type=Path, help="Cell Ranger output directory")
    parser.add_argument("--output", required=True, type=Path, help="Merged HTML output path")
    args = parser.parse_args()

    try:
        sample_ids = read_sample_ids(args.samples)
    except (OSError, ValueError) as error:
        print(f"[ERROR] {error}", file=sys.stderr)
        return 2

    reports: list[dict[str, str]] = []
    missing: list[dict[str, str]] = []
    for sample_id in sample_ids:
        path = report_path(args.cellranger_output, sample_id)
        if not path.is_file():
            missing.append({"sample_id": sample_id, "path": str(path)})
            print(f"[WARN] Missing web summary for {sample_id}: {path}", file=sys.stderr)
            continue
        relative_path = Path(os.path.relpath(path, args.output.parent)).as_posix()
        reports.append({"sample_id": sample_id, "href": relative_path})

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(make_document(reports, missing), encoding="utf-8")
    print(f"[OK] Indexed {len(reports)} report(s); skipped {len(missing)} missing report(s).")
    print(f"[OK] Web summary index: {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
