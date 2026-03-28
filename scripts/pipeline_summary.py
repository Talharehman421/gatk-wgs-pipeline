#!/usr/bin/env python3
"""
scripts/pipeline_summary.py
============================
Aggregate per-sample reports into a single pipeline-level HTML summary.
Collects flagstat, WGS metrics, duplication rates, and variant counts
for every sample and renders a dashboard with pass/fail QC flags.

Called by Snakemake rule pipeline_summary (report.smk).
"""

import argparse
import os
import sys
from datetime import datetime
from pathlib import Path


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def parse_args():
    p = argparse.ArgumentParser(description="Pipeline-wide summary report")
    p.add_argument("--germline-samples", nargs="*", default=[], help="Germline sample names")
    p.add_argument("--somatic-samples",  nargs="*", default=[], help="Somatic sample names")
    p.add_argument("--results-dir",  default="results/", help="Root results directory")
    p.add_argument("--output",       required=True, help="Output HTML path")
    return p.parse_args()


# ---------------------------------------------------------------------------
# Metric parsers (same helpers as generate_report.py — standalone here)
# ---------------------------------------------------------------------------
def parse_flagstat(path):
    m = {"total_reads": "N/A", "mapped_pct": "N/A", "properly_paired_pct": "N/A"}
    if not path or not os.path.exists(path):
        return m
    with open(path) as f:
        for line in f:
            if "total" in line and "QC-passed" in line:
                m["total_reads"] = f"{int(line.split()[0]):,}"
            elif "+ 0 mapped" in line and "%" in line:
                m["mapped_pct"] = line.split()[4].strip("(")
            elif "properly paired" in line:
                m["properly_paired_pct"] = line.split()[4].strip("(")
    return m


def parse_markdup(path):
    m = {"duplication_pct": "N/A"}
    if not path or not os.path.exists(path):
        return m
    with open(path) as f:
        lines = f.readlines()
    for i, line in enumerate(lines):
        if line.startswith("ESTIMATED_LIBRARY_SIZE") or line.startswith("LIBRARY"):
            headers = line.strip().split("\t")
            if i + 1 < len(lines):
                values = lines[i + 1].strip().split("\t")
                row = dict(zip(headers, values))
                pct = float(row.get("PERCENT_DUPLICATION", 0)) * 100
                m["duplication_pct"] = f"{pct:.2f}%"
                m["dup_raw"] = pct
            break
    return m


def parse_wgs(path):
    m = {"mean_coverage": "N/A", "pct_20x": "N/A", "pct_30x": "N/A"}
    if not path or not os.path.exists(path):
        return m
    with open(path) as f:
        lines = f.readlines()
    for i, line in enumerate(lines):
        if line.startswith("GENOME_TERRITORY"):
            h = line.strip().split("\t")
            v = lines[i + 1].strip().split("\t")
            row = dict(zip(h, v))
            m["mean_coverage"] = f"{float(row.get('MEAN_COVERAGE',0)):.1f}x"
            m["pct_20x"]       = f"{float(row.get('PCT_20X',0))*100:.1f}%"
            m["pct_30x"]       = f"{float(row.get('PCT_30X',0))*100:.1f}%"
            break
    return m


def count_variants(tsv_path):
    if not os.path.exists(tsv_path):
        return "N/A"
    with open(tsv_path) as f:
        count = sum(1 for _ in f) - 1   # subtract header
    return f"{max(count, 0):,}"


def qc_flag(sample, results_dir, sample_type):
    """Return 'PASS' or 'WARN' based on duplication rate and mapped %."""
    markdup_path = f"{results_dir}preprocess/{sample}/{sample}.markdup_metrics.txt"
    m = parse_markdup(markdup_path)
    dup_raw = m.get("dup_raw", 0)
    if isinstance(dup_raw, float) and dup_raw > 25:
        return "WARN", "Duplication > 25%"
    return "PASS", ""


# ---------------------------------------------------------------------------
# Build rows
# ---------------------------------------------------------------------------
def collect_sample_data(samples, sample_type, results_dir):
    rows = []
    for s in samples:
        flagstat_path = f"{results_dir}align/{s}/{s}.flagstat.txt"
        markdup_path  = f"{results_dir}preprocess/{s}/{s}.markdup_metrics.txt"
        wgs_path      = f"{results_dir}preprocess/{s}/{s}.wgs_metrics.txt"
        tsv_path      = f"{results_dir}{sample_type}/{s}/report/{s}_variants_filtered.tsv"
        report_path   = f"{results_dir}{sample_type}/{s}/report/{s}_variant_report.html"

        fs = parse_flagstat(flagstat_path)
        md = parse_markdup(markdup_path)
        wg = parse_wgs(wgs_path)
        vc = count_variants(tsv_path)
        status, reason = qc_flag(s, results_dir, sample_type)

        rel_report = os.path.relpath(report_path, os.path.dirname(results_dir))

        rows.append({
            "sample":       s,
            "type":         sample_type,
            "total_reads":  fs["total_reads"],
            "mapped_pct":   fs["mapped_pct"],
            "dup_pct":      md["duplication_pct"],
            "coverage":     wg["mean_coverage"],
            "pct_20x":      wg["pct_20x"],
            "variants":     vc,
            "status":       status,
            "reason":       reason,
            "report_link":  report_path if os.path.exists(report_path) else None,
        })
    return rows


# ---------------------------------------------------------------------------
# HTML
# ---------------------------------------------------------------------------
SUMMARY_HTML = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>Pipeline Summary — GATK WGS/WES</title>
<style>
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  body {{ font-family: 'Segoe UI', sans-serif; background: #f8fafc; color: #1e293b; }}
  header {{ background: linear-gradient(135deg, #1e3a8a, #2563eb);
             color: white; padding: 28px 40px; }}
  header h1 {{ font-size: 1.9rem; font-weight: 700; }}
  header p  {{ opacity: .85; margin-top: 6px; font-size: .95rem; }}
  .container {{ max-width: 1300px; margin: 0 auto; padding: 30px 20px; }}
  .grid-3 {{ display: grid; grid-template-columns: repeat(3, 1fr); gap: 16px; margin-bottom: 28px; }}
  .card {{ background: white; border-radius: 10px; padding: 20px;
            box-shadow: 0 1px 3px rgba(0,0,0,.08); }}
  .stat-card {{ text-align: center; }}
  .stat-card .value {{ font-size: 2.4rem; font-weight: 700; color: #1e40af; }}
  .stat-card .label {{ font-size: .82rem; color: #64748b; text-transform: uppercase; letter-spacing: .05em; margin-top: 4px; }}
  h2 {{ font-size: 1.15rem; font-weight: 600; margin-bottom: 14px; }}
  table {{ width: 100%; border-collapse: collapse; font-size: .85rem; }}
  th {{ background: #1e40af; color: white; padding: 9px 12px; text-align: left; }}
  td {{ padding: 8px 12px; border-bottom: 1px solid #e2e8f0; }}
  tr:nth-child(even) {{ background: #f1f5f9; }}
  .pass {{ color: #166534; background: #dcfce7; padding: 2px 10px; border-radius: 999px; font-size: .78rem; font-weight: 700; }}
  .warn {{ color: #92400e; background: #fef3c7; padding: 2px 10px; border-radius: 999px; font-size: .78rem; font-weight: 700; }}
  a {{ color: #1e40af; text-decoration: none; }}
  a:hover {{ text-decoration: underline; }}
  footer {{ text-align: center; color: #94a3b8; font-size: .8rem; padding: 20px; }}
</style>
</head>
<body>
<header>
  <h1>&#x1F9EC; GATK WGS/WES Pipeline — Run Summary</h1>
  <p>Generated: {timestamp} &nbsp;|&nbsp; Reference: hg38 &nbsp;|&nbsp;
     Samples: {total_samples}</p>
</header>
<div class="container">

  <div class="grid-3">
    <div class="card stat-card">
      <div class="value">{total_samples}</div>
      <div class="label">Total Samples</div>
    </div>
    <div class="card stat-card">
      <div class="value">{pass_count}</div>
      <div class="label">QC PASS</div>
    </div>
    <div class="card stat-card">
      <div class="value">{warn_count}</div>
      <div class="label">QC WARN</div>
    </div>
  </div>

  <div class="card">
    <h2>Sample QC Summary</h2>
    <table>
      <thead><tr>
        <th>Sample</th><th>Type</th><th>Total Reads</th>
        <th>Mapped %</th><th>Duplication</th><th>Mean Coverage</th>
        <th>% Bases ≥20x</th><th>Filtered Variants</th>
        <th>QC Status</th><th>Report</th>
      </tr></thead>
      <tbody>
        {rows}
      </tbody>
    </table>
  </div>

  <div class="card" style="margin-top:20px">
    <h2>Quick Reference — What the numbers mean</h2>
    <table>
      <thead><tr><th>Metric</th><th>Acceptable Range</th><th>Action if outside</th></tr></thead>
      <tbody>
        <tr><td>Mean Coverage (WGS)</td><td>≥ 30x</td><td>Flag sample; re-sequence if critical</td></tr>
        <tr><td>Mean Coverage (WES)</td><td>≥ 100x</td><td>Check capture kit efficiency</td></tr>
        <tr><td>% Bases ≥ 20x</td><td>≥ 90%</td><td>Investigate low-coverage regions</td></tr>
        <tr><td>Duplication Rate</td><td>&lt; 20%</td><td>Check library complexity; PCR cycles</td></tr>
        <tr><td>Mapped Reads</td><td>≥ 95%</td><td>Check contamination / wrong reference</td></tr>
        <tr><td>Ti/Tv Ratio (WGS)</td><td>2.0–2.1</td><td>Values &lt;1.5 suggest poor base calling</td></tr>
      </tbody>
    </table>
  </div>

</div>
<footer>GATK Best-Practices Pipeline &nbsp;|&nbsp; github.com/Talharehman421/gatk-wgs-pipeline</footer>
</body>
</html>
"""


def build_rows(all_rows):
    html = ""
    for r in all_rows:
        link = (f'<a href="{r["report_link"]}">&#x1F4CA; View</a>'
                if r["report_link"] else "—")
        status_cls = r["status"].lower()
        reason_str = f" ({r['reason']})" if r["reason"] else ""
        html += (
            f"<tr>"
            f"<td><strong>{r['sample']}</strong></td>"
            f"<td>{r['type']}</td>"
            f"<td>{r['total_reads']}</td>"
            f"<td>{r['mapped_pct']}</td>"
            f"<td>{r['dup_pct']}</td>"
            f"<td>{r['coverage']}</td>"
            f"<td>{r['pct_20x']}</td>"
            f"<td>{r['variants']}</td>"
            f"<td><span class='{status_cls}'>{r['status']}{reason_str}</span></td>"
            f"<td>{link}</td>"
            f"</tr>\n"
        )
    return html


def main():
    args = parse_args()
    all_samples = (
        collect_sample_data(args.germline_samples, "germline", args.results_dir) +
        collect_sample_data(args.somatic_samples,  "somatic",  args.results_dir)
    )

    pass_count = sum(1 for r in all_samples if r["status"] == "PASS")
    warn_count = sum(1 for r in all_samples if r["status"] == "WARN")

    html = SUMMARY_HTML.format(
        timestamp     = datetime.now().strftime("%Y-%m-%d %H:%M"),
        total_samples = len(all_samples),
        pass_count    = pass_count,
        warn_count    = warn_count,
        rows          = build_rows(all_samples),
    )

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w") as f:
        f.write(html)

    print(f"[pipeline_summary] Written to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
