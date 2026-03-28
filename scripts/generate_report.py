#!/usr/bin/env python3
"""
scripts/generate_report.py
==========================
Parse an ANNOVAR-annotated VCF + multianno TSV and produce:
  1. A filtered TSV of clinically relevant variants
  2. A self-contained interactive HTML report

Usage (called by Snakemake report.smk, but can also be run standalone):
    python3 generate_report.py \
        --vcf results/germline/HG002/annotated/HG002.annotated.vcf \
        --multianno results/germline/HG002/annotated/HG002.annotated.hg38_multianno.txt \
        --wgs-metrics results/preprocess/HG002/HG002.wgs_metrics.txt \
        --markdup-metrics results/preprocess/HG002/HG002.markdup_metrics.txt \
        --flagstat results/align/HG002/HG002.flagstat.txt \
        --sample HG002 \
        --sample-type germline \
        --output-html results/germline/HG002/report/HG002_variant_report.html \
        --output-tsv  results/germline/HG002/report/HG002_variants_filtered.tsv
"""

import argparse
import json
import os
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import plotly.express as px
from plotly.subplots import make_subplots
import plotly.io as pio


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def parse_args():
    p = argparse.ArgumentParser(description="Generate variant calling HTML report")
    p.add_argument("--vcf",             required=True,  help="Annotated VCF file")
    p.add_argument("--multianno",       required=True,  help="ANNOVAR multianno TSV")
    p.add_argument("--sample",          required=True,  help="Sample name")
    p.add_argument("--sample-type",     required=True,  choices=["germline","somatic"])
    p.add_argument("--output-html",     required=True,  help="Output HTML report path")
    p.add_argument("--output-tsv",      required=True,  help="Output filtered TSV path")
    p.add_argument("--wgs-metrics",     default=None,   help="CollectWgsMetrics output")
    p.add_argument("--markdup-metrics", default=None,   help="MarkDuplicates metrics")
    p.add_argument("--flagstat",        default=None,   help="samtools flagstat output")
    p.add_argument("--contamination",   default=None,   help="Contamination table (somatic)")
    return p.parse_args()


# ---------------------------------------------------------------------------
# Parsers
# ---------------------------------------------------------------------------
def parse_multianno(path: str) -> pd.DataFrame:
    """Load ANNOVAR multianno TSV into a DataFrame."""
    df = pd.read_csv(path, sep="\t", low_memory=False)
    df.columns = [c.strip() for c in df.columns]
    return df


def parse_flagstat(path: str) -> dict:
    """Extract key metrics from samtools flagstat output."""
    metrics = {}
    if not path or not os.path.exists(path):
        return metrics
    with open(path) as f:
        for line in f:
            if "total" in line and "QC-passed" in line:
                metrics["total_reads"] = int(line.split()[0])
            elif "mapped" in line and "%" in line and "primary mapped" not in line:
                parts = line.split()
                metrics["mapped_reads"] = int(parts[0])
                pct = parts[4].strip("(")
                metrics["mapped_pct"] = pct
            elif "properly paired" in line:
                metrics["properly_paired_pct"] = line.split()[4].strip("(")
    return metrics


def parse_wgs_metrics(path: str) -> dict:
    """Extract mean coverage and % bases ≥20x from CollectWgsMetrics output."""
    metrics = {}
    if not path or not os.path.exists(path):
        return metrics
    with open(path) as f:
        lines = f.readlines()
    # Find the METRICS CLASS block
    for i, line in enumerate(lines):
        if line.startswith("GENOME_TERRITORY"):
            headers = line.strip().split("\t")
            values  = lines[i+1].strip().split("\t")
            row = dict(zip(headers, values))
            metrics["mean_coverage"]   = float(row.get("MEAN_COVERAGE", 0))
            metrics["pct_20x"]         = float(row.get("PCT_20X", 0)) * 100
            metrics["pct_30x"]         = float(row.get("PCT_30X", 0)) * 100
            break
    return metrics


def parse_markdup_metrics(path: str) -> dict:
    """Extract duplication rate from MarkDuplicates metrics."""
    metrics = {}
    if not path or not os.path.exists(path):
        return metrics
    with open(path) as f:
        lines = f.readlines()
    for i, line in enumerate(lines):
        if line.startswith("ESTIMATED_LIBRARY_SIZE") or line.startswith("LIBRARY"):
            headers = line.strip().split("\t")
            if i + 1 < len(lines):
                values = lines[i+1].strip().split("\t")
                row = dict(zip(headers, values))
                dup_pct = float(row.get("PERCENT_DUPLICATION", 0)) * 100
                metrics["duplication_pct"] = round(dup_pct, 2)
            break
    return metrics


def parse_contamination(path: str) -> dict:
    if not path or not os.path.exists(path):
        return {}
    with open(path) as f:
        lines = [l for l in f if not l.startswith("#")]
    if len(lines) >= 2:
        headers = lines[0].strip().split("\t")
        values  = lines[1].strip().split("\t")
        row = dict(zip(headers, values))
        return {"contamination": float(row.get("contamination", 0)) * 100}
    return {}


# ---------------------------------------------------------------------------
# Variant statistics
# ---------------------------------------------------------------------------
def compute_variant_stats(df: pd.DataFrame, sample_type: str) -> dict:
    stats = {}

    # Variant type counts
    if "ExonicFunc.refGene" in df.columns:
        exonic = df["ExonicFunc.refGene"].value_counts().to_dict()
        stats["exonic_func_counts"] = exonic

    if "Func.refGene" in df.columns:
        stats["func_counts"] = df["Func.refGene"].value_counts().to_dict()

    # Count SNVs vs indels
    snv_mask   = (df["Ref"].str.len() == 1) & (df["Alt"].str.len() == 1)
    indel_mask = ~snv_mask
    stats["snv_count"]   = int(snv_mask.sum())
    stats["indel_count"] = int(indel_mask.sum())
    stats["total"]       = len(df)

    # Ti / Tv ratio (transitions vs transversions among SNVs)
    transitions   = {"AG","GA","CT","TC"}
    transversions = {"AC","CA","AT","TA","GC","CG","GT","TG"}
    snv_df = df[snv_mask]
    ti = snv_df.apply(lambda r: (r["Ref"]+r["Alt"]) in transitions, axis=1).sum()
    tv = snv_df.apply(lambda r: (r["Ref"]+r["Alt"]) in transversions, axis=1).sum()
    stats["ti_count"] = int(ti)
    stats["tv_count"] = int(tv)
    stats["titv_ratio"] = round(ti / tv, 3) if tv > 0 else None

    # ClinVar hits
    clinvar_col = [c for c in df.columns if "clinvar" in c.lower() and "sig" in c.lower()]
    if clinvar_col:
        col = clinvar_col[0]
        pathogenic_mask = df[col].str.contains("pathogenic", case=False, na=False)
        stats["pathogenic_count"] = int(pathogenic_mask.sum())
        stats["clinvar_hits"] = df[pathogenic_mask][
            ["Chr","Start","End","Ref","Alt","Gene.refGene", col]
        ].head(50).to_dict(orient="records")
    else:
        stats["pathogenic_count"] = 0
        stats["clinvar_hits"] = []

    return stats


def filter_variants(df: pd.DataFrame, sample_type: str) -> pd.DataFrame:
    """Apply basic clinical relevance filters to reduce variant table size."""
    cols_to_keep = [
        "Chr", "Start", "End", "Ref", "Alt",
        "Gene.refGene", "Func.refGene", "ExonicFunc.refGene",
        "AAChange.refGene",
    ]
    # Add gnomAD AF column if present
    gnomad_col = [c for c in df.columns if "gnomad" in c.lower() and "af" in c.lower()]
    clinvar_col = [c for c in df.columns if "clinvar" in c.lower()]
    cadd_col    = [c for c in df.columns if "cadd" in c.lower() and "phred" in c.lower()]

    for extra in gnomad_col + clinvar_col + cadd_col:
        if extra not in cols_to_keep:
            cols_to_keep.append(extra)

    existing = [c for c in cols_to_keep if c in df.columns]
    filtered = df[existing].copy()

    # Filter out common variants (gnomAD AF > 1%) for germline
    if sample_type == "germline" and gnomad_col:
        col = gnomad_col[0]
        filtered[col] = pd.to_numeric(filtered[col], errors="coerce")
        filtered = filtered[(filtered[col] < 0.01) | filtered[col].isna()]

    # Keep only coding/splicing for germline report table
    if sample_type == "germline" and "Func.refGene" in filtered.columns:
        keep_func = {"exonic", "splicing", "exonic;splicing"}
        filtered = filtered[filtered["Func.refGene"].isin(keep_func)]

    return filtered.reset_index(drop=True)


# ---------------------------------------------------------------------------
# Plotly chart helpers
# ---------------------------------------------------------------------------
def variant_type_pie(stats: dict) -> str:
    labels = ["SNV", "Indel"]
    values = [stats["snv_count"], stats["indel_count"]]
    fig = go.Figure(go.Pie(labels=labels, values=values,
                           marker_colors=["#3b82f6","#f59e0b"]))
    fig.update_layout(title="SNV vs Indel", margin=dict(t=40,b=10,l=10,r=10),
                      height=300, paper_bgcolor="rgba(0,0,0,0)")
    return pio.to_html(fig, full_html=False, include_plotlyjs=False)


def func_bar_chart(stats: dict) -> str:
    fc = stats.get("func_counts", {})
    if not fc:
        return ""
    labels = list(fc.keys())
    values = list(fc.values())
    fig = go.Figure(go.Bar(x=labels, y=values, marker_color="#3b82f6"))
    fig.update_layout(title="Variant Consequence", xaxis_tickangle=-35,
                      height=320, margin=dict(t=40,b=80,l=40,r=10),
                      paper_bgcolor="rgba(0,0,0,0)")
    return pio.to_html(fig, full_html=False, include_plotlyjs=False)


# ---------------------------------------------------------------------------
# HTML report template
# ---------------------------------------------------------------------------
HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{sample} Variant Report</title>
<script src="https://cdn.plot.ly/plotly-2.27.0.min.js"></script>
<link rel="stylesheet" href="https://cdn.datatables.net/1.13.6/css/jquery.dataTables.min.css">
<script src="https://code.jquery.com/jquery-3.7.0.min.js"></script>
<script src="https://cdn.datatables.net/1.13.6/js/jquery.dataTables.min.js"></script>
<style>
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  body {{ font-family: 'Segoe UI', sans-serif; background: #f8fafc; color: #1e293b; }}
  header {{ background: linear-gradient(135deg, #1e40af, #3b82f6);
             color: white; padding: 28px 40px; }}
  header h1 {{ font-size: 1.8rem; font-weight: 700; }}
  header p  {{ opacity: 0.85; margin-top: 6px; font-size: 0.95rem; }}
  .container {{ max-width: 1300px; margin: 0 auto; padding: 30px 20px; }}
  .grid-4 {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 16px; margin-bottom: 28px; }}
  .grid-2 {{ display: grid; grid-template-columns: 1fr 1fr; gap: 20px; margin-bottom: 28px; }}
  .card {{ background: white; border-radius: 10px; padding: 20px;
            box-shadow: 0 1px 3px rgba(0,0,0,.08); }}
  .stat-card {{ text-align: center; }}
  .stat-card .value {{ font-size: 2.2rem; font-weight: 700; color: #1e40af; }}
  .stat-card .label {{ font-size: 0.82rem; color: #64748b; margin-top: 4px; text-transform: uppercase; letter-spacing: .04em; }}
  .stat-card.warn .value {{ color: #dc2626; }}
  h2 {{ font-size: 1.2rem; font-weight: 600; margin-bottom: 14px; color: #1e293b; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.82rem; }}
  th {{ background: #1e40af; color: white; padding: 8px 10px; text-align: left; }}
  td {{ padding: 7px 10px; border-bottom: 1px solid #e2e8f0; }}
  tr:nth-child(even) {{ background: #f1f5f9; }}
  .badge {{ display: inline-block; padding: 2px 8px; border-radius: 999px;
             font-size: 0.75rem; font-weight: 600; }}
  .badge-red  {{ background: #fee2e2; color: #b91c1c; }}
  .badge-blue {{ background: #dbeafe; color: #1e40af; }}
  .badge-green{{ background: #dcfce7; color: #166534; }}
  .section {{ margin-bottom: 28px; }}
  .titv {{ display: flex; gap: 20px; align-items: center; padding: 16px; }}
  .titv .big {{ font-size: 2.4rem; font-weight: 700; color: #1e40af; }}
  footer {{ text-align: center; color: #94a3b8; font-size: 0.8rem; padding: 20px; }}
</style>
</head>
<body>
<header>
  <h1>&#x1F9EC; {sample} — {sample_type_label} Variant Report</h1>
  <p>Pipeline: GATK Best-Practices WGS/WES &nbsp;|&nbsp;
     Generated: {timestamp} &nbsp;|&nbsp;
     Reference: hg38</p>
</header>

<div class="container">

  <!-- ── QC summary cards ──────────────────────────────────────────── -->
  <div class="grid-4">
    <div class="card stat-card">
      <div class="value">{total_variants:,}</div>
      <div class="label">Total Variants</div>
    </div>
    <div class="card stat-card">
      <div class="value">{snv_count:,}</div>
      <div class="label">SNVs</div>
    </div>
    <div class="card stat-card">
      <div class="value">{indel_count:,}</div>
      <div class="label">Indels</div>
    </div>
    <div class="card stat-card {path_warn}">
      <div class="value">{pathogenic_count}</div>
      <div class="label">ClinVar Pathogenic</div>
    </div>
  </div>

  <!-- ── Sequencing QC ──────────────────────────────────────────────── -->
  <div class="grid-4" style="margin-bottom:28px">
    <div class="card stat-card">
      <div class="value">{mean_coverage:.1f}x</div>
      <div class="label">Mean Coverage</div>
    </div>
    <div class="card stat-card">
      <div class="value">{pct_20x:.1f}%</div>
      <div class="label">Bases ≥ 20x</div>
    </div>
    <div class="card stat-card">
      <div class="value">{mapped_pct}</div>
      <div class="label">Reads Mapped</div>
    </div>
    <div class="card stat-card {dup_warn}">
      <div class="value">{duplication_pct:.1f}%</div>
      <div class="label">Duplication Rate</div>
    </div>
  </div>

  <!-- ── Charts ────────────────────────────────────────────────────── -->
  <div class="grid-2 section">
    <div class="card">
      <h2>Variant Type Distribution</h2>
      {pie_chart}
    </div>
    <div class="card">
      <h2>Transition / Transversion Ratio</h2>
      <div class="titv">
        <div class="big">{titv_ratio}</div>
        <div>
          <div>Transitions: <strong>{ti_count:,}</strong></div>
          <div>Transversions: <strong>{tv_count:,}</strong></div>
          <br>
          <div style="font-size:.85rem;color:#64748b">
            Expected Ti/Tv: 2.0–2.1 (WGS) &nbsp;/&nbsp; 2.6–3.0 (WES exome)<br>
            Values far outside this range suggest pipeline issues.
          </div>
        </div>
      </div>
    </div>
  </div>

  <div class="card section">
    <h2>Variant Consequence</h2>
    {func_chart}
  </div>

  <!-- ── ClinVar Pathogenic Hits ───────────────────────────────────── -->
  <div class="card section">
    <h2>&#x26A0;&#xFE0F; ClinVar Pathogenic / Likely-Pathogenic Variants</h2>
    {clinvar_table}
  </div>

  <!-- ── All filtered variants ─────────────────────────────────────── -->
  <div class="card section">
    <h2>Filtered Variant Table
      <span style="font-weight:400;font-size:.85rem;color:#64748b">
        (rare coding/splicing variants — gnomAD AF &lt; 1%)
      </span>
    </h2>
    <table id="variantTable" class="display" style="width:100%">
      <thead><tr>
        {table_headers}
      </tr></thead>
      <tbody>
        {table_rows}
      </tbody>
    </table>
  </div>

</div>

<footer>
  GATK Best-Practices Pipeline &nbsp;|&nbsp; github.com/Talharehman421/gatk-wgs-pipeline
</footer>

<script>
$(document).ready(function() {{
    $('#variantTable').DataTable({{
        pageLength: 25,
        order: [[0, 'asc']],
        scrollX: true
    }});
}});
</script>
</body>
</html>
"""


def build_clinvar_table(hits: list) -> str:
    if not hits:
        return "<p style='color:#64748b'>No pathogenic ClinVar variants detected.</p>"
    headers = list(hits[0].keys())
    rows = ""
    for h in hits:
        rows += "<tr>" + "".join(f"<td>{h.get(k,'.')}</td>" for k in headers) + "</tr>"
    head = "".join(f"<th>{h}</th>" for h in headers)
    return f"<table><thead><tr>{head}</tr></thead><tbody>{rows}</tbody></table>"


def build_variant_table(df: pd.DataFrame) -> tuple[str, str]:
    if df.empty:
        return "<th>No data</th>", "<tr><td>No variants passed filters</td></tr>"
    headers = "".join(f"<th>{c}</th>" for c in df.columns)
    rows = ""
    for _, row in df.iterrows():
        cells = "".join(f"<td>{v}</td>" for v in row)
        rows += f"<tr>{cells}</tr>"
    return headers, rows


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    args = parse_args()

    # Parse inputs
    df_anno   = parse_multianno(args.multianno)
    flagstat  = parse_flagstat(args.flagstat)
    wgs_m     = parse_wgs_metrics(args.wgs_metrics)
    dup_m     = parse_markdup_metrics(args.markdup_metrics)
    contam    = parse_contamination(args.contamination)

    # Compute stats
    stats = compute_variant_stats(df_anno, args.sample_type)

    # Filter for TSV + table
    df_filtered = filter_variants(df_anno, args.sample_type)
    df_filtered.to_csv(args.output_tsv, sep="\t", index=False)

    # Charts
    pie  = variant_type_pie(stats)
    func = func_bar_chart(stats)

    # Table HTML
    th, tr = build_variant_table(df_filtered.head(500))
    clinvar_tbl = build_clinvar_table(stats["clinvar_hits"])

    # Render
    html = HTML_TEMPLATE.format(
        sample             = args.sample,
        sample_type_label  = args.sample_type.capitalize(),
        timestamp          = datetime.now().strftime("%Y-%m-%d %H:%M"),
        total_variants     = stats["total"],
        snv_count          = stats["snv_count"],
        indel_count        = stats["indel_count"],
        pathogenic_count   = stats["pathogenic_count"],
        path_warn          = "warn" if stats["pathogenic_count"] > 0 else "",
        mean_coverage      = wgs_m.get("mean_coverage", 0),
        pct_20x            = wgs_m.get("pct_20x", 0),
        mapped_pct         = flagstat.get("mapped_pct", "N/A"),
        duplication_pct    = dup_m.get("duplication_pct", 0),
        dup_warn           = "warn" if dup_m.get("duplication_pct", 0) > 20 else "",
        titv_ratio         = stats.get("titv_ratio", "N/A"),
        ti_count           = stats.get("ti_count", 0),
        tv_count           = stats.get("tv_count", 0),
        pie_chart          = pie,
        func_chart         = func,
        clinvar_table      = clinvar_tbl,
        table_headers      = th,
        table_rows         = tr,
    )

    Path(args.output_html).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output_html, "w") as f:
        f.write(html)

    print(f"[generate_report] Report written to {args.output_html}", file=sys.stderr)
    print(f"[generate_report] TSV written to {args.output_tsv}", file=sys.stderr)
    print(f"[generate_report] Total variants: {stats['total']}", file=sys.stderr)
    print(f"[generate_report] Pathogenic hits: {stats['pathogenic_count']}", file=sys.stderr)


if __name__ == "__main__":
    main()
