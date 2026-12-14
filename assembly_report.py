#!/usr/bin/env python3
"""
assembly_report.py — HTML quality report for the de novo transcriptome pipeline.

Reads the output folder of denovo_transcriptome_pipeline.sh and writes a
single self-contained HTML file (no internet needed to open it) with:

  * read trimming summary (fastp), per library
  * assembly statistics for Trinity, rnaSPAdes and the EvidentialGene sets
    (N50, N90, lengths, GC, genes vs transcripts)
  * BUSCO completeness for every assembly that has a BUSCO run
  * length distributions and Nx curves
  * EvidentialGene details: redundancy reduction, which assembler each final
    transcript came from, ORF completeness and protein lengths

It also writes 05_qc/assembly_stats_detailed.tsv with the same numbers.

Usage:
    python3 assembly_report.py OUTDIR [--out OUTDIR/assembly_report.html]

Only the Python standard library is used.
"""

import argparse
import bisect
import datetime as _dt
import glob
import gzip
import html
import json
import math
import os
import re
import statistics
import sys

# ─────────────────────────────────────────────────────────────────────────────
#  Colours (validated categorical palette, light surface)
# ─────────────────────────────────────────────────────────────────────────────

# Assembly identity colours: fixed per assembly in every chart.
ASSEMBLY_COLOURS = {
    "Trinity": "#257de0",                          # blue
    "rnaSPAdes": "#f47230",                        # orange
    "EvidentialGene (main isoforms)": "#00b894",   # aqua
    "EvidentialGene (all isoforms)": "#f2a600",    # yellow
}
# BUSCO categories: complete split into a dark/light blue pair, then F and M.
BUSCO_COLOURS = {"S": "#1b64be", "D": "#84b9f3", "F": "#f2a600", "M": "#ec4647"}
BUSCO_NAMES = {"S": "Complete, single-copy", "D": "Complete, duplicated",
               "F": "Fragmented", "M": "Missing"}
# Ordered categories (ORF completeness, read fate)
ORDERED_COLOURS = ["#1b64be", "#84b9f3", "#f2a600", "#ec4647"]

TEXT = "#191919"
TEXT2 = "#666666"
GRID = "#e6e6e6"
AXIS = "#bdbdbd"
SURFACE = "#ffffff"


# ─────────────────────────────────────────────────────────────────────────────
#  Reading inputs
# ─────────────────────────────────────────────────────────────────────────────

def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def read_fasta_stats(path):
    """Return lists of (id, header, length) and total GC/ACGT counts."""
    records = []
    gc = acgt = 0
    seq_id = header = None
    length = 0
    with open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if seq_id is not None:
                    records.append((seq_id, header, length))
                header = line[1:].decode(errors="replace").rstrip("\n\r")
                seq_id = header.split()[0] if header.split() else header
                length = 0
            else:
                s = line.strip().upper()
                length += len(s)
                g = s.count(b"G") + s.count(b"C")
                gc += g
                acgt += g + s.count(b"A") + s.count(b"T")
        if seq_id is not None:
            records.append((seq_id, header, length))
    return records, gc, acgt


def gene_of(assembler, seq_id):
    """Map a transcript ID to its gene/locus ID for each assembler's naming."""
    if assembler == "Trinity":
        # Trinity_TRINITY_DN1000_c115_g5_i1 -> ..._g5
        return re.sub(r"_i\d+$", "", seq_id)
    if assembler == "rnaSPAdes":
        # rnaSPAdes_NODE_1_length_1500_cov_12.3_g0_i0 -> g0
        m = re.search(r"_g(\d+)_i\d+$", seq_id)
        return "g" + m.group(1) if m else seq_id
    # EvidentialGene: PlacitEVm000025t1 -> PlacitEVm000025
    return re.sub(r"t\d+$", "", seq_id)


def nx_values(sorted_desc, total):
    """Nx for x = 0..100: length L such that contigs >= L hold x% of bases."""
    out = []
    if not sorted_desc:
        return [0] * 101
    cum = 0
    i = 0
    for x in range(0, 101):
        target = total * x / 100.0
        while i < len(sorted_desc) and cum < target:
            cum += sorted_desc[i]
            i += 1
        out.append(sorted_desc[max(i - 1, 0)])
    return out


def assembly_stats(label, path):
    records, gc, acgt = read_fasta_stats(path)
    lengths = [r[2] for r in records]
    if not lengths:
        return None
    sorted_desc = sorted(lengths, reverse=True)
    total = sum(lengths)

    def nx(x):
        target = total * x / 100.0
        cum = 0
        for i, L in enumerate(sorted_desc):
            cum += L
            if cum >= target:
                return L, i + 1
        return sorted_desc[-1], len(sorted_desc)

    n50, l50 = nx(50)
    n90, _ = nx(90)
    assembler = "Trinity" if label == "Trinity" else \
        "rnaSPAdes" if label == "rnaSPAdes" else "EvidentialGene"
    genes = {}
    for seq_id, _h, _L in records:
        g = gene_of(assembler, seq_id)
        genes[g] = genes.get(g, 0) + 1
    return {
        "label": label,
        "path": path,
        "records": records,
        "lengths": lengths,
        "n": len(lengths),
        "genes": len(genes),
        "tx_per_gene": len(lengths) / len(genes) if genes else float("nan"),
        "total": total,
        "n50": n50, "l50": l50, "n90": n90,
        "mean": total / len(lengths),
        "median": statistics.median(lengths),
        "min": sorted_desc[-1], "max": sorted_desc[0],
        "gc": 100.0 * gc / acgt if acgt else float("nan"),
        "ge500": sum(1 for L in lengths if L >= 500),
        "ge1000": sum(1 for L in lengths if L >= 1000),
        "nx": nx_values(sorted_desc, total),
    }


ONE_LINE_RE = re.compile(
    r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)")


def read_busco(run_dir):
    """Parse a BUSCO run folder (v5/v6). JSON first, then the text summary."""
    if not run_dir or not os.path.isdir(run_dir):
        return None
    res = None
    for jf in sorted(glob.glob(os.path.join(run_dir, "short_summary*.json"))):
        try:
            with open(jf) as fh:
                data = json.load(fh)
            r = data.get("results", {})
            m = ONE_LINE_RE.search(r.get("one_line_summary", ""))
            if m:
                res = {"line": m.group(0),
                       "C": float(m.group(1)), "S": float(m.group(2)),
                       "D": float(m.group(3)), "F": float(m.group(4)),
                       "M": float(m.group(5)), "n": int(m.group(6)),
                       "nS": r.get("Single copy BUSCOs"),
                       "nD": r.get("Multi copy BUSCOs"),
                       "nF": r.get("Fragmented BUSCOs"),
                       "nM": r.get("Missing BUSCOs"),
                       "lineage": (data.get("lineage_dataset") or {}).get("name", ""),
                       "file": jf}
                break
        except (OSError, ValueError):
            continue
    if res is None:
        for tf in sorted(glob.glob(os.path.join(run_dir, "short_summary*.txt"))):
            with open(tf) as fh:
                txt = fh.read()
            m = ONE_LINE_RE.search(txt)
            if not m:
                continue

            def count(tag):
                mm = re.search(r"(\d+)\s+[^\n]*\(" + tag + r"\)", txt)
                return int(mm.group(1)) if mm else None

            lin = re.search(r"lineage dataset is: (\S+)", txt)
            res = {"line": m.group(0),
                   "C": float(m.group(1)), "S": float(m.group(2)),
                   "D": float(m.group(3)), "F": float(m.group(4)),
                   "M": float(m.group(5)), "n": int(m.group(6)),
                   "nS": count("S"), "nD": count("D"), "nF": count("F"),
                   "nM": count("M"), "lineage": lin.group(1) if lin else "",
                   "file": tf}
            break
    return res


def read_fastp(json_path):
    try:
        with open(json_path) as fh:
            d = json.load(fh)
    except (OSError, ValueError):
        return None
    s = d.get("summary", {})
    b, a = s.get("before_filtering", {}), s.get("after_filtering", {})
    f = d.get("filtering_result", {})
    return {
        "reads_in": b.get("total_reads", 0),
        "reads_out": a.get("total_reads", 0),
        "bases_in": b.get("total_bases", 0),
        "bases_out": a.get("total_bases", 0),
        "q30_in": 100 * b.get("q30_rate", 0),
        "q30_out": 100 * a.get("q30_rate", 0),
        "gc_out": 100 * a.get("gc_content", 0),
        "mean_len_out": (a.get("read1_mean_length", 0) + a.get("read2_mean_length", 0)) / 2,
        "passed": f.get("passed_filter_reads", 0),
        "low_quality": f.get("low_quality_reads", 0) + f.get("too_many_N_reads", 0),
        "too_short": f.get("too_short_reads", 0) + f.get("too_long_reads", 0),
        "low_complexity": f.get("low_complexity_reads", 0),
        "dup": 100 * d.get("duplication", {}).get("rate", 0),
        "adapter_reads": d.get("adapter_cutting", {}).get("adapter_trimmed_reads", 0),
    }


def read_run_info(path):
    info = []
    if os.path.isfile(path):
        with open(path) as fh:
            for line in fh:
                if "\t" in line:
                    k, v = line.rstrip("\n").split("\t", 1)
                    info.append((k, v))
    return info


def evigene_details(stats_all, combined_path):
    """Class, ORF completeness, protein length and source assembler per transcript."""
    rows = []
    for seq_id, header, L in stats_all["records"]:
        attrs = dict(re.findall(r"(\w+)=([^;]*);", header))
        aalen = attrs.get("aalen", "")
        aa = re.match(r"\s*(\d+)", aalen)
        compl = aalen.split(",")[-1].strip() if aalen.count(",") >= 2 else "unknown"
        oid = attrs.get("oid", "")
        src = "Trinity" if oid.startswith("Trinity_") else \
            "rnaSPAdes" if oid.startswith("rnaSPAdes_") else "other"
        rows.append({
            "id": seq_id,
            "main": bool(re.search(r"t1$", seq_id)),
            "cls": attrs.get("evgclass", "unknown"),
            "aa": int(aa.group(1)) if aa else None,
            "compl": compl,
            "src": src,
        })
    n_input = None
    if combined_path and os.path.isfile(combined_path):
        n_input = 0
        with open(combined_path, "rb") as fh:
            for line in fh:
                if line.startswith(b">"):
                    n_input += 1
    return rows, n_input


# ─────────────────────────────────────────────────────────────────────────────
#  Formatting helpers
# ─────────────────────────────────────────────────────────────────────────────

def esc(x):
    return html.escape(str(x), quote=True)


def fmt_int(x):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "–"
    return f"{int(round(x)):,}"


def fmt_f(x, d=1):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "–"
    return f"{x:,.{d}f}"


def fmt_bp(x):
    if x >= 1e9:
        return f"{x/1e9:.2f} Gb"
    if x >= 1e6:
        return f"{x/1e6:.1f} Mb"
    if x >= 1e3:
        return f"{x/1e3:.1f} kb"
    return f"{int(x)} bp"


def nice_len(v):
    if v >= 1000:
        return f"{v/1000:g}k"
    return f"{v:g}"


# ─────────────────────────────────────────────────────────────────────────────
#  SVG charts (inline, hover tooltips, no external libraries)
# ─────────────────────────────────────────────────────────────────────────────

FONT = "font-family:inherit"


def legend_html(items):
    """items: list of (name, colour)."""
    if len(items) < 2:
        return ""
    parts = []
    for name, col in items:
        parts.append(f'<span class="lg"><span class="sw" style="background:{col}"></span>{esc(name)}</span>')
    return '<div class="legend">' + "".join(parts) + "</div>"


def data_table(headers, rows):
    h = "".join(f"<th>{esc(x)}</th>" for x in headers)
    body = "".join("<tr>" + "".join(f"<td>{esc(c)}</td>" for c in r) + "</tr>" for r in rows)
    return (f'<details class="dt"><summary>Show data</summary>'
            f'<table class="data"><thead><tr>{h}</tr></thead><tbody>{body}</tbody></table></details>')


def stacked_hbar(rows, seg_keys, seg_names, seg_colours, unit="%", right_labels=None,
                 width=820, label_w=230, right_w=230, sub_labels=None):
    """rows: list of (row_label, {seg_key: value}, {seg_key: tooltip_extra}).
    Values are drawn as shares of the row total (percent)."""
    bar_h, gap = 26, 14
    sub_h = 18 if sub_labels else 0
    top = 6
    h = top + len(rows) * (bar_h + sub_h + gap)
    plot_w = width - label_w - right_w
    out = [f'<svg class="chart" viewBox="0 0 {width} {h}" width="100%" role="img" style="{FONT}">']
    for i, (lab, vals, extra) in enumerate(rows):
        y = top + i * (bar_h + sub_h + gap)
        total = sum(max(vals.get(k, 0) or 0, 0) for k in seg_keys) or 1
        out.append(f'<text x="{label_w - 10}" y="{y + bar_h/2 + 4}" text-anchor="end" '
                   f'font-size="13" fill="{TEXT}">{esc(lab)}</text>')
        x = label_w
        drawn = [k for k in seg_keys if (vals.get(k, 0) or 0) > 0]
        for j, k in enumerate(drawn):
            v = vals.get(k, 0) or 0
            w = plot_w * v / total
            pct = 100.0 * v / total
            tip = f"{lab}\n{seg_names[k]}: {pct:.1f}%"
            if extra and extra.get(k) is not None:
                tip += f" ({extra[k]})"
            # 2px surface gap between segments
            out.append(f'<rect x="{x:.2f}" y="{y}" width="{max(w,0.5):.2f}" height="{bar_h}" '
                       f'fill="{seg_colours[k]}" stroke="{SURFACE}" stroke-width="2">'
                       f'<title>{esc(tip)}</title></rect>')
            x += w
        if right_labels:
            out.append(f'<text x="{label_w + plot_w + 10}" y="{y + bar_h/2 + 4}" font-size="12" '
                       f'fill="{TEXT2}">{esc(right_labels[i])}</text>')
        if sub_labels:
            out.append(f'<text x="{label_w}" y="{y + bar_h + 14}" font-size="11.5" '
                       f'fill="{TEXT2}">{esc(sub_labels[i])}</text>')
    out.append("</svg>")
    return "".join(out)


def line_chart(chart_id, series, x_label, y_label, xlog=False, ylog=False,
               x_ticks=None, y_ticks=None, x_fmt=None, y_fmt=None,
               width=820, height=340, y_min=None, y_max=None, x_min=None, x_max=None):
    """series: list of (name, colour, [(x, y), ...]). Hover shows all series at x."""
    ml, mr, mt, mb = 70, 20, 12, 46
    pw, ph = width - ml - mr, height - mt - mb
    xs = [p[0] for _, _, pts in series for p in pts]
    ys = [p[1] for _, _, pts in series for p in pts if not ylog or p[1] > 0]
    if not xs or not ys:
        return "<p class='muted'>No data.</p>"
    x0 = x_min if x_min is not None else min(xs)
    x1 = x_max if x_max is not None else max(xs)
    y0 = y_min if y_min is not None else (min(ys) if ylog else 0)
    y1 = y_max if y_max is not None else max(ys) * (1.05 if not ylog else 1.3)
    if x1 == x0:
        x1 = x0 + 1
    if y1 == y0:
        y1 = y0 + 1
    tx = (lambda v: math.log10(v)) if xlog else (lambda v: v)
    ty = (lambda v: math.log10(max(v, 1e-12))) if ylog else (lambda v: v)
    X0, X1, Y0, Y1 = tx(x0), tx(x1), ty(y0), ty(y1)

    def px(v):
        return ml + pw * (tx(v) - X0) / (X1 - X0)

    def py(v):
        return mt + ph - ph * (ty(v) - Y0) / (Y1 - Y0)

    x_fmt = x_fmt or (lambda v: f"{v:g}")
    y_fmt = y_fmt or (lambda v: f"{v:g}")
    out = [f'<div class="lc" id="{chart_id}"><svg class="chart" viewBox="0 0 {width} {height}" '
           f'width="100%" role="img" style="{FONT}">']
    # grid + ticks
    for v in (y_ticks or []):
        if y0 <= v <= y1:
            y = py(v)
            out.append(f'<line x1="{ml}" x2="{ml+pw}" y1="{y:.1f}" y2="{y:.1f}" stroke="{GRID}"/>')
            out.append(f'<text x="{ml-8}" y="{y+4:.1f}" text-anchor="end" font-size="11" fill="{TEXT2}">{esc(y_fmt(v))}</text>')
    for v in (x_ticks or []):
        if x0 <= v <= x1:
            x = px(v)
            out.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{mt+ph}" y2="{mt+ph+5}" stroke="{AXIS}"/>')
            out.append(f'<text x="{x:.1f}" y="{mt+ph+18}" text-anchor="middle" font-size="11" fill="{TEXT2}">{esc(x_fmt(v))}</text>')
    out.append(f'<line x1="{ml}" x2="{ml+pw}" y1="{mt+ph}" y2="{mt+ph}" stroke="{AXIS}"/>')
    out.append(f'<text x="{ml+pw/2}" y="{height-6}" text-anchor="middle" font-size="12" fill="{TEXT2}">{esc(x_label)}</text>')
    out.append(f'<text transform="translate(16,{mt+ph/2}) rotate(-90)" text-anchor="middle" font-size="12" fill="{TEXT2}">{esc(y_label)}</text>')
    # lines
    js_series = []
    for name, col, pts in series:
        pts = [(x, y) for x, y in pts if (not ylog or y > 0) and (not xlog or x > 0)]
        if not pts:
            continue
        d = " ".join(f"{'M' if i == 0 else 'L'}{px(x):.1f},{py(y):.1f}" for i, (x, y) in enumerate(pts))
        out.append(f'<path d="{d}" fill="none" stroke="{col}" stroke-width="2" '
                   f'stroke-linejoin="round" stroke-linecap="round"/>')
        js_series.append({"name": name, "col": col,
                          "pts": [[round(px(x), 2), round(py(y), 2), x_fmt(x), y_fmt(y)] for x, y in pts]})
    # hover layer
    out.append(f'<line class="xh" x1="0" x2="0" y1="{mt}" y2="{mt+ph}" stroke="{TEXT2}" '
               f'stroke-dasharray="3,3" visibility="hidden"/>')
    out.append(f'<g class="dots"></g>')
    out.append(f'<rect class="hit" x="{ml}" y="{mt}" width="{pw}" height="{ph}" fill="transparent"/>')
    out.append("</svg><div class='tip'></div></div>")
    out.append(f"<script>initLine({json.dumps(chart_id)},{json.dumps(js_series)},"
               f"{json.dumps(x_label)},{json.dumps(y_label)});</script>")
    return "".join(out)


def log_bins(lo, hi, per_decade=12):
    a, b = math.log10(lo), math.log10(hi)
    n = max(1, int(math.ceil((b - a) * per_decade)))
    return [10 ** (a + (b - a) * i / n) for i in range(n + 1)]


def freq_polygon(values, edges):
    """Percent of values per bin, at geometric bin centres."""
    counts = [0] * (len(edges) - 1)
    for v in values:
        if v < edges[0] or v > edges[-1]:
            continue
        i = bisect.bisect_right(edges, v) - 1
        counts[min(max(i, 0), len(counts) - 1)] += 1
    n = len(values) or 1
    return [(math.sqrt(edges[i] * edges[i + 1]), 100.0 * c / n) for i, c in enumerate(counts)]


# ─────────────────────────────────────────────────────────────────────────────
#  Report
# ─────────────────────────────────────────────────────────────────────────────

CSS = """
:root{--text:#191919;--text2:#666;--line:#e6e6e6;--bg:#fff;--soft:#f6f7f9}
*{box-sizing:border-box}
body{margin:0;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;
 color:var(--text);background:var(--bg);line-height:1.5;font-size:15px}
main{max-width:1000px;margin:0 auto;padding:32px 24px 80px}
h1{font-size:26px;margin:0 0 4px} h2{font-size:20px;margin:44px 0 6px;padding-top:12px;border-top:1px solid var(--line)}
h3{font-size:15px;margin:26px 0 6px}
.muted{color:var(--text2)} .small{font-size:13px}
nav{margin:14px 0 6px;font-size:14px} nav a{margin-right:14px;color:#1b64be;text-decoration:none}
.tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(165px,1fr));gap:12px;margin:22px 0}
.tile{background:var(--soft);border-radius:10px;padding:14px 16px}
.tile .v{font-size:28px;font-weight:650;letter-spacing:-.01em} .tile .k{font-size:13px;color:var(--text2)}
table.stats,table.data{border-collapse:collapse;width:100%;font-size:13.5px;margin:8px 0}
table.stats th,table.stats td,table.data th,table.data td{padding:6px 8px;border-bottom:1px solid var(--line);text-align:right;white-space:nowrap}
table.stats th:first-child,table.stats td:first-child,table.data th:first-child,table.data td:first-child{text-align:left}
table.stats thead th,table.data thead th{color:var(--text2);font-weight:600;border-bottom:1px solid #ccc;white-space:normal;vertical-align:bottom}
.scroll{overflow-x:auto}
.sw{display:inline-block;width:12px;height:12px;border-radius:3px;margin-right:6px;vertical-align:-1px}
.legend{display:flex;flex-wrap:wrap;gap:16px;font-size:13px;margin:6px 0 4px}
.chart{display:block;max-width:100%}
.lc{position:relative}
.tip{position:absolute;pointer-events:none;background:#fff;border:1px solid #ddd;border-radius:8px;
 box-shadow:0 4px 14px rgba(0,0,0,.12);padding:8px 10px;font-size:12.5px;display:none;min-width:160px;z-index:5}
.tip .r{display:flex;justify-content:space-between;gap:12px} .tip b{font-weight:600}
details.dt{margin:4px 0 10px;font-size:13px} details.dt summary{cursor:pointer;color:#1b64be}
.note{background:var(--soft);border-radius:8px;padding:10px 14px;font-size:13.5px;margin:10px 0}
.warn{background:#fff6e5;border-radius:8px;padding:10px 14px;font-size:13.5px;margin:10px 0}
code{font-size:12.5px;background:var(--soft);padding:1px 4px;border-radius:4px}
@media print{nav,details.dt summary{display:none}}
"""

JS = """
function initLine(id, series, xl, yl){
  const root=document.getElementById(id); if(!root) return;
  const svg=root.querySelector('svg'), hit=svg.querySelector('.hit'), xh=svg.querySelector('.xh'),
        dots=svg.querySelector('.dots'), tip=root.querySelector('.tip');
  const NS='http://www.w3.org/2000/svg';
  function nearest(pts,x){let b=0,bd=1e9;for(let i=0;i<pts.length;i++){const d=Math.abs(pts[i][0]-x);if(d<bd){bd=d;b=i}}return pts[b]}
  hit.addEventListener('mousemove',e=>{
    const pt=svg.createSVGPoint(); pt.x=e.clientX; pt.y=e.clientY;
    const p=pt.matrixTransform(svg.getScreenCTM().inverse());
    const ref=nearest(series[0].pts,p.x);
    xh.setAttribute('x1',ref[0]); xh.setAttribute('x2',ref[0]); xh.setAttribute('visibility','visible');
    dots.innerHTML=''; let rows='';
    series.forEach(s=>{const q=nearest(s.pts,ref[0]);
      const c=document.createElementNS(NS,'circle');c.setAttribute('cx',q[0]);c.setAttribute('cy',q[1]);
      c.setAttribute('r',4.5);c.setAttribute('fill',s.col);c.setAttribute('stroke','#fff');c.setAttribute('stroke-width',2);dots.appendChild(c);
      rows+=`<div class="r"><span><span class="sw" style="background:${s.col}"></span>${s.name}</span><b>${q[3]}</b></div>`;});
    tip.innerHTML=`<div class="muted">${xl}: <b>${ref[2]}</b></div>`+rows; tip.style.display='block';
    const box=root.getBoundingClientRect(); let left=e.clientX-box.left+14;
    if(left+tip.offsetWidth>box.width) left=e.clientX-box.left-tip.offsetWidth-14;
    tip.style.left=left+'px'; tip.style.top=(e.clientY-box.top+10)+'px';
  });
  hit.addEventListener('mouseleave',()=>{tip.style.display='none';xh.setAttribute('visibility','hidden');dots.innerHTML='';});
}
"""


def build_report(outdir, out_path):
    qc = os.path.join(outdir, "05_qc")
    os.makedirs(qc, exist_ok=True)

    # ── Locate inputs ──
    trinity = next((p for p in [os.path.join(outdir, "02_trinity.Trinity.fasta"),
                                os.path.join(outdir, "02_trinity", "Trinity.fasta")]
                    if os.path.isfile(p) and os.path.getsize(p) > 0), None)
    spades = os.path.join(outdir, "03_rnaspades", "transcripts.fasta")
    evg_all = os.path.join(outdir, "final_transcriptome.fasta")
    evg_main = os.path.join(outdir, "final_transcriptome.main_isoforms.fasta")
    combined = os.path.join(outdir, "04_evidentialgene", "combined_assemblies.fasta")

    inputs = [("Trinity", trinity, "busco_trinity"),
              ("rnaSPAdes", spades, "busco_rnaspades"),
              ("EvidentialGene (main isoforms)", evg_main, "busco_main_isoforms"),
              ("EvidentialGene (all isoforms)", evg_all, "busco_evigene_all")]

    stats = []
    for label, path, busco_dir in inputs:
        if path and os.path.isfile(path) and os.path.getsize(path) > 0:
            print(f"  reading {label}: {path}", file=sys.stderr)
            s = assembly_stats(label, path)
            if s:
                s["busco"] = read_busco(os.path.join(qc, busco_dir))
                s["colour"] = ASSEMBLY_COLOURS[label]
                stats.append(s)
    if not stats:
        sys.exit(f"ERROR: no assemblies found in {outdir}")

    fastp = []
    for jf in sorted(glob.glob(os.path.join(outdir, "01_fastp", "*", "*_fastp.json"))):
        r = read_fastp(jf)
        if r:
            fastp.append((os.path.basename(os.path.dirname(jf)), r))

    run_info = read_run_info(os.path.join(qc, "run_info.tsv"))
    by_label = {s["label"]: s for s in stats}
    evg = by_label.get("EvidentialGene (all isoforms)")
    evg_rows, n_input = (evigene_details(evg, combined) if evg else ([], None))

    # ── TSV export ──
    tsv = os.path.join(qc, "assembly_stats_detailed.tsv")
    cols = ["assembly", "transcripts", "genes", "transcripts_per_gene", "total_bp", "N50", "L50",
            "N90", "mean_len", "median_len", "min_len", "max_len", "GC_pct", "n_ge500", "n_ge1000",
            "BUSCO_C", "BUSCO_S", "BUSCO_D", "BUSCO_F", "BUSCO_M", "BUSCO_n", "file"]
    with open(tsv, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for s in stats:
            b = s["busco"] or {}
            fh.write("\t".join(str(x) for x in [
                s["label"], s["n"], s["genes"], f"{s['tx_per_gene']:.2f}", s["total"], s["n50"], s["l50"],
                s["n90"], f"{s['mean']:.1f}", s["median"], s["min"], s["max"], f"{s['gc']:.2f}",
                s["ge500"], s["ge1000"], b.get("C", ""), b.get("S", ""), b.get("D", ""),
                b.get("F", ""), b.get("M", ""), b.get("n", ""), s["path"]]) + "\n")

    # ── HTML ──
    info = dict(run_info)
    title = "De novo transcriptome assembly report"
    species = info.get("Species", "")
    parts = []
    parts.append(f"<h1>{esc(title)}</h1>")
    sub = []
    if species and species != "(none)":
        sub.append(f"<i>{esc(species.replace('_', ' '))}</i>")
    sub.append("Generated " + _dt.datetime.now().strftime("%Y-%m-%d %H:%M"))
    sub.append(esc(os.path.abspath(outdir)))
    parts.append(f'<div class="muted small">{" · ".join(sub)}</div>')
    parts.append('<nav><a href="#summary">Summary</a><a href="#reads">Reads</a>'
                 '<a href="#busco">BUSCO</a><a href="#lengths">Lengths</a>'
                 '<a href="#evigene">EvidentialGene</a><a href="#methods">Run details</a></nav>')

    # Headline tiles
    main = by_label.get("EvidentialGene (main isoforms)")
    tiles = []
    if main:
        tiles.append((fmt_int(main["n"]), "genes in the final set (main isoforms)"))
    if evg:
        tiles.append((fmt_int(evg["n"]), "transcripts in the final set (incl. alternative isoforms)"))
    if main and main["busco"]:
        tiles.append((f"{main['busco']['C']:.1f}%", f"BUSCO complete, main isoforms ({main['busco']['S']:.1f}% single, {main['busco']['D']:.1f}% duplicated)"))
    if main:
        tiles.append((fmt_int(main["n50"]) + " bp", "N50 of main isoforms"))
    if n_input and evg:
        tiles.append((f"{100*(1-evg['n']/n_input):.0f}%", f"redundancy removed by EvidentialGene ({fmt_int(n_input)} → {fmt_int(evg['n'])} transcripts)"))
    if tiles:
        parts.append('<div class="tiles">' + "".join(
            f'<div class="tile"><div class="v">{esc(v)}</div><div class="k">{esc(k)}</div></div>' for v, k in tiles) + "</div>")

    # ── Summary table ──
    parts.append('<h2 id="summary">Assembly statistics</h2>')
    rows_def = [
        ("Transcripts", lambda s: fmt_int(s["n"])),
        ("Genes / loci", lambda s: fmt_int(s["genes"])),
        ("Transcripts per gene", lambda s: fmt_f(s["tx_per_gene"], 2)),
        ("Total length", lambda s: fmt_bp(s["total"])),
        ("N50 (bp)", lambda s: fmt_int(s["n50"])),
        ("L50 (transcripts)", lambda s: fmt_int(s["l50"])),
        ("N90 (bp)", lambda s: fmt_int(s["n90"])),
        ("Mean length (bp)", lambda s: fmt_int(s["mean"])),
        ("Median length (bp)", lambda s: fmt_int(s["median"])),
        ("Shortest / longest (bp)", lambda s: f"{fmt_int(s['min'])} / {fmt_int(s['max'])}"),
        ("Transcripts ≥ 500 bp", lambda s: f"{fmt_int(s['ge500'])} ({100*s['ge500']/s['n']:.1f}%)"),
        ("Transcripts ≥ 1 kb", lambda s: f"{fmt_int(s['ge1000'])} ({100*s['ge1000']/s['n']:.1f}%)"),
        ("GC content", lambda s: f"{s['gc']:.2f}%"),
        ("BUSCO complete", lambda s: f"{s['busco']['C']:.1f}%" if s["busco"] else "–"),
        ("BUSCO single / duplicated", lambda s: f"{s['busco']['S']:.1f}% / {s['busco']['D']:.1f}%" if s["busco"] else "–"),
        ("BUSCO fragmented", lambda s: f"{s['busco']['F']:.1f}%" if s["busco"] else "–"),
        ("BUSCO missing", lambda s: f"{s['busco']['M']:.1f}%" if s["busco"] else "–"),
    ]
    head = "".join(f'<th><span class="sw" style="background:{s["colour"]}"></span>{esc(s["label"])}</th>' for s in stats)
    body = "".join("<tr><td>" + esc(name) + "</td>" + "".join(f"<td>{esc(fn(s))}</td>" for s in stats) + "</tr>"
                   for name, fn in rows_def)
    parts.append(f'<div class="scroll"><table class="stats"><thead><tr><th></th>{head}</tr></thead><tbody>{body}</tbody></table></div>')
    parts.append('<div class="note">'
                 '<b>Reading these numbers.</b> For transcriptomes, N50 rewards long transcripts and can be inflated by '
                 'chimeras or redundant isoforms, so compare it together with BUSCO and the number of genes rather than on its own. '
                 '"Genes" are Trinity gene groups (<code>…_g</code>), rnaSPAdes gene groups (<code>_g</code>) and EvidentialGene loci '
                 '(<code>…t1, t2…</code> share a locus). The table is also saved as '
                 f'<code>{esc(os.path.relpath(tsv, outdir))}</code>.</div>')

    # ── Reads ──
    parts.append('<h2 id="reads">Read trimming (fastp)</h2>')
    if fastp:
        hdr = ["Library", "Read pairs in", "Read pairs kept", "Kept", "Q30 before", "Q30 after",
               "GC after", "Mean length after", "Duplication", "Reads with adapters trimmed"]
        trs = []
        for rep, r in fastp:
            kept = 100 * r["reads_out"] / r["reads_in"] if r["reads_in"] else float("nan")
            trs.append([rep, fmt_int(r["reads_in"] / 2), fmt_int(r["reads_out"] / 2), f"{kept:.1f}%",
                        f"{r['q30_in']:.1f}%", f"{r['q30_out']:.1f}%", f"{r['gc_out']:.1f}%",
                        f"{r['mean_len_out']:.0f} bp", f"{r['dup']:.1f}%", fmt_int(r["adapter_reads"])])
        parts.append('<div class="scroll"><table class="stats"><thead><tr>' +
                     "".join(f"<th>{esc(h)}</th>" for h in hdr) + "</tr></thead><tbody>" +
                     "".join("<tr>" + "".join(f"<td>{esc(c)}</td>" for c in row) + "</tr>" for row in trs) +
                     "</tbody></table></div>")
        parts.append("<h3>What happened to the reads</h3>")
        keys = ["passed", "low_quality", "too_short", "low_complexity"]
        names = {"passed": "Kept", "low_quality": "Removed: low quality / N",
                 "too_short": "Removed: too short", "low_complexity": "Removed: low complexity"}
        cols_ = dict(zip(keys, ORDERED_COLOURS))
        rows = [(rep, {k: r[k] for k in keys}, {k: fmt_int(r[k]) + " reads" for k in keys}) for rep, r in fastp]
        rl = [f"{100*r['passed']/max(sum(r[k] for k in keys),1):.1f}% kept" for _, r in fastp]
        parts.append(legend_html([(names[k], cols_[k]) for k in keys]))
        parts.append(stacked_hbar(rows, keys, names, cols_, right_labels=rl, right_w=130))
        parts.append(data_table(["Library"] + [names[k] for k in keys],
                                [[rep] + [fmt_int(r[k]) for k in keys] for rep, r in fastp]))
        parts.append('<p class="muted small">Full fastp report per library: '
                     + ", ".join(f'<code>01_fastp/{esc(rep)}/{esc(rep)}_fastp.html</code>' for rep, _ in fastp) + "</p>")
    else:
        parts.append('<p class="muted">No fastp reports found.</p>')

    # ── BUSCO ──
    parts.append('<h2 id="busco">Completeness (BUSCO)</h2>')
    with_busco = [s for s in stats if s["busco"]]
    if with_busco:
        lineage = next((s["busco"]["lineage"] for s in with_busco if s["busco"].get("lineage")), "") \
            or info.get("BUSCO lineage", "")
        nmark = with_busco[0]["busco"]["n"]
        parts.append(f'<p class="muted small">Lineage <code>{esc(lineage)}</code>, {fmt_int(nmark)} single-copy orthologs searched. '
                     'Bars show the share of BUSCO genes in each category.</p>')
        keys = ["S", "D", "F", "M"]
        rows = [(s["label"], {k: s["busco"][k] for k in keys},
                 {k: (fmt_int(s["busco"].get("n" + k)) + " BUSCOs") if s["busco"].get("n" + k) is not None else None for k in keys})
                for s in with_busco]
        rl = [f'{s["busco"]["C"]:.1f}% complete' for s in with_busco]
        sl = [s["busco"]["line"] for s in with_busco]
        parts.append(legend_html([(BUSCO_NAMES[k], BUSCO_COLOURS[k]) for k in keys]))
        parts.append(stacked_hbar(rows, keys, BUSCO_NAMES, BUSCO_COLOURS, right_labels=rl, right_w=150,
                                  sub_labels=sl))
        parts.append(data_table(["Assembly", "Complete %", "Single %", "Duplicated %", "Fragmented %", "Missing %", "n"],
                                [[s["label"], s["busco"]["C"], s["busco"]["S"], s["busco"]["D"], s["busco"]["F"],
                                  s["busco"]["M"], s["busco"]["n"]] for s in with_busco]))
        parts.append('<div class="note"><b>Reading BUSCO.</b> Raw Trinity and rnaSPAdes assemblies keep several isoforms '
                     'per gene, so a high "duplicated" share is expected there and is not by itself a problem. '
                     'The main-isoform set (one transcript per gene) is the fairest completeness estimate: '
                     'ideally high "complete", low "duplicated", and "complete" close to the raw assemblies, '
                     'meaning EvidentialGene removed redundancy without losing genes.</div>')
    else:
        parts.append('<p class="muted">BUSCO was not run (<code>--lineage skip</code>) or no BUSCO summaries were found in '
                     '<code>05_qc/</code>.</p>')

    # ── Lengths ──
    parts.append('<h2 id="lengths">Transcript lengths</h2>')
    maxlen = max(s["max"] for s in stats)
    minlen = max(min(s["min"] for s in stats), 50)
    edges = log_bins(minlen, maxlen * 1.0001, per_decade=14)
    len_series = [(s["label"], s["colour"], freq_polygon(s["lengths"], edges)) for s in stats]
    xt = [t for t in [100, 200, 300, 500, 1000, 2000, 3000, 5000, 10000, 20000, 50000] if minlen <= t <= maxlen * 1.2]
    ymax = max(y for _, _, pts in len_series for _, y in pts)
    step = 1 if ymax <= 8 else 2 if ymax <= 16 else 5
    yt = [i * step for i in range(0, int(ymax / step) + 2)]
    parts.append("<h3>Length distribution</h3>")
    parts.append('<p class="muted small">Share of each assembly\'s transcripts per length bin (log scale). '
                 'Hover to compare assemblies at one length.</p>')
    parts.append(legend_html([(s["label"], s["colour"]) for s in stats]))
    parts.append(line_chart("lenDist", len_series, "Transcript length (bp)", "% of transcripts", xlog=True,
                            x_ticks=xt, y_ticks=yt, x_fmt=lambda v: f"{v:,.0f}", y_fmt=lambda v: f"{v:.1f}%",
                            y_max=yt[-1], x_min=minlen, x_max=maxlen))
    parts.append(data_table(["Bin centre (bp)"] + [s["label"] for s in stats],
                            [[f"{len_series[0][2][i][0]:,.0f}"] + [f"{ser[2][i][1]:.2f}%" for ser in len_series]
                             for i in range(len(edges) - 1)]))

    parts.append("<h3>Nx curve</h3>")
    parts.append('<p class="muted small">For each x, the length L such that transcripts of length ≥ L contain x% '
                 'of the assembled bases (N50 at x = 50). Higher curves mean more of the assembly is in long transcripts.</p>')
    nx_series = [(s["label"], s["colour"], [(x, max(v, 1)) for x, v in enumerate(s["nx"])]) for s in stats]
    ylo = max(min(min(v for _, v in pts) for _, _, pts in nx_series), 50)
    yticks = [t for t in [100, 200, 300, 500, 1000, 2000, 3000, 5000, 10000, 20000, 50000] if ylo * 0.8 <= t <= maxlen * 1.3]
    parts.append(legend_html([(s["label"], s["colour"]) for s in stats]))
    parts.append(line_chart("nxCurve", nx_series, "x (% of assembled bases)", "Nx (bp)", ylog=True,
                            x_ticks=list(range(0, 101, 10)), y_ticks=yticks, x_fmt=lambda v: f"N{v:.0f}",
                            y_fmt=lambda v: f"{v:,.0f}", y_min=ylo * 0.8, y_max=maxlen * 1.3, x_min=0, x_max=100))
    parts.append(data_table(["x"] + [s["label"] for s in stats],
                            [[f"N{x}"] + [fmt_int(s["nx"][x]) for s in stats] for x in range(0, 101, 5)]))

    # ── EvidentialGene ──
    parts.append('<h2 id="evigene">EvidentialGene merge</h2>')
    if evg_rows:
        n_main = sum(1 for r in evg_rows if r["main"])
        n_alt = len(evg_rows) - n_main
        t = [(fmt_int(n_input) if n_input else "–", "transcripts entered (Trinity + rnaSPAdes)"),
             (fmt_int(len(evg_rows)), "kept (okay set)"),
             (fmt_int(n_main), "genes (main isoforms, …t1)"),
             (fmt_int(n_alt), "alternative isoforms kept")]
        parts.append('<div class="tiles">' + "".join(
            f'<div class="tile"><div class="v">{esc(v)}</div><div class="k">{esc(k)}</div></div>' for v, k in t) + "</div>")

        # Source assembler
        parts.append("<h3>Which assembler each kept transcript came from</h3>")
        src_keys = ["Trinity", "rnaSPAdes", "other"]
        src_cols = {"Trinity": ASSEMBLY_COLOURS["Trinity"], "rnaSPAdes": ASSEMBLY_COLOURS["rnaSPAdes"], "other": "#9c9c9c"}
        src_names = {k: k for k in src_keys}
        groups = [("Main isoforms", [r for r in evg_rows if r["main"]]),
                  ("Alternative isoforms", [r for r in evg_rows if not r["main"]]),
                  ("All kept", evg_rows)]
        rows, rl, tab = [], [], []
        for name, rs in groups:
            if not rs:
                continue
            c = {k: sum(1 for r in rs if r["src"] == k) for k in src_keys}
            rows.append((name, c, {k: fmt_int(c[k]) + " transcripts" for k in src_keys}))
            rl.append(f"{fmt_int(len(rs))} transcripts")
            tab.append([name] + [fmt_int(c[k]) for k in src_keys])
        used = [k for k in src_keys if any(r[1][k] for r in rows)]
        parts.append(legend_html([(k, src_cols[k]) for k in used]))
        parts.append(stacked_hbar(rows, used, src_names, src_cols, right_labels=rl, right_w=150))
        parts.append(data_table(["Set"] + src_keys, tab))
        parts.append('<p class="muted small">Both assemblers contributing is the point of the merge: each recovers '
                     'transcripts the other misses. The original ID of every final transcript is kept in its '
                     '<code>oid=</code> header field.</p>')

        # ORF completeness
        comp_keys = ["complete", "partial5", "partial3", "partial"]
        comp_names = {"complete": "Complete ORF", "partial5": "5′ partial (no start codon)",
                      "partial3": "3′ partial (no stop codon)", "partial": "Partial at both ends"}
        comp_cols = dict(zip(comp_keys, ORDERED_COLOURS))
        rows, rl, tab = [], [], []
        for name, rs in groups:
            if not rs:
                continue
            c = {k: sum(1 for r in rs if r["compl"] == k) for k in comp_keys}
            if sum(c.values()) == 0:
                continue
            rows.append((name, c, {k: fmt_int(c[k]) for k in comp_keys}))
            rl.append(f"{100*c['complete']/max(sum(c.values()),1):.1f}% complete")
            tab.append([name] + [fmt_int(c[k]) for k in comp_keys])
        if rows:
            parts.append("<h3>Coding region (ORF) completeness</h3>")
            parts.append(legend_html([(comp_names[k], comp_cols[k]) for k in comp_keys]))
            parts.append(stacked_hbar(rows, comp_keys, comp_names, comp_cols, right_labels=rl, right_w=150))
            parts.append(data_table(["Set"] + [comp_names[k] for k in comp_keys], tab))

        # Protein lengths
        aa_main = [r["aa"] for r in evg_rows if r["main"] and r["aa"]]
        aa_alt = [r["aa"] for r in evg_rows if not r["main"] and r["aa"]]
        if aa_main:
            parts.append("<h3>Predicted protein lengths</h3>")
            hi = max(aa_main + aa_alt)
            lo = max(min(aa_main + aa_alt), 10)
            e = log_bins(lo, hi * 1.0001, per_decade=14)
            ser = [("Main isoforms", ASSEMBLY_COLOURS["EvidentialGene (main isoforms)"], freq_polygon(aa_main, e))]
            if aa_alt:
                ser.append(("Alternative isoforms", ASSEMBLY_COLOURS["EvidentialGene (all isoforms)"], freq_polygon(aa_alt, e)))
            ym = max(y for _, _, pts in ser for _, y in pts)
            stp = 1 if ym <= 8 else 2 if ym <= 16 else 5
            ytk = [i * stp for i in range(0, int(ym / stp) + 2)]
            xtk = [t for t in [30, 50, 100, 200, 300, 500, 1000, 2000, 5000] if lo <= t <= hi * 1.2]
            parts.append(f'<p class="muted small">Median {fmt_int(statistics.median(aa_main))} aa for main isoforms'
                         + (f", {fmt_int(statistics.median(aa_alt))} aa for alternative isoforms" if aa_alt else "") + ".</p>")
            parts.append(legend_html([(n, c) for n, c, _ in ser]))
            parts.append(line_chart("aaLen", ser, "Protein length (aa)", "% of transcripts", xlog=True,
                                    x_ticks=xtk, y_ticks=ytk, x_fmt=lambda v: f"{v:,.0f}",
                                    y_fmt=lambda v: f"{v:.1f}%", y_max=ytk[-1], x_min=lo, x_max=hi))
            parts.append(data_table(["Bin centre (aa)"] + [n for n, _, _ in ser],
                                    [[f"{ser[0][2][i][0]:,.0f}"] + [f"{s_[2][i][1]:.2f}%" for s_ in ser]
                                     for i in range(len(e) - 1)]))
    else:
        parts.append('<p class="muted">EvidentialGene output not found.</p>')

    # ── Methods / run details ──
    parts.append('<h2 id="methods">Run details</h2>')
    if run_info:
        parts.append('<table class="stats"><tbody>' + "".join(
            f"<tr><td>{esc(k)}</td><td style='text-align:left;white-space:normal'>{esc(v)}</td></tr>" for k, v in run_info)
            + "</tbody></table>")
    files = [("Final transcriptome (all isoforms)", "final_transcriptome.fasta"),
             ("Main isoforms (one per gene)", "final_transcriptome.main_isoforms.fasta"),
             ("Proteins", "final_proteins.faa"), ("Coding sequences", "final_cds.fasta"),
             ("Statistics table", os.path.relpath(tsv, outdir)), ("Pipeline log", "pipeline.log")]
    parts.append("<h3>Files</h3><ul class='small'>" + "".join(
        f"<li>{esc(a)}: <code>{esc(b)}</code></li>" for a, b in files if os.path.exists(os.path.join(outdir, b))) + "</ul>")

    doc = (f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
           f"<meta name='viewport' content='width=device-width,initial-scale=1'>"
           f"<title>{esc(title)}</title><style>{CSS}</style><script>{JS}</script></head>"
           f"<body><main>{''.join(parts)}</main></body></html>")
    with open(out_path, "w") as fh:
        fh.write(doc)
    return out_path, tsv


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outdir", help="pipeline output directory")
    ap.add_argument("--out", help="HTML file to write [OUTDIR/assembly_report.html]")
    a = ap.parse_args()
    out = a.out or os.path.join(a.outdir, "assembly_report.html")
    html_path, tsv = build_report(a.outdir, out)
    print(f"Report: {html_path}")
    print(f"Table:  {tsv}")


if __name__ == "__main__":
    main()
