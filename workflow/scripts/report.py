"""One self-contained HTML page with every module's plots and tables.

Plots: the Vega-Lite spec is lifted out of each Altair HTML file and drawn again here.
Tables: each TSV becomes a sortable table (click a header); tables over MAX_ROWS rows are
listed by path only. The vega/vega-lite/vega-embed JS is inlined, so the page opens offline.
"""
import datetime
import html
import json
import os
import re
import sys

import polars as pl
import vl_convert as vlc

sys.stderr = open(snakemake.log[0], "w")

MAX_ROWS = 5000
ID_COLS = ("sample", "contig", "population")
sections = snakemake.params.sections


def spec_of(path):
    """The `var spec = {...}` object of an Altair-saved HTML file."""
    text = open(path).read()
    i = text.index("var spec = ") + len("var spec = ")
    return json.JSONDecoder().raw_decode(text, i)[0]


def script_json(obj):
    # "</" would close the <script> element early
    return json.dumps(obj, separators=(",", ":")).replace("</", "<\\/")


def slug(*parts):
    return re.sub(r"[^A-Za-z0-9]+", "-", "-".join(parts)).strip("-").lower()


def cell(v):
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.4g}"
    return str(v)


def table_html(df):
    num = [df[c].dtype.is_numeric() for c in df.columns]
    head = "".join(
        f'<th data-num="{int(n)}">{html.escape(c)}</th>' for c, n in zip(df.columns, num)
    )
    rows = []
    for row in df.iter_rows():
        tds = []
        for v, n in zip(row, num):
            sort = f' data-v="{v}"' if n and v is not None else ""
            tds.append(f"<td{sort}>{html.escape(cell(v))}</td>")
        rows.append("<tr>" + "".join(tds) + "</tr>")
    return f'<table><thead><tr>{head}</tr></thead><tbody>{"".join(rows)}</tbody></table>'


specs = {}  # div id -> spec
nav, body = [], []
vl_versions = set()
for name, files in sections.items():
    sid = slug(name)
    plots = [f for f in files if f.endswith(".html")]
    tables = [f for f in files if f.endswith(".tsv")]
    nav.append(f'<li><a href="#{sid}">{html.escape(name)}</a><ul>')
    body.append(f'<section id="{sid}"><h2>{html.escape(name)}</h2>')

    for f in plots:
        pid = slug(name, "plot", os.path.basename(f))
        title = os.path.splitext(os.path.basename(f))[0].replace("_", " ")
        spec = spec_of(f)
        vl_versions.add(re.search(r"/v(\d+\.\d+)", spec["$schema"]).group(1))
        specs[pid] = spec
        nav.append(f'<li><a href="#{pid}">{html.escape(title)}</a></li>')
        body.append(
            f'<div class="card" id="{pid}"><h3>{html.escape(title)}</h3>'
            f'<div class="path">{html.escape(f)}</div><div class="plot" id="{pid}-vis"></div></div>'
        )

    if tables:
        nav.append('<li class="sub">tables</li>')
    for f in tables:
        tid = slug(name, "table", os.path.basename(f))
        header = pl.read_csv(f, separator="\t", n_rows=0).columns
        ids = {c: pl.String for c in ID_COLS if c in header}  # e.g. sample "6E1" is not 6e1
        n_rows = pl.scan_csv(f, separator="\t").select(pl.len()).collect().item()
        shape = f"{n_rows:,} rows × {len(header)} columns"
        nav.append(f'<li><a href="#{tid}">{html.escape(os.path.basename(f))}</a></li>')
        if n_rows > MAX_ROWS:
            inner = f'<p class="note">Too large to show here (over {MAX_ROWS:,} rows): open the file.</p>'
        else:
            df = pl.read_csv(f, separator="\t", infer_schema_length=None, schema_overrides=ids)
            inner = f'<div class="scroll">{table_html(df)}</div>'
        body.append(
            f'<details class="card" id="{tid}"><summary><b>{html.escape(os.path.basename(f))}</b>'
            f' <span class="path">{html.escape(f)} · {shape}</span></summary>{inner}</details>'
        )

    nav.append("</ul></li>")
    body.append("</section>")

if len(vl_versions) > 1:
    raise SystemExit(f"plots were saved with different Vega-Lite versions: {sorted(vl_versions)}")
vl_version = "v" + (vl_versions.pop() if vl_versions else "6.4").replace(".", "_")
bundle = vlc.javascript_bundle(vl_version=vl_version)

generated = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
page = f"""<!DOCTYPE html>
<html>
<head>
<meta charset="UTF-8">
<title>vcf-analyses report</title>
<style>
  body {{ margin: 0; font: 14px/1.4 system-ui, sans-serif; color: #222; }}
  nav {{ position: fixed; top: 0; bottom: 0; left: 0; width: 230px; overflow-y: auto;
        padding: 16px; box-sizing: border-box; background: #f6f6f6; border-right: 1px solid #ddd; }}
  nav ul {{ list-style: none; padding-left: 0; margin: 0; }}
  nav ul ul {{ padding-left: 12px; margin: 2px 0 10px; font-size: 13px; }}
  nav li.sub {{ color: #888; margin-top: 4px; }}
  nav a {{ color: #1a5fb4; text-decoration: none; }}
  nav a:hover {{ text-decoration: underline; }}
  main {{ margin-left: 230px; padding: 16px 28px; }}
  h1 {{ margin: 0 0 4px; font-size: 22px; }}
  h2 {{ border-bottom: 2px solid #ddd; padding-bottom: 4px; margin-top: 36px; }}
  h3 {{ margin: 0; font-size: 16px; }}
  .card {{ margin: 14px 0; padding: 12px; border: 1px solid #e2e2e2; border-radius: 6px; }}
  .path, .note {{ color: #777; font-size: 12px; }}
  .plot {{ overflow-x: auto; margin-top: 8px; min-height: 60px; }}
  summary {{ cursor: pointer; }}
  .scroll {{ overflow: auto; max-height: 600px; margin-top: 8px; }}
  table {{ border-collapse: collapse; font-size: 12px; font-variant-numeric: tabular-nums; }}
  th, td {{ padding: 3px 8px; border-bottom: 1px solid #eee; white-space: nowrap; }}
  td[data-v] {{ text-align: right; }}
  th {{ position: sticky; top: 0; background: #fafafa; cursor: pointer; text-align: left;
       border-bottom: 1px solid #ccc; }}
  th.asc::after {{ content: " ▲"; }} th.desc::after {{ content: " ▼"; }}
</style>
<script type="text/javascript">
{bundle}
</script>
</head>
<body>
<nav><b>vcf-analyses report</b><ul>{"".join(nav)}</ul></nav>
<main>
<h1>vcf-analyses report</h1>
<div class="path">Generated {generated} in {html.escape(os.getcwd())}</div>
{"".join(body)}
</main>
<script type="text/javascript">
const specs = {script_json(specs)};
// draw each plot when it first nears the viewport: large plots don't all render at load
const seen = new IntersectionObserver(entries => {{
  for (const e of entries) {{
    if (!e.isIntersecting) continue;
    seen.unobserve(e.target);
    vegaEmbed("#" + e.target.id, specs[e.target.dataset.spec], {{mode: "vega-lite"}}).catch(console.error);
  }}
}}, {{rootMargin: "800px"}});
for (const id of Object.keys(specs)) {{
  const el = document.getElementById(id + "-vis");
  el.dataset.spec = id;
  seen.observe(el);
}}
// click a header to sort; numeric columns sort by value, empty cells last
document.querySelectorAll("th").forEach(th => th.addEventListener("click", () => {{
  const table = th.closest("table"), tbody = table.tBodies[0];
  const i = [...th.parentNode.children].indexOf(th), num = th.dataset.num === "1";
  const dir = th.classList.contains("asc") ? -1 : 1;
  table.querySelectorAll("th").forEach(h => h.classList.remove("asc", "desc"));
  th.classList.add(dir === 1 ? "asc" : "desc");
  const key = tr => {{ const td = tr.children[i]; return num ? td.dataset.v : td.textContent; }};
  const rows = [...tbody.rows].sort((a, b) => {{
    const x = key(a), y = key(b);
    if (x === undefined || x === "") return 1;
    if (y === undefined || y === "") return -1;
    return dir * (num ? x - y : x.localeCompare(y, undefined, {{numeric: true}}));
  }});
  tbody.append(...rows);
}}));
</script>
</body>
</html>
"""

with open(snakemake.output[0], "w") as fh:
    fh.write(page)
