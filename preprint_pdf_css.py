"""Canonical Academic Preprint PDF CSS & Typography Helpers.

Single consolidated print stylesheet for Headless Chrome PDF rendering:
- Non-breaking mathematical intervals, p-values, and identifiers (white-space: nowrap)
- Unbroken inline code tokens (hyphens: none)
- Right-aligned numeric table columns with tabular numerals
- Keep-together subgroup tables, table titles/notes, and glued figure+caption blocks
"""

from __future__ import annotations

UNICODE_MINUS = "\u2212"
EN_DASH = "\u2013"

ACADEMIC_PRINT_CSS = """
@page {
  size: letter;
  margin: 0.70in 0.66in 0.72in 0.66in;
  @top-left {
    content: "Bailey — Comparative PARP Inhibitor Pan-Tumor Pharmacovigilance";
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 7.5pt;
    color: #64748b;
  }
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8.5pt;
    color: #555;
  }
}
@page :first {
  @top-left {
    content: none;
  }
}
body {
  font-family: Georgia, "Times New Roman", serif;
  font-size: 9.45pt;
  line-height: 1.43;
  color: #1a1a1a;
  text-align: left;
}
h1, h2, h3, h4 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  break-after: avoid;
  page-break-after: avoid;
}
h1 {
  font-size: 14.2pt;
  line-height: 1.24;
  color: #111827;
  margin-top: 0;
  margin-bottom: 10px;
  border-bottom: 1.5px solid #1e3a8a;
  padding-bottom: 8px;
}
h2 {
  font-size: 11.3pt;
  color: #1e3a8a;
  margin-top: 15px;
  margin-bottom: 5px;
  border-bottom: 0.6px solid #cbd5e1;
  padding-bottom: 2px;
}
h3 {
  font-size: 10.0pt;
  color: #111827;
  margin-top: 11px;
  margin-bottom: 4px;
}
p {
  orphans: 3;
  widows: 3;
  margin: 4.5px 0 6.5px 0;
}
a {
  color: #1e3a8a;
  text-decoration: none;
}
blockquote {
  margin: 8px 0 10px 0;
  padding: 6px 10px;
  background: #f8fafc;
  border-left: 3px solid #1e3a8a;
  font-size: 8.7pt;
  color: #334155;
}
p.leadin {
  break-after: avoid;
  page-break-after: avoid;
  break-inside: avoid;
  page-break-inside: avoid;
}
p.table-title {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 8.55pt;
  line-height: 1.32;
  color: #0f172a;
  margin: 10px 0 3px 0;
  break-after: avoid;
  page-break-after: avoid;
  break-inside: avoid;
  page-break-inside: avoid;
}
p.table-note {
  font-size: 7.9pt;
  line-height: 1.33;
  color: #374151;
  margin: 2px 0 9px 0;
  break-before: avoid;
  page-break-before: avoid;
}
code, pre {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 0.85em;
  padding: 0 1pt;
  background: #f8fafc;
  border-radius: 2px;
  hyphens: none;
  -webkit-hyphens: none;
  word-break: break-word;
}
.nowrap {
  white-space: nowrap;
}
table {
  width: 100%;
  border-collapse: collapse;
  font-size: 7.35pt;
  line-height: 1.26;
  margin: 3px 0 5px 0;
  page-break-inside: auto;
}
table.compact-table {
  break-inside: avoid;
  page-break-inside: avoid;
}
thead {
  display: table-header-group;
}
tbody.tbl-group {
  break-inside: avoid;
  page-break-inside: avoid;
}
tr {
  break-inside: avoid;
  page-break-inside: avoid;
}
th, td {
  border: 0.75px solid #cbd5e1;
  padding: 2.7px 3.8px;
  vertical-align: top;
}
th {
  background: #eff6ff;
  color: #1e3a8a;
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-weight: 600;
  text-align: left;
}
th[style*="text-align: right"], td[style*="text-align: right"] {
  text-align: right;
  font-variant-numeric: tabular-nums;
}
td.tbl-subbanner {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 7.5pt;
  padding: 3.4px 5px;
  break-after: avoid;
  page-break-after: avoid;
}
tr.tbl-subbanner-row {
  break-after: avoid;
  page-break-after: avoid;
}
figure.fig-wrap {
  margin: 8px 0 10px 0;
  padding: 0;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.fig-wrap img {
  max-width: 100%;
  max-height: 7.95in;
  object-fit: contain;
  display: block;
  margin: 0 auto 4px auto;
}
img {
  max-width: 100%;
  max-height: 7.95in;
  object-fit: contain;
  display: block;
  margin: 8px auto 4px auto;
  break-inside: avoid;
  page-break-inside: avoid;
}
p.caption {
  font-size: 8.1pt;
  line-height: 1.33;
  color: #374151;
  margin-top: 2px;
  margin-bottom: 6px;
  break-before: avoid;
  page-break-before: avoid;
}
ol.references {
  font-size: 7.85pt;
  line-height: 1.30;
  padding-left: 20px;
  margin-top: 5px;
}
ol.references li {
  margin-bottom: 2.0px;
  break-inside: avoid;
  page-break-inside: avoid;
}
sup, sub {
  font-size: 0.72em;
  line-height: 0;
}
"""


def fmt_minus(val: float, digits: int = 2) -> str:
    s = f"{val:.{digits}f}"
    return s.replace("-", UNICODE_MINUS)


def nowrap_ci(lo: float, hi: float, digits: int = 2) -> str:
    return f'<span style="white-space:nowrap;">({fmt_minus(lo, digits)}{EN_DASH}{fmt_minus(hi, digits)})</span>'


def nowrap_sci(mantissa: float, exponent: int, digits: int = 2) -> str:
    exp_str = str(exponent).replace("-", UNICODE_MINUS)
    return f'<span style="white-space:nowrap;">{fmt_minus(mantissa, digits)} &times; 10<sup>{exp_str}</sup></span>'
