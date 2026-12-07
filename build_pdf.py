#!/usr/bin/env python3
"""Compile Academic Preprint Markdown to Typeset PDF via Headless Chrome + Verify Pages.

Features:
- Single canonical stylesheet imported from preprint_pdf_css.py (zero duplicate CSS rules).
- Portable Chrome binary detection (zero hardcoded user paths).
- Defensive regression assertion rejecting malformed Markdown italics (<em> starting with punctuation).
- Subgroup keep-together: wraps each table subgroup (sub-banner + member rows) in `<tbody class="tbl-group">`
  with `break-inside: avoid` so multi-section tables never split mid-subgroup across pages.
- Table titles above tables (`<p class="table-title">` with `break-after: avoid`) and footnotes below
  (`<p class="table-note">`), plus `<figure class="fig-wrap">` gluing every figure to its caption.
- Scopes compact `ol.references { font-size: 7.85pt; }` strictly to Section 6 References.
- Applies text-node-safe `.nowrap` spans (`white-space: nowrap`) to CIs, scientific exponents,
  p/N/n/k equations, ARD/+ms units, trial acronyms, ISO dates, PMIDs, and bracketed bounds.
- Upgrades prose typography (`q_BH`, `Q_between`, `sum_g`, `N_g`, `<=`, `>=`) and prevents code
  hyphenation (`hyphens: none`).
- Renders every compiled PDF page to `proof_pages/page_XX.png` (gitignored) and runs a PyMuPDF
  ink-coverage audit verifying zero non-final pages fall below 55% vertical fill.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from html.parser import HTMLParser
from pathlib import Path

import markdown
import pymupdf

from preprint_pdf_css import ACADEMIC_PRINT_CSS

ROOT = Path(__file__).resolve().parent
MD_PATH = ROOT / "PARP_Inhibitors_Pan_Tumor_Pharmacovigilance_Preprint.md"
PDF_PATH = ROOT / "PARP_Inhibitors_Pan_Tumor_Pharmacovigilance_Preprint.pdf"
PROOF_DIR = ROOT / "proof_pages"

NOWRAP_PATTERNS = re.compile(
    r"("
    r"\b\d{4}-\d{2}-\d{2}\b"
    r"|\[\d[\d,]*[\u2013-]\d[\d,]*\]"
    r"|\[LB[\u2013-]UB\]"
    r"|\b(?:PAOLA-1|TALAPRO-2|TALAPRO-3|SOLO-1|SOLO-2|ARIEL3|TRITON3|ATHENA-MONO|MATE2-K|MATE1/2-K)\b"
    r"|\bARD\s+[+\u2212-]\d+(?:\.\d+)?\s*pp\b"
    r"|[+\u2212-]\d+(?:\.\d+)?\s*ms\b"
    r"|\b[pNnk]\s*(?:[=<>]|[\u2264\u2265])\s*\d[\d,]*(?:\.\d+)?(?:\s*\u00d7\s*10[\u207b\u2212-]?[\u2070-\u2079\u00b9\u00b2\u00b3]+)?"
    r"|\d+(?:\.\d+)?\s+\(\d+(?:\.\d+)?[\u2013-]\d+(?:\.\d+)?\)[*\u2020]?"
    r"|\(\d+(?:\.\d+)?[\u2013-]\d+(?:\.\d+)?\)[*\u2020]?"
    r"|(?:[=<>]|[\u2264\u2265])\s*\d+(?:\.\d+)?\s*\u00d7\s*10[\u207b\u2212-]?[\u2070-\u2079\u00b9\u00b2\u00b3]+"
    r"|\d+(?:\.\d+)?\s*\u00d7\s*10[\u207b\u2212-]?[\u2070-\u2079\u00b9\u00b2\u00b3]+"
    r"|PMID:\d{7,9}"
    r"|(?:[\u2264\u2265<>=]=?\s*)\d+(?:\.\d+)?%?"
    r"|\b\d+(?:\.\d+)?[\u2013-]\d+(?:\.\d+)?%?"
    r")"
)


def find_chrome_binary() -> str:
    env_bin = os.environ.get("CHROME_BIN", "").strip()
    if env_bin and Path(env_bin).exists():
        return env_bin
    candidates = [
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        "/Applications/Chromium.app/Contents/MacOS/Chromium",
        shutil.which("google-chrome") or "",
        shutil.which("chromium") or "",
        shutil.which("chromium-browser") or "",
    ]
    for c in candidates:
        if c and Path(c).exists():
            return c
    raise RuntimeError("Could not locate Google Chrome / Chromium binary for PDF compilation.")


def assert_no_broken_italics(html_str: str) -> None:
    """Reject accidental paired-asterisk Markdown italics (e.g. `1.84*) ... (1.44*`)."""
    bad = re.findall(r"<em>(\s*[),.;:\]\*][^<]{0,50})", html_str)
    if bad:
        raise RuntimeError(
            f"Malformed Markdown <em> tag detected (likely unescaped paired asterisks): {bad[:3]!r}"
        )


def wrap_text_nodes_nowrap(html_str: str) -> str:
    """Wrap numeric CIs, exponents, p/N/n equations, trial acronyms, ISO dates, and PMIDs ONLY in safe text nodes."""
    out: list[str] = []
    skip_stack: list[str] = []
    skip_tags = {"pre", "style", "script", "title", "a", "code"}

    class SafeNoWrapParser(HTMLParser):
        def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
            if tag.lower() in skip_tags:
                skip_stack.append(tag.lower())
            attr_s = "".join(f' {k}="{v}"' if v is not None else f" {k}" for k, v in attrs)
            out.append(f"<{tag}{attr_s}>")

        def handle_startendtag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
            attr_s = "".join(f' {k}="{v}"' if v is not None else f" {k}" for k, v in attrs)
            out.append(f"<{tag}{attr_s}/>")

        def handle_endtag(self, tag: str) -> None:
            if skip_stack and skip_stack[-1] == tag.lower():
                skip_stack.pop()
            out.append(f"</{tag}>")

        def handle_data(self, data: str) -> None:
            if skip_stack:
                out.append(data)
            else:
                out.append(NOWRAP_PATTERNS.sub(r'<span class="nowrap">\1</span>', data))

        def handle_entityref(self, name: str) -> None:
            out.append(f"&{name};")

        def handle_charref(self, name: str) -> None:
            out.append(f"&#{name};")

    parser = SafeNoWrapParser(convert_charrefs=False)
    parser.feed(html_str)
    parser.close()
    res = "".join(out)

    # Glue italicized statistical variables (p, q_BH, k, N, n, Q) to following nowrap comparison spans
    res = re.sub(
        r"((?:<em>|<i>)[pqkNnQ](?:</em>|</i>)(?:<sub>[^<]+</sub>)?)\s*(<span class=\"nowrap\">(?:[=<>]|&lt;|&gt;|\u2264|\u2265)[^<]+</span>)",
        r'<span class="nowrap">\1 \2</span>',
        res,
    )
    res = re.sub(
        r"(<strong>\d+(?:\.\d+)?</strong>)\s*(<span class=\"nowrap\">\([^<]+\)[*\u2020]?</span>)",
        r'<span class="nowrap">\1 \2</span>',
        res,
    )
    return res


def upgrade_prose_typography(html_str: str) -> str:
    """Replace prose ASCII <=, >=, q_BH, Q_between, sum_g, N_g outside code/pre/style/script tags."""
    out: list[str] = []
    skip_stack: list[str] = []
    skip_tags = {"pre", "code", "style", "script", "title", "a"}

    class TypoParser(HTMLParser):
        def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
            if tag.lower() in skip_tags:
                skip_stack.append(tag.lower())
            attr_s = "".join(f' {k}="{v}"' if v is not None else f" {k}" for k, v in attrs)
            out.append(f"<{tag}{attr_s}>")

        def handle_startendtag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
            attr_s = "".join(f' {k}="{v}"' if v is not None else f" {k}" for k, v in attrs)
            out.append(f"<{tag}{attr_s}/>")

        def handle_endtag(self, tag: str) -> None:
            if skip_stack and skip_stack[-1] == tag.lower():
                skip_stack.pop()
            out.append(f"</{tag}>")

        def handle_data(self, data: str) -> None:
            if skip_stack:
                out.append(data)
            else:
                s = data.replace("<=", "\u2264").replace(">=", "\u2265")
                s = re.sub(r"\bq_BH\b", "<i>q</i><sub>BH</sub>", s)
                s = re.sub(r"\bQ_between\b", "<i>Q</i><sub>between</sub>", s)
                s = re.sub(r"\bsum_g\b", "\u2211<sub><i>g</i></sub>", s)
                s = re.sub(r"\bN_g\b", "<i>N</i><sub><i>g</i></sub>", s)
                out.append(s)

        def handle_entityref(self, name: str) -> None:
            out.append(f"&{name};")

        def handle_charref(self, name: str) -> None:
            out.append(f"&#{name};")

    parser = TypoParser(convert_charrefs=False)
    parser.feed(html_str)
    parser.close()
    return "".join(out)


def tag_leadin_paragraphs(html_str: str) -> str:
    return re.sub(
        r"<p>((?:(?!</p>).)*?:\s*)</p>(\s*(?:<p class=\"table-title\">|<(?:ul|ol|table)\b))",
        r'<p class="leadin">\1</p>\2',
        html_str,
        flags=re.S,
    )


def merge_table_subbanners(html_str: str) -> str:
    row_re = re.compile(r"<tr>\s*(<td[^>]*><strong>.*?</strong></td>)((?:\s*<td[^>]*>\s*</td>)+)\s*</tr>", re.S)

    def _repl_row(m: re.Match[str]) -> str:
        first_td = m.group(1)
        empties = re.findall(r"<td[^>]*>\s*</td>", m.group(2))
        colspan = 1 + len(empties)
        inner = re.sub(r"^<td[^>]*>(.*)</td>$", r"\1", first_td, flags=re.S)
        return f'<tr class="tbl-subbanner-row"><td colspan="{colspan}" class="tbl-subbanner">{inner}</td></tr>'

    html_str = row_re.sub(_repl_row, html_str)

    def _split_tbody(m: re.Match[str]) -> str:
        body_inner = m.group(1)
        if 'class="tbl-subbanner-row"' not in body_inner:
            return m.group(0)
        trs = re.findall(r"<tr\b.*?</tr>", body_inner, flags=re.S)
        groups: list[list[str]] = []
        current: list[str] = []
        for tr in trs:
            if 'class="tbl-subbanner-row"' in tr:
                if current:
                    groups.append(current)
                current = [tr]
            else:
                current.append(tr)
        if current:
            groups.append(current)
        return "\n".join(
            '<tbody class="tbl-group">\n' + "\n".join(grp) + "\n</tbody>"
            for grp in groups
        )

    return re.sub(r"<tbody>(.*?)</tbody>", _split_tbody, html_str, flags=re.S)


def scope_references_ol(html_str: str) -> str:
    return re.sub(
        r"(<h2[^>]*>\s*6\.\s*References\s*</h2>\s*)<ol>",
        r'\1<ol class="references">',
        html_str,
        count=1,
        flags=re.I,
    )


def absolutize_local_images(html_str: str) -> str:
    def _repl(m: re.Match[str]) -> str:
        src = m.group(1)
        if src.startswith(("http://", "https://", "file://", "data:")):
            return m.group(0)
        abs_p = (ROOT / src).resolve()
        return f'src="{abs_p.as_uri()}"'

    return re.sub(r'src="([^"]+)"', _repl, html_str)


def tag_titles_notes_and_figures(html_str: str) -> str:
    html_str = re.sub(
        r"<p>(<strong>Table\s+\d+\.</strong>.*?)</p>(\s*<table\b)",
        r'<p class="table-title">\1</p>\2',
        html_str,
        flags=re.S,
    )
    html_str = re.sub(
        r"(</table>\s*)<p>(<em>Note:.*?</em>)</p>",
        r'\1<p class="table-note">\2</p>',
        html_str,
        flags=re.S,
    )
    html_str = re.sub(
        r"<p>(<em>Figure\s+\d+\..*?</em>)</p>",
        r'<p class="caption">\1</p>',
        html_str,
        flags=re.S,
    )
    html_str = re.sub(
        r"<p>\s*(<img\b[^>]*>)\s*</p>\s*(<p class=\"caption\">.*?</p>)",
        r'<figure class="fig-wrap">\1\2</figure>',
        html_str,
        flags=re.S,
    )
    return html_str


def tag_compact_tables(html_str: str) -> str:
    def _repl(m: re.Match[str]) -> str:
        tbl = m.group(0)
        n_rows = len(re.findall(r"<tr\b", tbl, flags=re.I))
        if n_rows <= 10:
            return tbl.replace("<table>", '<table class="compact-table">', 1)
        return tbl

    return re.sub(r"<table>.*?</table>", _repl, html_str, flags=re.S)


def render_and_audit_pages(pdf_path: Path) -> tuple[int, list[tuple[int, float]]]:
    """Render proof PNGs and compute vertical ink-fill % per page (excluding running header/footer)."""
    PROOF_DIR.mkdir(parents=True, exist_ok=True)
    for old in PROOF_DIR.glob("page_*.png"):
        old.unlink()
    doc = pymupdf.open(str(pdf_path))
    n_pages = len(doc)
    fills: list[tuple[int, float]] = []
    for i, page in enumerate(doc, 1):
        pix = page.get_pixmap(dpi=150)
        pix.save(str(PROOF_DIR / f"page_{i:02d}.png"))

        body_top = 48.0
        body_bot = page.rect.height - 50.0
        usable_h = body_bot - body_top
        y_min = body_bot
        y_max = body_top

        for blk in page.get_text("blocks"):
            by0, by1 = blk[1], blk[3]
            if by1 <= body_top or by0 >= body_bot:
                continue
            y_min = min(y_min, max(body_top, by0))
            y_max = max(y_max, min(body_bot, by1))

        for img_info in page.get_image_info(xrefs=False):
            bbox = img_info.get("bbox")
            if bbox:
                y_min = min(y_min, max(body_top, bbox[1]))
                y_max = max(y_max, min(body_bot, bbox[3]))

        fill_pct = max(0.0, 100.0 * (y_max - y_min) / usable_h) if y_max > y_min else 0.0
        fills.append((i, round(fill_pct, 1)))
    doc.close()
    return n_pages, fills


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    html_body = markdown.markdown(
        md_text,
        extensions=["tables", "fenced_code", "sane_lists", "smarty"],
        output_format="html5",
    )
    assert_no_broken_italics(html_body)
    html_body = merge_table_subbanners(html_body)
    html_body = tag_titles_notes_and_figures(html_body)
    html_body = tag_compact_tables(html_body)
    html_body = tag_leadin_paragraphs(html_body)
    html_body = scope_references_ol(html_body)
    html_body = upgrade_prose_typography(html_body)
    html_body = wrap_text_nodes_nowrap(html_body)
    html_body = absolutize_local_images(html_body)

    full_html = (
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\"/>\n"
        "<title>Comparative Pharmacovigilance and FDA Label Alignment of PARP Inhibitors Across Solid Tumors</title>\n"
        f"<style>\n{ACADEMIC_PRINT_CSS}\n</style>\n"
        "</head>\n<body>\n"
        f"{html_body}\n"
        "</body>\n</html>\n"
    )

    chrome = find_chrome_binary()
    with tempfile.NamedTemporaryFile("w", suffix=".html", delete=False, encoding="utf-8") as tf:
        tf.write(full_html)
        tmp_html = Path(tf.name)

    try:
        cmd = [
            chrome,
            "--headless=new",
            "--disable-gpu",
            "--no-sandbox",
            "--no-pdf-header-footer",
            f"--print-to-pdf={PDF_PATH}",
            tmp_html.as_uri(),
        ]
        subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    finally:
        if tmp_html.exists():
            tmp_html.unlink()

    n_pages, fills = render_and_audit_pages(PDF_PATH)
    size_kb = PDF_PATH.stat().st_size / 1024.0
    print(f"[build_pdf] Compiled {PDF_PATH.name} ({size_kb:.1f} KB, {n_pages} pages)")
    print(f"[build_pdf] Rendered {n_pages} proof page PNGs into {PROOF_DIR.name}/")
    low_nonfinal = [(p, f) for p, f in fills[:-1] if f < 55.0]
    print("[build_pdf] Page vertical fill (%): " + ", ".join(f"P{p}={f:.1f}%" for p, f in fills))
    if low_nonfinal:
        print(f"[build_pdf] WARNING: Non-final page(s) below 55% fill: {low_nonfinal}")
    else:
        print("[build_pdf] PASS: Zero non-final pages below 55% vertical fill.")


if __name__ == "__main__":
    main()
