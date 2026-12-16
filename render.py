"""Build self-contained HTML (native MathML) with Python >=3.10 and Pandoc 3."""
import base64
import html
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent
CSS = (ROOT / "style.css").read_text(encoding="utf-8-sig")
NOTES = ["configurational-force/index.md", "configurational-force/zh.md",
         "moving-planar-layer/index.md", "sharp-limit/index.md",
         "mobility-review/index.md", "identifiability/index.md", "stability/index.md",
         "design/index.md", "study/index.md"]


def render_brief(dest, eng):
    """Render a guided argument at the original URLs, with links to the first draft."""
    directory = dest.parent
    source = directory / ("brief-en.md" if eng else "brief-zh.md")
    first, rest = source.read_text(encoding="utf-8-sig").split("\n", 1)
    title = html.escape(first.removeprefix("# ").strip())
    body = subprocess.run(
        ["pandoc", "-f", "markdown-implicit_figures", "-t", "html5", "--mathml",
         "--wrap=none", "--fail-if-warnings"], input=rest, capture_output=True,
        encoding="utf-8", check=True).stdout
    drawing = base64.b64encode((directory / "sphere.svg").read_bytes()).decode("ascii")
    body = body.replace('src="sphere.svg"', 'src="data:image/svg+xml;base64,' + drawing + '"')
    for equation in re.findall(r'<math .*?</math>', body, flags=re.S):
        ET.fromstring(equation)
    assert 'merror' not in body and '$' not in body and '<script' not in body
    css = (directory / "brief.css").read_text(encoding="utf-8-sig")
    lang = "en" if eng else "zh-CN"
    switch = '<a href="zh.html" lang="zh-CN">中文</a>' if eng else '<a href="index.html" lang="en">English</a>'
    page = "Appendix A.4 · Eqs. (91)–(97)" if eng else "附录 A.4 · 式（91）至（97）"
    archive = "full-en.html" if eng else "full-zh.html"
    label = "Original discussion draft · (A.7) to (97)" if eng else "原版讨论稿全文 · 从（A.7）到（97）"
    tests = "Verification script · 21 checks" if eng else "符号核算脚本 · 21 项检验"
    up = "Back to top ↑" if eng else "返回页首 ↑"
    body = body.replace('<div id="results" class="part">', '<div id="results" class="part"><span id="s6"></span>')
    out = f"""<!doctype html>
<html lang="{lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title} · Wu, Wang &amp; Li · JMPS 106887</title><style>{css}</style></head>
<body><main id="top">
<header><a class="archive" href="{archive}">{label} ↗</a>{switch}</header>
<div class="cite"><a href="https://doi.org/10.1016/j.jmps.2026.106887">Wu, Wang &amp; Li · <i>JMPS</i> 219 (2027) 106887</a><span>{page}</span></div>
<h1>{title}</h1>
{body}
<footer><a href="verify.py">{tests}</a><a href="#top">{up}</a></footer>
</main></body></html>
"""
    dest.write_text(out, encoding="utf-8", newline="\n")
    print(dest.name, body.count("<math "), "MathML elements, 1 inline SVG")


def render(src):
    if src.parent.name == "configurational-force" and src.stem in ("brief-zh", "brief-en"):
        render_brief(src.with_name("index.html" if src.stem == "brief-en" else "zh.html"),
                     src.stem == "brief-en")
        return
    text = src.read_text(encoding="utf-8-sig")
    first, rest = text.split("\n", 1)
    assert first.startswith("# "), first
    title = html.escape(first[2:].strip())
    eng = src.parent.name == "configurational-force" and src.stem == "index"
    lang = "en" if eng else "zh-CN"
    link, note = "", "界面力学研究笔记"
    if src.parent.name == "study":
        note = "界面力学　/　课题总稿"
        link = '<a href="https://github.com/Shucheng-Robotics/interface-mechanics">推导与数据</a>'
    elif src.parent.name == "configurational-force":
        note = "Interface mechanics  /  Technical note 01" if eng else "界面力学　/　技术讨论 01"
        link = ('<a href="index.html">Revised discussion</a> · <a href="full-zh.html" lang="zh-CN">中文版</a>'
                if eng else '<a href="zh.html">返回新版讨论稿</a> · <a href="full-en.html">English</a>')
    elif src.parent.name == "moving-planar-layer":
        note = "界面力学　/　数值研究 02"
    elif src.parent.name == "sharp-limit":
        note = "界面力学　/　匹配渐近展开 03"
    elif src.parent.name == "mobility-review":
        note = "界面力学　/　文献与研究问题 04"
    elif src.parent.name == "design":
        note = "界面力学　/　界面耗散的实验设计 07"
    elif src.parent.name == "stability":
        note = "界面力学　/　稳定性上下界 06"
    else:
        note = "界面力学　/　耗散机制的可识别性 05"
    if src.parent.name in ("sharp-limit", "mobility-review", "identifiability", "stability", "design"):
        link = '<a href="../index.html">全部研究笔记</a>'
    proc = subprocess.run(["pandoc", "-f", "markdown", "-t", "html5",
                           "--mathml", "--wrap=none", "--fail-if-warnings"],
                          input=rest, capture_output=True, encoding="utf-8")
    if proc.returncode:
        raise ValueError(proc.stderr)
    body = proc.stdout
    headings = re.findall(r'<h2 [^>]*>(.*?)</h2>', body)
    assert headings and all("<math" not in h for h in headings)
    toc = []
    for i, heading in enumerate(headings,1):
        body = re.sub(r'<h2 [^>]*>'+re.escape(heading)+r'</h2>',
                      lambda m:f'<h2 id="s{i}">{heading}</h2>', body, count=1)
        title2 = re.sub(r'^\d+[.、\s　]+','',heading)
        toc.append(f'<a href="#s{i}"><b>{i:02}</b>{title2}</a>')
    body=body.replace('<h2 id="s1">','<nav>'+''.join(toc)+'</nav><h2 id="s1">',1)
    body=body.replace('<table>', '<div class="tablewrap"><table>').replace('</table>', '</table></div>')
    body=re.sub(r'(<math [^>]*display="block".*?</math>)',r'<div class="formula">\1</div>',body,flags=re.S)

    def inline_image(m):
        path = (src.parent / m[1]).resolve()
        assert path.parent == src.parent.resolve() and path.suffix == ".svg"
        data = path.read_bytes()
        assert b"<script" not in data
        return 'src="data:image/svg+xml;base64,' + base64.b64encode(data).decode() + '"'
    body=re.sub(r'src="([^"]+\.svg)"',inline_image,body)
    maths=re.findall(r'<math .*?</math>',body,flags=re.S)
    for formula in maths:
        ET.fromstring(formula)
    assert 'merror' not in body and '<script' not in body
    leftovers = re.sub(r'<math .*?</math>', '',body,flags=re.S)
    assert '$' not in leftovers
    top='Back to top ↑' if eng else '返回页首 ↑'
    foot='Independent calculation · Discussion draft' if eng else '独立推导与计算　·　讨论稿'
    out=f"""<!doctype html>
<html lang="{lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title}</title><style>{CSS}</style></head><body>
<main id="top"><header><div class="meta"><span>{note}</span>{link}</div><h1>{title}</h1></header>
{body}
<footer><span>{foot}</span><a href="#top">{top}</a></footer></main></body></html>
"""
    dest = src.with_suffix(".html")
    if src.parent.name == "configurational-force":
        render_brief(dest, eng)
        dest = src.with_name("full-en.html" if eng else "full-zh.html")
    dest.write_text(out,encoding="utf-8",newline="\n")
    print(dest.name,len(maths),"MathML elements,",out.count('class="formula"'),"displays,",
          out.count('data:image/svg'),"inline SVGs")


if __name__ == "__main__":
    for file in sys.argv[1:] or NOTES:
        render(ROOT / file)
