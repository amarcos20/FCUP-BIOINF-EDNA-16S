"""Converte relatorio_simples.md em HTML de uma só página (imagens embutidas). Sem dependências."""
import base64, html, re, sys
from pathlib import Path
HERE = Path(__file__).parent
md = (HERE / "relatorio_simples.md").read_text(encoding="utf8").split("\n")

def inline(t):
    t = html.escape(t, quote=False)
    t = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", t)
    t = re.sub(r"\*(.+?)\*", r"<em>\1</em>", t)
    t = re.sub(r"`(.+?)`", r"<code>\1</code>", t)
    t = re.sub(r"(https://[^\s<)]+)", r'<a href="\1">\1</a>', t)
    return t

out, i = [], 0
while i < len(md):
    l = md[i]
    if not l.strip(): i += 1; continue
    m = re.match(r"!\[(.*?)\]\((.+?)\)", l)
    if m:
        b = base64.b64encode((HERE / m.group(2)).read_bytes()).decode()
        out.append(f'<figure><img alt="{html.escape(m.group(1))}" src="data:image/png;base64,{b}"></figure>'); i += 1; continue
    if l.startswith("#"):
        n = len(l) - len(l.lstrip("#")); out.append(f"<h{n}>{inline(l[n:].strip())}</h{n}>"); i += 1; continue
    if l.startswith("|"):
        rows = []
        while i < len(md) and md[i].startswith("|"):
            rows.append([c.strip() for c in md[i].strip().strip("|").split("|")]); i += 1
        head, body = rows[0], [r for r in rows[2:]]
        t = "<table><thead><tr>" + "".join(f"<th>{inline(c)}</th>" for c in head) + "</tr></thead><tbody>"
        t += "".join("<tr>" + "".join(f"<td>{inline(c)}</td>" for c in r) + "</tr>" for r in body) + "</tbody></table>"
        out.append(t); continue
    if re.match(r"(\d+\.|-) ", l):
        tag = "ol" if l[0].isdigit() else "ul"; items = []
        while i < len(md) and re.match(r"(\d+\.|-) ", md[i]):
            items.append(re.sub(r"^(\d+\.|-) ", "", md[i])); i += 1
        out.append(f"<{tag}>" + "".join(f"<li>{inline(x)}</li>" for x in items) + f"</{tag}>"); continue
    if l.strip() == "---": out.append("<hr>"); i += 1; continue
    para = [l]; i += 1
    while i < len(md) and md[i].strip() and not md[i].startswith(("|", "#", "!", "- ")) and not re.match(r"\d+\. ", md[i]):
        para.append(md[i]); i += 1
    out.append("<p>" + inline(" ".join(para)) + "</p>")

css = """body{font:16px/1.55 system-ui,sans-serif;max-width:46rem;margin:2rem auto;padding:0 1rem;color:#1d1d1f}
h1{font-size:1.7rem;line-height:1.25}h2{margin-top:2.2rem;border-bottom:1px solid #ddd;padding-bottom:.2rem}
table{border-collapse:collapse;margin:1rem 0;font-size:.92rem}th,td{border:1px solid #ccc;padding:.35rem .6rem;vertical-align:top}th{background:#f2f2f2;text-align:left}
figure{margin:1rem 0;text-align:center}img{max-width:100%}code{background:#f2f2f2;padding:0 .2rem}"""
(HERE / "relatorio_simples.html").write_text(
    f'<!DOCTYPE html><html lang="pt-PT"><head><meta charset="utf-8"><title>Estudo da diversidade de procariotas em solo de jardim e de floresta (16S rRNA, MinION)</title><style>{css}</style></head><body>' + "\n".join(out) + "</body></html>", encoding="utf8")
print("ok")
