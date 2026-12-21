"""Gera article/artigo.html: o mesmo artigo (article/content.py) numa página única, com figuras embutidas."""
import base64
import html
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "article"))
import content as C  # noqa: E402


def inline(text):
    """*itálico*, **negrito**, ^citações^ -> HTML (as citações ligam às referências)."""
    out = []
    for part in re.split(r"(\*\*.+?\*\*|\*.+?\*|\^.+?\^)", str(text)):
        if not part:
            continue
        if part.startswith("**"):
            out.append(f"<strong>{html.escape(part[2:-2])}</strong>")
        elif part.startswith("*"):
            out.append(f"<em>{html.escape(part[1:-1])}</em>")
        elif part.startswith("^"):
            nums = [n.strip() for n in part[1:-1].split(",")]
            if all(n.isdigit() for n in nums):
                links = ",".join(f'<a href="#ref-{n}">{n}</a>' for n in nums)
                out.append(f"<sup>{links}</sup>")
            else:
                out.append(f"<sup>{html.escape(part[1:-1])}</sup>")
        else:
            out.append(html.escape(part))
    return "".join(out)


def img(path):
    p = ROOT / path
    return "data:image/png;base64," + base64.b64encode(p.read_bytes()).decode()


body, nfig, ntab, h1_atual = [], 0, 0, ""
for blk in C.BLOCKS:
    k = blk[0]
    if k == "h1":
        h1_atual = blk[1]
        body.append(f'<h2 id="s{len(body)}">{inline(blk[1])}</h2>')
    elif k == "h2":
        body.append(f"<h3>{inline(blk[1])}</h3>")
    elif k == "p":
        body.append(f"<p>{inline(blk[1])}</p>")
    elif k == "fig":
        nfig += 1
        body.append(f'<figure id="fig{nfig}"><img src="{img(blk[1])}" alt="Figura {nfig}" loading="eager">'
                    f"<figcaption><strong>Figura {nfig}</strong> – {inline(blk[2])}</figcaption></figure>")
    elif k == "table":
        ntab += 1
        head = "".join(f"<th>{inline(h)}</th>" for h in blk[2])
        rows = "".join("<tr>" + "".join(f"<td>{inline(c)}</td>" for c in r) + "</tr>" for r in blk[3])
        nota = f'<p class="nota">{inline(blk[4])}</p>' if len(blk) > 4 and blk[4] else ""
        longa = " longa" if len(blk[3]) > 14 else ""
        body.append(f'<figure class="tabela{longa}" id="tab{ntab}"><figcaption><strong>Tabela {ntab}</strong> – {inline(blk[1])}</figcaption>'
                    f'<div class="rolagem"><table><thead><tr>{head}</tr></thead><tbody>{rows}</tbody></table></div>{nota}</figure>')
    elif k == "refs":
        itens = "".join(f'<li id="ref-{i}">{inline(r)}</li>' for i, r in enumerate(C.REFERENCES, 1))
        body.append(f'<ol class="refs">{itens}</ol>')

autores = inline(re.sub(r"\s*\(\d+\)", "", C.AUTHORS.replace("^a^", "")))  # sem números de estudante
afil = "".join(f"<p>{inline(a)}</p>" for a in C.AFFILIATIONS)
resumo = inline(C.ABSTRACT)
toc = "".join(f'<a href="#s{i}">{html.escape(b[1])}</a>' for i, b in enumerate(C.BLOCKS) if b[0] == "h1" and b[1] != "Referências" for i in [i])

CSS = (ROOT / "article" / "artigo.css").read_text(encoding="utf-8")
doc = f"""<!DOCTYPE html>
<html lang="pt-PT">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Microbiomas do solo por 16S nanopore</title>
<meta name="claude:search" content="Artigo científico em português sobre microbiomas de solo do Jardim Botânico do Porto por sequenciação nanopore do gene 16S completo. Apresenta resumo, métodos, resultados com figuras e tabelas, discussão e referências, e compara os parâmetros de análise com um conjunto público. Lê-se como um artigo de revista numa só coluna.">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link href="https://fonts.googleapis.com/css2?family=Source+Serif+4:ital,opsz,wght@0,8..60,400;0,8..60,600;1,8..60,400&family=IBM+Plex+Sans:wght@400;500;600&display=swap" rel="stylesheet">
<style>
{CSS}
</style>
</head>
<body>
<header class="topo">
<p class="tipo">Artigo · Sequenciação de Genomas e Metagenomas</p>
<h1>{inline(C.TITLE)}</h1>
<p class="autores">{autores}</p>
<div class="afil">{afil}</div>
</header>
<main>
<section class="resumo"><h2>Resumo</h2><p>{resumo}</p><p class="palavras"><strong>Palavras-chave:</strong> {html.escape(C.KEYWORDS)}</p></section>
<nav class="indice" aria-label="Secções">{toc}</nav>
<article>
{chr(10).join(body)}
</article>
</main>
</body>
</html>
"""
out = ROOT / "article" / "artigo.html"
out.write_text(doc, encoding="utf-8")
print("escrito", out, f"{len(doc)/1e6:.2f} MB", nfig, "figuras", ntab, "tabelas")
