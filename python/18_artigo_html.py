"""Gera article/artigo.html: o relatório com o aspeto do DOCX (folha A4, logótipo e banner do modelo, resumo em caixa cinzenta,
texto a duas colunas), numa página única com figuras embutidas. O conteúdo vem de article/content.py."""
import base64
import html
import io
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "article"))
import content as C  # noqa: E402


def inline(text):
    """*itálico*, **negrito**, ^citações^ -> HTML (as citações numéricas ligam às referências)."""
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
                out.append("<sup>" + ",".join(f'<a href="#ref-{n}">{n}</a>' for n in nums) + "</sup>")
            else:
                out.append(f"<sup>{html.escape(part[1:-1])}</sup>")
        else:
            out.append(html.escape(part))
    return "".join(out)


def modelo(nome, largura=None):
    """Imagem do modelo da UC (article/assets, fora do git). O banner é convertido para JPEG leve."""
    f = ROOT / "article" / "assets" / nome
    if not f.exists():
        return ""
    if largura is None:
        return "data:image/png;base64," + base64.b64encode(f.read_bytes()).decode()
    from PIL import Image
    im = Image.open(f).convert("RGB")
    im = im.resize((largura, round(im.height * largura / im.width)))
    buf = io.BytesIO()
    im.save(buf, "JPEG", quality=82)
    return "data:image/jpeg;base64," + base64.b64encode(buf.getvalue()).decode()


def figura(path):
    return "data:image/png;base64," + base64.b64encode((ROOT / path).read_bytes()).decode()


body, nfig, ntab = [], 0, 0
for blk in C.BLOCKS:
    k = blk[0]
    if k == "h1":
        body.append(f"<h2>{inline(blk[1])}</h2>")
    elif k == "h2":
        body.append(f"<h3>{inline(blk[1])}</h3>")
    elif k == "p":
        body.append(f"<p>{inline(blk[1])}</p>")
    elif k == "fig":
        nfig += 1
        larga = blk[1] == "results/python/figures/02_composicao_genero.png"
        body.append(f'<figure{" class=" + chr(34) + "larga" + chr(34) if larga else ""} id="fig{nfig}"><img src="{figura(blk[1])}" alt="Figura {nfig}">'
                    f"<figcaption><strong>Figura {nfig}</strong> – {inline(blk[2])}</figcaption></figure>")
    elif k == "table":
        ntab += 1
        larga = len(blk[2]) >= 7 or len(blk[3]) > 14          # ocupa as duas colunas (como uma secção contínua no Word)
        head = "".join(f"<th>{inline(h)}</th>" for h in blk[2])
        rows = "".join("<tr>" + "".join(f"<td>{inline(c)}</td>" for c in r) + "</tr>" for r in blk[3])
        nota = f'<p class="nota">{inline(blk[4])}</p>' if len(blk) > 4 and blk[4] else ""
        body.append(f'<figure class="tabela{" larga" if larga else ""}" id="tab{ntab}"><figcaption><strong>Tabela {ntab}</strong> – {inline(blk[1])}</figcaption>'
                    f'<div class="rolagem"><table><thead><tr>{head}</tr></thead><tbody>{rows}</tbody></table></div>{nota}</figure>')
    elif k == "refs":
        body.append('<ol class="refs">' + "".join(f'<li id="ref-{i}">{inline(r)}</li>' for i, r in enumerate(C.REFERENCES, 1)) + "</ol>")

autores = inline(re.sub(r"\s*\(\d+\)", "", C.AUTHORS.replace("^a^", "")))   # sem números de estudante
afil = "".join(f"<p>{inline(a)}</p>" for a in C.AFFILIATIONS)
logo, banner = modelo("tpl-000.png"), modelo("tpl-001.png", 1000)
imgs = (f'<img class="logo" src="{logo}" alt="Logótipo">' if logo else "") + (f'<img class="banner" src="{banner}" alt="">' if banner else "")
CSS = (ROOT / "article" / "artigo.css").read_text(encoding="utf-8")

doc = f"""<!DOCTYPE html>
<html lang="pt-PT">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Microbiomas do solo por 16S nanopore</title>
<meta name="claude:search" content="Relatório científico em português sobre microbiomas de solo do Jardim Botânico do Porto por sequenciação nanopore do gene 16S completo, numa folha A4 com resumo em caixa cinzenta e texto a duas colunas. Tem figuras, tabelas, discussão e referências, e compara os parâmetros de análise com um conjunto público.">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link href="https://fonts.googleapis.com/css2?family=Open+Sans:wght@400;600;700&family=Tinos:ital,wght@0,400;0,700;1,400;1,700&display=swap" rel="stylesheet">
<style>
{CSS}
</style>
</head>
<body>
<div class="folha">
<header class="topo">
{imgs}
<h1>{inline(C.TITLE)}</h1>
<p class="autores">{autores}<sup>a</sup></p>
<div class="afil">{afil}</div>
<section class="resumo"><h2>Resumo</h2><p>{inline(C.ABSTRACT)}</p><p class="palavras"><strong>Palavras-chave:</strong> {html.escape(C.KEYWORDS)}</p></section>
</header>
<main class="corpo">
{chr(10).join(body)}
</main>
<footer class="rodape">{html.escape(C.SHORT_AUTHORS)} (2026) · Microbiomas do solo por 16S nanopore (FCUP, 2026)</footer>
</div>
</body>
</html>
"""
out = ROOT / "article" / "artigo.html"
out.write_text(doc, encoding="utf-8")
print("escrito", out, f"{len(doc)/1e6:.2f} MB;", nfig, "figuras,", ntab, "tabelas")
