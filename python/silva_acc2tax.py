"""Lê cabeçalhos da SILVA (stdin) e escreve acessão, género (linhagem até ao 6.º nível) e filo."""
import sys

print("acc\tGenero\tFilo")
for linha in sys.stdin:
    acc, _, tax = linha[1:].rstrip("\n").partition(" ")
    campos = tax.split(";")
    caminho = campos[:-1]                      # o último campo é o nome do organismo
    genero = ";".join(caminho[:6]) if len(caminho) >= 6 else ""
    filo = caminho[1] if len(caminho) > 1 else ""
    print(f"{acc}\t{genero}\t{filo}")
