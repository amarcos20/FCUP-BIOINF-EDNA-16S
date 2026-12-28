# Próximos passos

Estado em 28/12/2026: fase final, artigo v9.

Feito: `make` corre a análise toda dentro do Apptainer; figuras do guião de R que faltavam; `edna.py` validado contra o vegan (44 de 44 estatísticas, depois de corrigir o PERMDISP e os táxons a zeros no Aitchison); tabela de robustez; extras do `sgm_26.Rmd` (Bray sobre contagens brutas e NMDS numa dimensão, 2026); `make` confirmado de ponta a ponta (com a versão anterior dos dados de 2026); segundo classificador (Emu 3.6.2) e SILVA; dados de 2026 atualizados para o commit `59a27f0` do SGM_26.

## Falta

- [ ] Rever a v9 do artigo e preencher os campos [POR CONFIRMAR]: quem confirmou a troca dos barcodes e quando; origem das concentrações após a PCR (Tabela S7)
- [ ] Correr `make` completo no computador com os PAF: refaz a Figura 8, a variante aparada (`make variante`), o caderno e o artigo automático, que ainda têm os rótulos antigos
- [x] Barcodes 07 e 08 de 2026: a troca foi confirmada [POR CONFIRMAR: nome, data]. O 07 é a SJ5 20 ng e o 08 é a SF4 20 ng. Correção em `load_metadata()` (`python/edna.py`), com as tabelas e figuras principais refeitas
- [x] Refazer os alinhamentos de 2026 e correr `make analysis`, `make variante` e `make notebook` com os dados novos

Os passos experimentais (mais réplicas, comunidade-modelo, correção por número de cópias do 16S) estão na secção "Próximos passos" do README.

`results/python/tables/nmds.tsv` já não é escrito por nenhum script e tem rótulos antigos; o NMDS atual está em `nmds_vegan.tsv`.
