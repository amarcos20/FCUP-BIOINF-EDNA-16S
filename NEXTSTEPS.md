# Próximos passos

Estado em 22/12/2026: fase final, de revisão.

Feito: `make` corre a análise toda dentro do Apptainer; figuras do guião de R que faltavam; `edna.py` validado contra o vegan (44 de 44 estatísticas, depois de corrigir o PERMDISP e os táxons a zeros no Aitchison); tabela de robustez; extras do `sgm_26.Rmd` (Bray sobre contagens brutas e NMDS numa dimensão, 2026); `make` confirmado de ponta a ponta (com a versão anterior dos dados de 2026); segundo classificador (Emu 3.6.2) e SILVA; dados de 2026 atualizados para o commit `59a27f0` do SGM_26.

## Falta

- [ ] Artigo: rever o título (diz só "réplica em Python")
- [ ] Rever o manuscrito
- [ ] Confirmar com o docente ou no registo do laboratório os barcodes 07 (SF4 20 ng) e 08 (SJ5 20 ng) de 2026: podem estar trocados (ver README). Se estiverem, corrigir os metadados e correr tudo outra vez
- [ ] Refazer os alinhamentos de 2026 e correr `make analysis`, `make variante` e `make notebook` com os dados novos

Os passos experimentais (mais réplicas, comunidade-modelo, correção por número de cópias do 16S) estão na secção "Próximos passos" do README.
