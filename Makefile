# Análise final reprodutível.  "make" corre tudo o que vem depois do wf-16s, dentro do Apptainer.
#   make upstream   base de dados + wf-16s (no sistema anfitrião: o Nextflow já lança os seus contentores)
#   make paf        alinhamentos para o varrimento de limiares (usa a imagem do wf-16s)
#   make lock       volta a resolver as versões de container/environment.yml
#   make variante   downstream completo com leituras aparadas e janela de 1300-1600 pb
#   make veselovsky leituras públicas de Veselovsky et al. 2025 (precisa de veselovsky/Table_S1.xlsx)
#   make notebook   notebooks/comparacao.ipynb executado e exportado para HTML (Jupyter do anfitrião)
#   make html       article/artigo.html, o artigo numa página única (DOCX e PDF saem do alvo article)
#   make all        tudo o que vem a seguir ao wf-16s: análise, estatística, figuras, artigo e página HTML
SHELL := bash
.SHELLFLAGS := -eu -o pipefail -c
.DELETE_ON_ERROR:

SIF   := container/edna.sif
BASE  := docker://mambaorg/micromamba:2.10.0-debian13
COURSE := ../SGM_26
# só entram no contentor o repositório e os dados do curso
RUN   := apptainer exec --cleanenv --no-home --bind "$(CURDIR)" --bind "$(abspath $(COURSE))" --pwd "$(CURDIR)" $(SIF)
S     := .stamps
T     := results/python/tables

DADOS := $(COURSE)/metadados_25.csv $(COURSE)/metadados_26.xlsx $(COURSE)/epi2me_results/abundance_table_genus_25_26.tsv
PAF   := results/python/paf

.PHONY: all image lock upstream paf sets p1 variante veselovsky notebook analysis article html clean

all: article html

image: $(SIF)
$(SIF): container/edna.def container/lock.txt
	apptainer build --force $@ $<

lock:
	apptainer exec --cleanenv --no-home --env XDG_CACHE_HOME=/tmp/mm/cache --env CONDA_PKGS_DIRS=/tmp/mm/pkgs $(BASE) \
	  micromamba create -n lock -r /tmp/mm -f container/environment.yml --dry-run --json \
	  | python3 -I container/lock.py > container/lock.txt

upstream:
	bash scripts/00_download_db.sh
	bash scripts/01_run_wf16s.sh

paf: $(S)/paf
$(S)/paf: scripts/03_minimap_paf.sh | $(S)
	bash $<   # salta as bibliotecas que já têm PAF
	touch $@

# leituras aparadas (Porechop, Chopper), SILVA e Emu para os testes de parâmetros do upstream (python/10_parametros.py).
# Usam o ambiente conda "edna-upstream" (porechop 0.2.4, chopper 0.15.0, emu 3.6.2) e a imagem do wf-16s; ficam fora do contentor.
sets: $(S)/sets
$(S)/sets: scripts/04_trim.sh scripts/05_align_set.sh scripts/06_silva_db.sh scripts/07_emu.sh scripts/08_prepare_sets.sh | $(S)
	bash scripts/04_trim.sh
	bash scripts/06_silva_db.sh
	bash scripts/08_prepare_sets.sh
	bash scripts/07_emu.sh
	touch $@

$(S):
	mkdir -p $@

$(S)/qc: python/01_fastq_qc.py $(SIF) | $(S)
	$(RUN) python $<
	$(RUN) python python/05_qc_figs.py
	touch $@

$(S)/downstream: python/02_downstream.py python/edna.py config/params.sh refs/sgm26.sha256 $(DADOS) $(SIF) | $(S)
	$(RUN) python $<
	touch $@

$(S)/explore: python/03_explore.py $(S)/downstream
	$(RUN) python $<
	touch $@

$(S)/sweep: python/04_param_sweep.py python/paflib.py $(S)/qc $(S)/paf $(S)/downstream
	$(RUN) python $<
	touch $@

$(S)/scenarios: python/08_scenarios.py python/paflib.py $(S)/sweep
	$(RUN) python $<
	touch $@

$(S)/stats: analysis/stats.R $(S)/scenarios $(S)/explore
	$(RUN) Rscript $<
	touch $@

$(S)/p1: python/10_parametros.py python/upstream.py python/emu_tabela.py $(S)/sets $(S)/qc $(S)/downstream
	$(RUN) python python/emu_tabela.py
	$(RUN) python $<
	touch $@

$(S)/figures: $(S)/p1 python/06_article_figs.py python/07_workflow_fig.py python/09_course_figs.py $(S)/stats
	$(RUN) python python/06_article_figs.py
	$(RUN) python python/07_workflow_fig.py
	$(RUN) python python/09_course_figs.py
	touch $@

# testes exatos da Tabela 1 do artigo e sensibilidade: rótulos originais dos barcodes 07 e 08 de 2026 e exclusões do guião do curso
$(S)/sensibilidade: python/19_sensibilidade_2026.py $(S)/downstream
	$(RUN) python $<
	touch $@

# figuras do artigo v9 (português e inglês), a partir das tabelas e dos PAF
$(S)/figuras_v9: python/20_figuras_artigo.py $(S)/figures $(S)/figuras_pv
	$(RUN) python $<
	touch $@

analysis: $(S)/figures $(S)/sensibilidade

article: $(S)/article
# Fase 2: o mesmo downstream, sobre as leituras aparadas e a janela 1300-1600 pb, em results/variantes/aparada_1300_1600/
VAR  := aparada_1300_1600
RUNV := $(subst --cleanenv,--cleanenv --env EDNA_VARIANTE=$(VAR),$(RUN))
variante: $(S)/variante
$(S)/variante: python/11_variante_aparada.py python/lineage.py python/12_comparar_variante.py analysis/variante.R python/02_downstream.py python/03_explore.py python/09_course_figs.py $(S)/sets $(S)/stats
	$(RUNV) python python/11_variante_aparada.py
	$(RUNV) python python/02_downstream.py
	$(RUNV) python python/03_explore.py
	$(RUNV) Rscript analysis/variante.R
	$(RUNV) python python/09_course_figs.py
	$(RUNV) python python/12_comparar_variante.py
	touch $@

# Fase 3: leituras públicas de Veselovsky et al. 2025 (PRJNA1190309), subamostradas a 6 500 leituras por biblioteca.
# Precisa de veselovsky/Table_S1.xlsx (Suplemento S1 do artigo, de terceiros, fora do git) e de veselovsky/ena_runs_PRJNA1190309.tsv.
# A leitura e a subamostra correm no anfitrião (rede); a análise corre no contentor.
veselovsky: $(S)/veselovsky
$(S)/veselovsky: python/13_veselovsky_subamostra.py python/14_veselovsky.py python/upstream.py analysis/veselovsky.R scripts/09_align_veselovsky.sh $(S)/downstream | $(S)
	test -s veselovsky/Table_S1.xlsx
	python3 python/13_veselovsky_subamostra.py
	bash scripts/09_align_veselovsky.sh
	$(RUN) python python/14_veselovsky.py
	$(RUN) Rscript analysis/veselovsky.R
	touch $@

# Figuras F8-F10 (parâmetros, sorteios, comparação) a partir das tabelas P1 e V*
$(S)/figuras_pv: python/17_figuras_p_v.py $(S)/p1 $(S)/veselovsky
	$(RUN) python python/17_figuras_p_v.py
	touch $@

# Caderno de comparação. O contentor não tem Jupyter (a imagem não cabia no disco ao reconstruir): corre com o Jupyter do
# anfitrião (NBBIN=pasta bin de um ambiente com nbconvert e ipykernel). Só lê tabelas já calculadas.
NBBIN ?= $(HOME)/miniconda3/envs/ml2/bin
notebook: $(S)/notebook
$(S)/notebook: python/15_notebook.py $(S)/p1 $(S)/variante $(S)/veselovsky
	python3 python/15_notebook.py
	PATH="$(NBBIN):$$PATH" jupyter nbconvert --to html --execute notebooks/comparacao.ipynb
	touch $@

$(S)/article: article/render.py article/content.py $(S)/figuras_v9 $(S)/figures $(S)/variante $(S)/p1 $(S)/figuras_pv
	$(RUN) python $<
	touch $@

# Artigo numa página única (figuras embutidas), a partir do mesmo content.py
html: $(S)/html
$(S)/html: python/18_artigo_html.py article/content.py article/artigo.css $(S)/article
	$(RUN) python $<
	touch $@

# não apaga a imagem, os PAF nem o upstream
clean:
	rm -rf $(S)
