# Análise final reprodutível.  "make" corre tudo o que vem depois do wf-16s, dentro do Apptainer.
#   make upstream   base de dados + wf-16s (no sistema anfitrião: o Nextflow já lança os seus contentores)
#   make paf        alinhamentos para o varrimento de limiares (usa a imagem do wf-16s)
#   make lock       volta a resolver as versões de container/environment.yml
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

.PHONY: all image lock upstream paf analysis article clean

all: article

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
	if ! ls $(PAF)/*.paf.gz >/dev/null 2>&1; then bash $<; fi
	touch $@

$(S):
	mkdir -p $@

$(S)/qc: python/01_fastq_qc.py $(SIF) | $(S)
	$(RUN) python $<
	$(RUN) python python/05_qc_figs.py
	touch $@

$(S)/downstream: python/02_downstream.py python/edna.py $(DADOS) $(SIF) | $(S)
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

$(S)/figures: python/06_article_figs.py python/07_workflow_fig.py python/09_course_figs.py $(S)/stats
	$(RUN) python python/06_article_figs.py
	$(RUN) python python/07_workflow_fig.py
	$(RUN) python python/09_course_figs.py
	touch $@

analysis: $(S)/figures

article: $(S)/article
$(S)/article: article/render.py article/content.py $(S)/figures
	$(RUN) python $<
	touch $@

# não apaga a imagem, os PAF nem o upstream
clean:
	rm -rf $(S)
