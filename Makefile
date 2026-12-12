LATEX_IMAGE ?= docker.io/pandoc/latex:latest
PODMAN_RUN  := podman run --rm --userns=keep-id -e HOME=/tmp --entrypoint sh -v "$(CURDIR)/docs:/work" -w /tmp $(LATEX_IMAGE)

LEAN_IMAGE  ?= discrete-physics-lean:latest
LEAN_RUN    := podman run --rm --userns=keep-id -e HOME=/tmp -v "$(CURDIR)/lean:/work" -w /work $(LEAN_IMAGE)

.PHONY: all pdf paper paper2 paper3 paper4 paper5 paper6 paper7 paper8 paper9 paper10 anonymous simulation mc4d test test-js serve scrutiny analysis lean-image lean-cache lean clean

all: pdf

pdf: docs/paper.pdf docs/paper2.pdf docs/paper3.pdf docs/paper4.pdf docs/paper5.pdf docs/paper6.pdf docs/paper7.pdf docs/paper8.pdf docs/paper9.pdf docs/paper10.pdf

paper: docs/paper.pdf

paper2: docs/paper2.pdf

paper3: docs/paper3.pdf

paper4: docs/paper4.pdf

paper5: docs/paper5.pdf

paper6: docs/paper6.pdf

paper7: docs/paper7.pdf

paper8: docs/paper8.pdf

paper9: docs/paper9.pdf

paper10: docs/paper10.pdf

anonymous: docs/paper2_anonymous.pdf docs/paper3_anonymous.pdf docs/paper4_anonymous.pdf docs/paper5_anonymous.pdf docs/paper6_anonymous.pdf docs/paper7_anonymous.pdf docs/paper8_anonymous.pdf docs/paper9_anonymous.pdf docs/paper10_anonymous.pdf

docs/paper.pdf: docs/paper.tex
	$(PODMAN_RUN) \
		-c "cp /work/paper.tex /tmp/ && pdflatex -interaction=nonstopmode paper.tex && pdflatex -interaction=nonstopmode paper.tex && pdflatex -interaction=nonstopmode paper.tex && cat /tmp/paper.pdf > /work/paper.pdf"
	rm -f docs/paper.aux docs/paper.log docs/paper.out docs/paper.toc

docs/paper2.pdf: docs/paper2.tex
	$(PODMAN_RUN) \
		-c "cp /work/paper2.tex /tmp/ && pdflatex -interaction=nonstopmode paper2.tex && pdflatex -interaction=nonstopmode paper2.tex && pdflatex -interaction=nonstopmode paper2.tex && cat /tmp/paper2.pdf > /work/paper2.pdf"
	rm -f docs/paper2.aux docs/paper2.log docs/paper.out docs/paper2.toc

docs/paper3.pdf: docs/paper3.tex
	$(PODMAN_RUN) \
		-c "cp /work/paper3.tex /tmp/ && pdflatex -interaction=nonstopmode paper3.tex && pdflatex -interaction=nonstopmode paper3.tex && pdflatex -interaction=nonstopmode paper3.tex && cat /tmp/paper3.pdf > /work/paper3.pdf"
	rm -f docs/paper3.aux docs/paper3.log docs/paper3.out docs/paper3.toc

docs/paper4.pdf: docs/paper4.tex
	$(PODMAN_RUN) \
		-c "cp /work/paper4.tex /tmp/ && pdflatex -interaction=nonstopmode paper4.tex && pdflatex -interaction=nonstopmode paper4.tex && pdflatex -interaction=nonstopmode paper4.tex && cat /tmp/paper4.pdf > /work/paper4.pdf"
	rm -f docs/paper4.aux docs/paper4.log docs/paper4.out docs/paper4.toc

docs/paper5.pdf: docs/paper5.tex
	$(PODMAN_RUN) \
		-c "cp /work/paper5.tex /tmp/ && pdflatex -interaction=nonstopmode paper5.tex && pdflatex -interaction=nonstopmode paper5.tex && pdflatex -interaction=nonstopmode paper5.tex && cat /tmp/paper5.pdf > /work/paper5.pdf"
	rm -f docs/paper5.aux docs/paper5.log docs/paper5.out docs/paper5.toc

docs/paper6.pdf: docs/paper6.tex
	$(PODMAN_RUN) \
		-c "cp /work/paper6.tex /tmp/ && pdflatex -interaction=nonstopmode paper6.tex && pdflatex -interaction=nonstopmode paper6.tex && pdflatex -interaction=nonstopmode paper6.tex && cat /tmp/paper6.pdf > /work/paper6.pdf"
	rm -f docs/paper6.aux docs/paper6.log docs/paper6.out docs/paper6.toc

docs/paper7.pdf: docs/paper7.tex
	$(PODMAN_RUN) \
		-c "cp /work/paper7.tex /tmp/ && pdflatex -interaction=nonstopmode paper7.tex && pdflatex -interaction=nonstopmode paper7.tex && pdflatex -interaction=nonstopmode paper7.tex && cat /tmp/paper7.pdf > /work/paper7.pdf"
	rm -f docs/paper7.aux docs/paper7.log docs/paper7.out docs/paper7.toc

docs/paper8.pdf: docs/paper8.tex
	$(PODMAN_RUN) \
		-c "cp /work/paper8.tex /tmp/ && pdflatex -interaction=nonstopmode paper8.tex && pdflatex -interaction=nonstopmode paper8.tex && pdflatex -interaction=nonstopmode paper8.tex && cat /tmp/paper8.pdf > /work/paper8.pdf"
	rm -f docs/paper8.aux docs/paper8.log docs/paper8.out docs/paper8.toc

docs/paper9.pdf: docs/paper9.tex
	$(PODMAN_RUN) \
		-c "cp /work/paper9.tex /tmp/ && pdflatex -interaction=nonstopmode paper9.tex && pdflatex -interaction=nonstopmode paper9.tex && pdflatex -interaction=nonstopmode paper9.tex && cat /tmp/paper9.pdf > /work/paper9.pdf"
	rm -f docs/paper9.aux docs/paper9.log docs/paper9.out docs/paper9.toc

docs/paper10.pdf: docs/paper10.tex
	$(PODMAN_RUN) \
		-c "cp /work/paper10.tex /tmp/ && pdflatex -interaction=nonstopmode paper10.tex && pdflatex -interaction=nonstopmode paper10.tex && pdflatex -interaction=nonstopmode paper10.tex && cat /tmp/paper10.pdf > /work/paper10.pdf"
	rm -f docs/paper10.aux docs/paper10.log docs/paper10.out docs/paper10.toc

docs/paper2_anonymous.pdf: docs/paper2.tex
	$(PODMAN_RUN) \
		-c "sed -e 's/pdfauthor={Holger Joest}/pdfauthor={}/g' \
		        -e 's|\\\\author{Holger Joest\\\\thanks{.*}|\\\\author{\\\\textit{Author name(s) and repository URL anonymized for double-anonymous peer review}\\\\thanks{Zero-dependency verification suite provided as supplementary material (repository URL anonymized for double-anonymous peer review).}}|g' \
		        -e 's|available at \\\\url{https://github.com/hjoest/discrete_fundamental_physics}\\.|provided as supplementary material (repository URL anonymized for double-anonymous peer review).|g' \
		        -e 's|at \\\\url{https://github.com/hjoest/discrete_fundamental_physics}\\.|as supplementary material (repository URL anonymized for double-anonymous peer review).|g' \
		        -e 's|H.~Joest, \`\`Discrete|[Author(s) anonymized], \`\`Discrete|g' \
		        -e 's|, \\\\href{https://doi.org/10.5281/zenodo.[0-9]*}{doi:10.5281/zenodo.[0-9]*}| [DOI anonymized for double-anonymous review]|g' \
		        /work/paper2.tex > /tmp/paper2_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper2_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper2_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper2_anonymous.tex && \
		    cat /tmp/paper2_anonymous.tex > /work/paper2_anonymous.tex && \
		    cat /tmp/paper2_anonymous.pdf > /work/paper2_anonymous.pdf"

docs/paper3_anonymous.pdf: docs/paper3.tex
	$(PODMAN_RUN) \
		-c "sed -e 's/pdfauthor={Holger Joest}/pdfauthor={}/g' \
		        -e 's|\\\\author{Holger Joest\\\\thanks{.*}|\\\\author{\\\\textit{Author name(s) and repository URL anonymized for double-anonymous peer review}\\\\thanks{Zero-dependency verification suite provided as supplementary material (repository URL anonymized for double-anonymous peer review).}}|g' \
		        -e 's|available at \\\\url{https://github.com/hjoest/discrete_fundamental_physics}\\.|provided as supplementary material (repository URL anonymized for double-anonymous peer review).|g' \
		        -e 's|at \\\\url{https://github.com/hjoest/discrete_fundamental_physics}\\.|as supplementary material (repository URL anonymized for double-anonymous peer review).|g' \
		        -e 's|H.~Joest, \`\`Discrete|[Author(s) anonymized], \`\`Discrete|g' \
		        -e 's|H.~Joest, \`\`Numerical|[Author(s) anonymized], \`\`Numerical|g' \
		        -e 's|, \\\\href{https://doi.org/10.5281/zenodo.[0-9]*}{doi:10.5281/zenodo.[0-9]*}| [DOI anonymized for double-anonymous review]|g' \
	        /work/paper3.tex > /tmp/paper3_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper3_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper3_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper3_anonymous.tex && \
		    cat /tmp/paper3_anonymous.tex > /work/paper3_anonymous.tex && \
		    cat /tmp/paper3_anonymous.pdf > /work/paper3_anonymous.pdf"

docs/paper4_anonymous.pdf: docs/paper4.tex
	$(PODMAN_RUN) \
		-c "sed -e 's/pdfauthor={Holger Joest}/pdfauthor={}/g' \
		        -e 's|\\\\author{Holger Joest\\\\thanks{.*}|\\\\author{\\\\textit{Author name(s) and repository URL anonymized for double-anonymous peer review}\\\\thanks{Zero-dependency verification suite provided as supplementary material (repository URL anonymized for double-anonymous peer review).}}|g' \
		        -e 's|available at \\\\url{https://github.com/hjoest/discrete_fundamental_physics}\\.|provided as supplementary material (repository URL anonymized for double-anonymous peer review).|g' \
		        -e 's|at \\\\url{https://github.com/hjoest/discrete_fundamental_physics}\\.|as supplementary material (repository URL anonymized for double-anonymous peer review).|g' \
		        -e 's|H.~Joest, \`\`Discrete|[Author(s) anonymized], \`\`Discrete|g' \
		        -e 's|H.~Joest, \`\`Numerical|[Author(s) anonymized], \`\`Numerical|g' \
		        -e 's|H.~Joest, \`\`The Causal|[Author(s) anonymized], \`\`The Causal|g' \
		        -e 's|, \\\\href{https://doi.org/10.5281/zenodo.[0-9]*}{doi:10.5281/zenodo.[0-9]*}| [DOI anonymized for double-anonymous review]|g' \
		        /work/paper4.tex > /tmp/paper4_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper4_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper4_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper4_anonymous.tex && \
		    cat /tmp/paper4_anonymous.tex > /work/paper4_anonymous.tex && \
		    cat /tmp/paper4_anonymous.pdf > /work/paper4_anonymous.pdf"

docs/paper5_anonymous.pdf: docs/paper5.tex
	$(PODMAN_RUN) \
		-c "sed -e 's/pdfauthor={Holger Joest}/pdfauthor={}/g' \
		        -e 's|\\\\author{Holger Joest\\\\thanks{.*}|\\\\author{\\\\textit{Author name(s) and repository URL anonymized for double-anonymous peer review}\\\\thanks{Zero-dependency verification suite provided as supplementary material (repository URL anonymized for double-anonymous peer review).}}|g' \
		        -e 's|available at \\\\url{https://github.com/hjoest/discrete_fundamental_physics}\\.|provided as supplementary material (repository URL anonymized for double-anonymous peer review).|g' \
		        -e 's|\\\\url{https://github.com/hjoest/discrete_fundamental_physics}|[repository URL anonymized for double-anonymous review]|g' \
		        -e 's|H.~Joest, \`\`Discrete|[Author(s) anonymized], \`\`Discrete|g' \
		        -e 's|H.~Joest, \`\`Numerical|[Author(s) anonymized], \`\`Numerical|g' \
		        -e 's|H.~Joest, \`\`The Causal|[Author(s) anonymized], \`\`The Causal|g' \
		        -e 's|H.~Joest, \`\`The Seven|[Author(s) anonymized], \`\`The Seven|g' \
		        -e 's|, \\\\href{https://doi.org/10.5281/zenodo.[0-9]*}{doi:10.5281/zenodo.[0-9]*}| [DOI anonymized for double-anonymous review]|g' \
		        /work/paper5.tex > /tmp/paper5_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper5_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper5_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper5_anonymous.tex && \
		    cat /tmp/paper5_anonymous.tex > /work/paper5_anonymous.tex && \
		    cat /tmp/paper5_anonymous.pdf > /work/paper5_anonymous.pdf"

docs/paper6_anonymous.pdf: docs/paper6.tex
	$(PODMAN_RUN) \
		-c "sed -e 's/pdfauthor={Holger Joest}/pdfauthor={}/g' \
		        -e 's|\\\\author{Holger Joest\\\\thanks{.*}|\\\\author{\\\\textit{Author name(s) and repository URL anonymized for double-anonymous peer review}\\\\thanks{Zero-dependency verification suite provided as supplementary material (repository URL anonymized for double-anonymous peer review).}}|g' \
		        -e 's|available at \\\\url{https://github.com/hjoest/discrete_fundamental_physics}\\.|provided as supplementary material (repository URL anonymized for double-anonymous peer review).|g' \
		        -e 's|\\\\url{https://github.com/hjoest/discrete_fundamental_physics}|[repository URL anonymized for double-anonymous review]|g' \
		        -e 's|H.~Joest, \`\`Discrete|[Author(s) anonymized], \`\`Discrete|g' \
		        -e 's|H.~Joest, \`\`Numerical|[Author(s) anonymized], \`\`Numerical|g' \
		        -e 's|H.~Joest, \`\`The Causal|[Author(s) anonymized], \`\`The Causal|g' \
		        -e 's|H.~Joest, \`\`The Seven|[Author(s) anonymized], \`\`The Seven|g' \
		        -e 's|H.~Joest, \`\`Causal-Diamond|[Author(s) anonymized], \`\`Causal-Diamond|g' \
		        -e 's|, \\\\href{https://doi.org/10.5281/zenodo.[0-9]*}{doi:10.5281/zenodo.[0-9]*}| [DOI anonymized for double-anonymous review]|g' \
		        /work/paper6.tex > /tmp/paper6_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper6_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper6_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper6_anonymous.tex && \
		    cat /tmp/paper6_anonymous.tex > /work/paper6_anonymous.tex && \
		    cat /tmp/paper6_anonymous.pdf > /work/paper6_anonymous.pdf"

docs/paper7_anonymous.pdf: docs/paper7.tex
	$(PODMAN_RUN) \
		-c "sed -e 's/pdfauthor={Holger Joest}/pdfauthor={}/g' \
		        -e 's|\\\\author{Holger Joest\\\\thanks{.*}|\\\\author{\\\\textit{Author name(s) and repository URL anonymized for double-anonymous peer review}\\\\thanks{Zero-dependency verification suite provided as supplementary material (repository URL anonymized for double-anonymous peer review).}}|g' \
		        -e 's|available at \\\\url{https://github.com/hjoest/discrete_fundamental_physics}\\.|provided as supplementary material (repository URL anonymized for double-anonymous peer review).|g' \
		        -e 's|\\\\url{https://github.com/hjoest/discrete_fundamental_physics}|[repository URL anonymized for double-anonymous review]|g' \
		        -e 's|H.~Joest, \`\`Discrete|[Author(s) anonymized], \`\`Discrete|g' \
		        -e 's|H.~Joest, \`\`Numerical|[Author(s) anonymized], \`\`Numerical|g' \
		        -e 's|H.~Joest, \`\`The Causal|[Author(s) anonymized], \`\`The Causal|g' \
		        -e 's|H.~Joest, \`\`The Seven|[Author(s) anonymized], \`\`The Seven|g' \
		        -e 's|H.~Joest, \`\`Causal-Diamond|[Author(s) anonymized], \`\`Causal-Diamond|g' \
		        -e 's|, \\\\href{https://doi.org/10.5281/zenodo.[0-9]*}{doi:10.5281/zenodo.[0-9]*}| [DOI anonymized for double-anonymous review]|g' \
		        /work/paper7.tex > /tmp/paper7_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper7_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper7_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper7_anonymous.tex && \
		    cat /tmp/paper7_anonymous.tex > /work/paper7_anonymous.tex && \
		    cat /tmp/paper7_anonymous.pdf > /work/paper7_anonymous.pdf"

docs/paper8_anonymous.pdf: docs/paper8.tex
	$(PODMAN_RUN) \
		-c "sed -e 's/pdfauthor={Holger Joest}/pdfauthor={}/g' \
		        -e 's|\\\\author{Holger Joest\\\\thanks{.*}|\\\\author{\\\\textit{Author name(s) and repository URL anonymized for double-anonymous peer review}\\\\thanks{Zero-dependency verification suite provided as supplementary material (repository URL anonymized for double-anonymous peer review).}}|g' \
		        -e 's|available at \\\\url{https://github.com/hjoest/discrete_fundamental_physics}\\.|provided as supplementary material (repository URL anonymized for double-anonymous peer review).|g' \
		        -e 's|\\\\url{https://github.com/hjoest/discrete_fundamental_physics}|[repository URL anonymized for double-anonymous review]|g' \
		        -e 's|H.~Joest, \`\`Discrete|[Author(s) anonymized], \`\`Discrete|g' \
		        -e 's|H.~Joest, \`\`Numerical|[Author(s) anonymized], \`\`Numerical|g' \
		        -e 's|H.~Joest, \`\`The Causal|[Author(s) anonymized], \`\`The Causal|g' \
		        -e 's|H.~Joest, \`\`The Seven|[Author(s) anonymized], \`\`The Seven|g' \
		        -e 's|H.~Joest, \`\`Causal-Diamond|[Author(s) anonymized], \`\`Causal-Diamond|g' \
		        -e 's|H.~Joest, \`\`Non-Perturbative|[Author(s) anonymized], \`\`Non-Perturbative|g' \
		        -e 's|, \\\\href{https://doi.org/10.5281/zenodo.[0-9]*}{doi:10.5281/zenodo.[0-9]*}| [DOI anonymized for double-anonymous review]|g' \
		        /work/paper8.tex > /tmp/paper8_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper8_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper8_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper8_anonymous.tex && \
		    cat /tmp/paper8_anonymous.tex > /work/paper8_anonymous.tex && \
		    cat /tmp/paper8_anonymous.pdf > /work/paper8_anonymous.pdf"

docs/paper9_anonymous.pdf: docs/paper9.tex
	$(PODMAN_RUN) \
		-c "sed -e 's/pdfauthor={Holger Joest}/pdfauthor={}/g' \
		        -e 's|\\\\author{Holger Joest\\\\thanks{.*}|\\\\author{\\\\textit{Author name(s) and repository URL anonymized for double-anonymous peer review}\\\\thanks{Zero-dependency verification suite provided as supplementary material (repository URL anonymized for double-anonymous peer review).}}|g' \
		        -e 's|available at \\\\url{https://github.com/hjoest/discrete_fundamental_physics}\\.|provided as supplementary material (repository URL anonymized for double-anonymous peer review).|g' \
		        -e 's|\\\\url{https://github.com/hjoest/discrete_fundamental_physics}|[repository URL anonymized for double-anonymous review]|g' \
		        -e 's|H.~Joest, \`\`Discrete|[Author(s) anonymized], \`\`Discrete|g' \
		        -e 's|H.~Joest, \`\`Numerical|[Author(s) anonymized], \`\`Numerical|g' \
		        -e 's|H.~Joest, \`\`The Causal|[Author(s) anonymized], \`\`The Causal|g' \
		        -e 's|H.~Joest, \`\`The Seven|[Author(s) anonymized], \`\`The Seven|g' \
		        -e 's|H.~Joest, \`\`Causal-Diamond|[Author(s) anonymized], \`\`Causal-Diamond|g' \
		        -e 's|H.~Joest, \`\`Non-Perturbative|[Author(s) anonymized], \`\`Non-Perturbative|g' \
		        -e 's|, \\\\href{https://doi.org/10.5281/zenodo.[0-9]*}{doi:10.5281/zenodo.[0-9]*}| [DOI anonymized for double-anonymous review]|g' \
		        /work/paper9.tex > /tmp/paper9_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper9_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper9_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper9_anonymous.tex && \
		    cat /tmp/paper9_anonymous.tex > /work/paper9_anonymous.tex && \
		    cat /tmp/paper9_anonymous.pdf > /work/paper9_anonymous.pdf"

docs/paper10_anonymous.pdf: docs/paper10.tex
	$(PODMAN_RUN) \
		-c "sed -e 's/pdfauthor={Holger Joest}/pdfauthor={}/g' \
		        -e 's|\\\\author{Holger Joest\\\\thanks{.*}|\\\\author{\\\\textit{Author name(s) and repository URL anonymized for double-anonymous peer review}\\\\thanks{Zero-dependency verification suite provided as supplementary material (repository URL anonymized for double-anonymous peer review).}}|g' \
		        -e 's|available at \\\\url{https://github.com/hjoest/discrete_fundamental_physics}\\.|provided as supplementary material (repository URL anonymized for double-anonymous peer review).|g' \
		        -e 's|\\\\url{https://github.com/hjoest/discrete_fundamental_physics}|[repository URL anonymized for double-anonymous review]|g' \
		        -e 's|H.~Joest, \`\`Discrete|[Author(s) anonymized], \`\`Discrete|g' \
		        -e 's|H.~Joest, \`\`Numerical|[Author(s) anonymized], \`\`Numerical|g' \
		        -e 's|H.~Joest, \`\`The Causal|[Author(s) anonymized], \`\`The Causal|g' \
		        -e 's|H.~Joest, \`\`The Seven|[Author(s) anonymized], \`\`The Seven|g' \
		        -e 's|H.~Joest, \`\`Causal-Diamond|[Author(s) anonymized], \`\`Causal-Diamond|g' \
		        -e 's|H.~Joest, \`\`Non-Perturbative|[Author(s) anonymized], \`\`Non-Perturbative|g' \
		        -e 's|H.~Joest, \`\`Non-Supersymmetric|[Author(s) anonymized], \`\`Non-Supersymmetric|g' \
		        -e 's|, \\\\href{https://doi.org/10.5281/zenodo.[0-9]*}{doi:10.5281/zenodo.[0-9]*}| [DOI anonymized for double-anonymous review]|g' \
		        /work/paper10.tex > /tmp/paper10_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper10_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper10_anonymous.tex && \
		    pdflatex -interaction=nonstopmode paper10_anonymous.tex && \
		    cat /tmp/paper10_anonymous.tex > /work/paper10_anonymous.tex && \
		    cat /tmp/paper10_anonymous.pdf > /work/paper10_anonymous.pdf"

simulation:
	python3 run_simulation.py

mc4d:
	python3 run_paper7_4d_mc.py

test:
	python3 run_falsification.py
	node --test visualizer/*.test.js

test-js:
	node --test visualizer/*.test.js

PORT ?= 8000
serve:
	@echo "Serving visualizer at http://localhost:$(PORT)/index.html"
	python3 -m http.server $(PORT) --directory visualizer

scrutiny:
	python3 run_scrutiny.py

analysis:
	python3 run_analysis.py

lean-image:
	podman build -t $(LEAN_IMAGE) lean

lean-cache:
	$(LEAN_RUN) sh -c "lake update && lake exe cache get"

lean:
	$(LEAN_RUN) lake build

clean:
	rm -f docs/*.aux docs/*.log docs/*.out docs/*.toc docs/*_anonymous.pdf docs/*_anonymous.tex
