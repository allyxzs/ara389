# Makefile do ARA 389 — Aprendizagem estatística em Scilab.

.PHONY: build test demo grafico serve clean

build:
	./bin/ara389 --version

test:
	sh tests/testes.sh

demo:
	./bin/ara389 demo

grafico:
	./bin/ara389 grafico > assets/grafico.svg

serve:
	python3 src/web.py 3890

clean:
	rm -rf build
