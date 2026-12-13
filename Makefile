# Makefile do ARA 393 — Sólitons em Hare.

.PHONY: build test demo grafico serve clean

build:
	./bin/ara393 --version

test:
	sh tests/testes.sh

demo:
	./bin/ara393 demo

grafico:
	./bin/ara393 grafico > assets/grafico.svg

serve:
	python3 src/web.py 3930

clean:
	rm -rf build
