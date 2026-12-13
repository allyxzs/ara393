#!/bin/sh
# Testes de integração do ARA 393.
set -eu
cd "$(dirname "$0")/.."
mkdir -p build
falhas=0
total=0
conferir() {
    total=$((total + 1))
    if [ "$1" = "$2" ]; then
        :
    else
        falhas=$((falhas + 1))
        echo "FALHOU: $3 (esperado [$2], obtido [$1])"
    fi
}
contem() {
    total=$((total + 1))
    case "$1" in
        *"$2"*) : ;;
        *) falhas=$((falhas + 1)); echo "FALHOU: $3 não contém [$2]" ;;
    esac
}

conferir "$(./bin/ara393 --version)" "ARA 393 1.0.0" "versão"
demo=$(./bin/ara393 demo)
contem "$demo" "c = A/3" "demo convenção"
contem "$demo" "A = 12.00: k = 1.000000, c = 4.000000" "demo onda rápida"
contem "$demo" "M = 12.000000, P = 24.000000, H = -7.200000" "demo invariantes A=3"
contem "$demo" "Amplitudes recuperadas: 12 -> 11.999995, 3 -> 3.000000" "demo amplitudes"
contem "$demo" "Fase do rápido: 1.098615 (teoria ln 3 = 1.098612)" "demo fase rápido"
contem "$demo" "Fase do lento: -2.197223" "demo fase lento"
contem "$demo" "máximo 1.000000 -> 0.780624" "demo dispersão"
contem "$(./bin/ara393 onda 12)" "k = 1.000000   c = 4.000000" "onda 12"
contem "$(./bin/ara393 onda)" "A = 3.000000" "onda padrão"
contem "$(./bin/ara393 colisao)" "cristas em fusão, máximo = 10.863768" "colisão meio"
contem "$(./bin/ara393 invariantes)" "Soma analítica dos dois: M = 36.000000" "invariantes"
contem "$(./bin/ara393 dispersao)" "v_grupo = -3.000000" "dispersão"
contem "$(./bin/ara393 api resumo)" '"linguagem":"Hare"' "api resumo"
contem "$(./bin/ara393 api onda 12)" '"c":4.000000' "api onda"
contem "$(./bin/ara393 api dispersao)" '"max_fim":0.780624' "api dispersão"
contem "$(./bin/ara393 pagina)" "CANAL DE NAVEGAÇÃO" "página"
contem "$(./bin/ara393 ajuda)" "grafico" "ajuda"

# amplitude fora do intervalo deve falhar com código 2
total=$((total + 1))
if ./bin/ara393 onda 99 >/dev/null 2>&1; then
    falhas=$((falhas + 1)); echo "FALHOU: onda 99 deveria falhar"
fi

# grafico.svg gerado pelo núcleo deve ser byte-idêntico ao versionado
./bin/ara393 grafico > build/grafico-teste.svg
total=$((total + 1))
if ! cmp -s build/grafico-teste.svg assets/grafico.svg; then
    falhas=$((falhas + 1)); echo "FALHOU: grafico.svg difere do gerado"
fi

# testes internos em Hare (84 verificações)
./bin/ara393 testes > build/testes-teste.txt
contem "$(cat build/testes-teste.txt)" "84/84" "testes Hare"

echo "Integração: $((total - falhas))/$total passaram"
[ "$falhas" -eq 0 ]
