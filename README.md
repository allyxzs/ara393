# ARA 393 — Sólitons em Hare

![logo](assets/logo.svg)

**A onda que não se desfaz**

![demo](assets/demo.gif)

Um canal de navegação com quebra-mar de blocos de pedra, bóias
vermelhas e uma onda solitária desenhada como gravura: na equação de
Korteweg–de Vries, a crista mais alta viaja mais rápido, alcança a
mais baixa, atravessa-a e sai inteira — só a fase muda. Todo o
núcleo matemático é escrito em **Hare**, a linguagem de sistemas
simples e explícita: FFT própria, evolução pseudo-espectral e
invariantes, sem biblioteca externa alguma.

![print](assets/print.png)

![gráfico](assets/grafico.svg)

## Perguntas e respostas

Convenção declarada em todo o agente: **u_t + u·u_x + u_xxx = 0**,
cuja onda solitária é u = A·sech²(k(x − c·t)), com k = √(A/12) e
**c = A/3**.

| Pergunta | Resposta |
|---|---|
| Sóliton de amplitude A=3: velocidade e largura? | c = A/3 = **1**; k = 0,5; FWHM = **3,525494** |
| E A=12? | c = **4**; k = 1; FWHM = **1,762747** — mais alta, mais rápida, mais estreita |
| Perfil de A=3 em x=1, 2, 4? | u(1) = **2,359343**, u(2) = **1,259923**, u(4) = **0,211952** |
| Invariantes de A=3? | massa M = **12**, momento P = **24**, energia H = **−7,2** |
| Invariantes de A=12? | M = **24**, P = **192**, H = **−230,4** |
| O rápido (A=12) alcança o lento (A=3): o que acontece? | as cristas entram em fusão (máximo **10,863768** em t=5,334) e os dois saem inteiros |
| Amplitudes depois da colisão (t=10)? | **11,999995** e **3,000000** — recuperadas |
| Deslocamento de fase do rápido? | **+1,098615**, contra ln 3 = 1,098612 da teoria |
| E do lento? | **−2,197223**, contra −2·ln 3 = −2,197225 |
| Massa/momento/energia na colisão? | 36,000000 → 36,000000; 216,000102 → 215,999965; −237,600204 → −237,599930 |
| Sem não-linearidade, o que faz um pacote de onda? | dispersa: ω(k) = −k³; o pacote σ=3, k₀=1 cai de máximo 1 para **0,780624** e a largura RMS cresce de 2,118963 para **7,267559** em t=2 |

## Como rodar

Requer a cadeia **Hare 0.26.3** (hare + harec + QBE 1.2), compilada
das fontes oficiais. O lançador procura, nesta ordem:
`$HARE_PREFIX`, `~/hare-ara393/prefix`, `./hare-prefix` e `hare` no
PATH; compila o núcleo para `build/ara393` quando preciso e executa
o binário nativo.

```sh
# compilar a cadeia oficial (uma vez), prefixo local:
PREFIX="$HOME/hare-ara393/prefix"; mkdir -p "$PREFIX/bin"
curl -sL -o qbe.tar.xz https://c9x.me/compile/release/qbe-1.2.tar.xz
curl -sL -o harec.tar.gz https://git.sr.ht/~sircmpwn/harec/archive/0.26.3.tar.gz
curl -sL -o hare.tar.gz https://git.sr.ht/~sircmpwn/hare/archive/0.26.3.tar.gz
tar xf qbe.tar.xz && tar xzf harec.tar.gz && tar xzf hare.tar.gz
make -C qbe-1.2 && make -C qbe-1.2 install PREFIX="$PREFIX"
export PATH="$PREFIX/bin:$PATH"
cd harec-0.26.3 && cp configs/linux.mk config.mk
sed -i "s|^PREFIX = .*|PREFIX = $PREFIX|" config.mk && make && make install
cd ../hare-0.26.3 && cp configs/linux.mk config.mk
sed -i "s|^PREFIX = .*|PREFIX = $PREFIX|" config.mk
sed -i "s|^SCDOC = .*|SCDOC = true|" config.mk   # scdoc é opcional (man pages)
make && make install
```

```sh
chmod +x bin/ara393
./bin/ara393 --version
./bin/ara393 demo
./bin/ara393 onda 12
./bin/ara393 colisao
make test
make serve   # http://127.0.0.1:3930
```

Saída real de `./bin/ara393 colisao`:

```text
Colisão elástica de dois sólitons (IFRK4 espectral, N=512, dt=0.002)
t = 0.000: rápido A = 12.000001 em x = -14.000000; lento A = 3.000000 em x = 2.000000
t = 5.334: cristas em fusão, máximo = 10.863768 em x = 8.437500
t = 10.000: rápido A = 11.999995 em x = 27.098615; lento A = 3.000000 em x = 9.802777
Amplitudes recuperadas: 12 -> 11.999995, 3 -> 3.000000
Deslocamento de fase do rápido: 1.098615 (teoria ln 3 = 1.098612)
Deslocamento de fase do lento: -2.197223 (teoria −2·ln 3 = -2.197225)
Massa 36.000000 -> 36.000000; momento 216.000102 -> 215.999965; energia -237.600204 -> -237.599930
Os sólitons atravessam um ao outro e saem inteiros: só a fase muda.
```

Saída real de `./bin/ara393 onda 12`:

```text
Onda solitária da KdV: u = A·sech²(k(x − c·t))
Convenção: u_t + u·u_x + u_xxx = 0, k = √(A/12), c = A/3
A = 12.000000
k = 1.000000   c = 4.000000   largura (FWHM) = 1.762747
Perfil: u(0) = 12.000000, u(1) = 5.039692, u(2) = 0.847810, u(4) = 0.016091
Massa   M = ∫u dx = 24.000000 (quadratura 24.000000)
Momento P = ∫u² dx = 192.000000 (quadratura 192.000000)
Energia H = ∫(u_x²/2 − u³/6) dx = -230.400000 (quadratura -230.400000)
Mais alta é mais rápida e mais estreita: c = A/3.
```

## Comandos

| Comando | O que faz |
|---|---|
| `--version` | `ARA 393 1.0.0` |
| `demo` | demonstração determinística completa (28 linhas) |
| `onda [A]` | onda solitária de amplitude A (padrão 3; A em (0, 30]) |
| `colisao` | colisão elástica A=12 × A=3, fases e invariantes |
| `invariantes` | massa, momento e energia: analítico, quadratura e evolução |
| `dispersao` | dispersão linear ω(k) = −k³ e pacote gaussiano |
| `grafico` | SVG dos três retratos da colisão (stdout) |
| `pagina` | página HTML do canal (stdout) |
| `api <rota> [A]` | JSON: `resumo`, `onda`, `colisao`, `invariantes`, `dispersao` |
| `testes` | 84 verificações internas em Hare |
| `ajuda` | ajuda |

## Web e API

`make serve` sobe um despachante Python mínimo em **127.0.0.1:3930**
(o núcleo é todo Hare; o despachante só repassa rotas, porque a
biblioteca padrão do Hare não traz um servidor HTTP pronto para este
uso). A página é a placa do canal: papel, tinta azul-marinho,
quebra-mar e bóias.

- `GET /` — página do canal
- `GET /grafico.svg` — os três retratos da colisão
- `GET /api/resumo`, `/api/colisao`, `/api/invariantes`,
  `/api/dispersao` — JSON
- `GET /api/onda?a=12` — JSON da onda (`a` em (0, 30]; fora disso, 400)
- rota desconhecida: 404; método diferente de GET: 405

Exemplo real de `GET /api/colisao`:

```json
{"rapido":{"amplitude_ini":12.000001,"x_ini":-14.000000,"amplitude_fim":11.999995,"x_fim":27.098615,"fase":1.098615,"fase_teoria":1.098612},"lento":{"amplitude_ini":3.000000,"x_ini":2.000000,"amplitude_fim":3.000000,"x_fim":9.802777,"fase":-2.197223,"fase_teoria":-2.197225},"max_meio":10.863768,"x_max_meio":8.437500,"massa_ini":36.000000,"massa_fim":36.000000,"momento_ini":216.000102,"momento_fim":215.999965,"energia_ini":-237.600204,"energia_fim":-237.599930}
```

## A matemática, bóia a bóia

**Bóia 1 — a onda solitária.** Procurando u(x − c·t) que decai no
infinito, a KdV integra para −cU + U²/2 + U'' = 0, cuja solução é
U = A·sech²(kξ) com A = 12k² e c = 4k² — ou seja, **c = A/3** e
k = √(A/12). Amplitude manda em tudo: dobrar A dobra a velocidade e
estreita a crista por √2.

**Bóia 2 — invariantes.** A KdV conserva infinitas quantidades; as
três primeiras são massa M = ∫u dx = 2A/k, momento P = ∫u² dx =
4A²/(3k) e energia (hamiltoniano) H = ∫(u_x²/2 − u³/6) dx. Para
A=3: 12, 24 e −7,2; para A=12: 24, 192 e −230,4. O agente confere
cada uma por quadratura do perfil e pela evolução numérica.

**Bóia 3 — a colisão.** O rápido (A=12, c=4) parte de x=−14, o lento
(A=3, c=1) de x=2. A evolução pseudo-espectral (N=512, dt=0,002,
fator integrante IFRK4, regra dos 2/3) mostra as cristas se fundindo
em t≈5,334 com máximo 10,863768 — menos que a soma 15, porque a
interação não é linear — e saindo com amplitudes 11,999995 e
3,000000. O único rastro é a fase: o rápido adianta ln 3, o lento
atrasa 2·ln 3, exatamente o que prevê a teoria de espalhamento
inverso para κ₁=1 e κ₂=0,5.

**Bóia 4 — dispersão.** Sem o termo u·u_x, cada componente de Fourier
viaja à sua velocidade: ω(k) = −k³, v_fase = −k², v_grupo = −3k².
Um pacote gaussiano (σ=3, k₀=1) se desfaz: máximo 1 → 0,780624 e
largura RMS 2,118963 → 7,267559 em t=2, com centro andando a
≈v_grupo. O sóliton é o equilíbrio exato entre esse espalhamento e o
empinamento não-linear.

## Testes

```sh
make test
```

84 verificações internas em Hare (relação c=A/3, invariantes
analíticos e por quadratura, EDO da onda viajante, FFT/Parseval/
derivada espectral, sóliton único evoluído, colisão com fases ln 3,
pacote dispersivo, gráfico/página/API) e testes de integração em
shell, incluindo o `grafico.svg` byte-idêntico ao gerado pelo núcleo.

## Estrutura

```text
bin/ara393            lançador (localiza a cadeia Hare e compila o núcleo)
src/main.ha           núcleo completo em Hare
src/web.py            despachante web mínimo (127.0.0.1:3930)
tests/testes.sh       integração
tools/make_gifs.py    gera demo.gif e print.png da demo real
assets/               logo.svg, grafico.svg, demo.gif, print.png
```

## Ressalvas honestas

- A condição inicial da colisão é a **soma** dos dois perfis sech²
  bem separados (caudas sobrepostas abaixo de 10⁻⁶), não a solução
  exata de dois sólitons via função τ; a radiação emitida é
  desprezível nas casas mostradas, como confirmam amplitudes e fases.
- O domínio é periódico (x em [−45, 45), N=512): as caudas nas bordas
  ficam abaixo de 10⁻¹² no intervalo simulado, mas simulações muito
  mais longas veriam a onda reentrar pelo outro lado do canal.
- O retrato do meio é o máximo na grade em t=5,334 (passo 2667),
  instante próximo ao encontro dos centros livres (t=16/3≈5,333);
  nesse momento a crista rápida ainda carrega um ombro da lenta —
  a fusão completa é breve e o máximo fundido (10,863768) fica bem
  abaixo da soma linear das amplitudes (15).
- A primeira invocação compila o núcleo com a cadeia Hare (alguns
  segundos); depois o lançador executa o binário em `build/` e só
  recompila se `src/main.ha` mudar. Comandos com evolução
  (`demo`, `colisao`, `grafico`, `pagina`, `testes`) rodam 5.000
  passos IFRK4 e levam alguns segundos.
- Hare ainda não chegou à versão 1.0; o agente foi construído e
  testado com a 0.26.3 oficial. A barra de linguagens do GitHub
  reconhece Hare (extensão `.ha`).

## Licença

MIT © 2026 allyxzs. Veja [LICENSE](LICENSE).
