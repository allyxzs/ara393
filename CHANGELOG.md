# Changelog

## 1.0.0 — 2026-12-13

- Primeira versão do ARA 393, agente de sólitons em Hare.
- Equação de Korteweg–de Vries na convenção declarada
  u_t + u·u_x + u_xxx = 0: onda solitária A·sech²(k(x − c·t)),
  com k = √(A/12) e c = A/3.
- Colisão elástica de dois sólitons (A=12 alcança A=3) por evolução
  pseudo-espectral IFRK4 com FFT própria em Hare: amplitudes
  recuperadas e deslocamento de fase ln 3 / −2·ln 3 conferidos.
- Invariantes massa, momento e energia analíticos, por quadratura e
  conservados na evolução numérica.
- Dispersão linear ω(k) = −k³ e pacote gaussiano que se desfaz.
- CLI, página em estilo de canal de navegação com quebra-mar e API
  JSON em 127.0.0.1:3930.
- 84 verificações internas em Hare e testes de integração.
