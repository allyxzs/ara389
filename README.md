# ARA 389 — Aprendizagem estatística em Scilab

![logo](assets/logo.svg)

**Generalizar é o espécime raro**

![demo](assets/demo.gif)

Um caderno de campo de naturalista: cada classe de hipóteses é um
espécime coletado, etiquetado e medido — dimensão VC, limites PAC,
complexidade de Rademacher, kernels, margem SVM e a decomposição
viés-variância. Todo o núcleo matemático é escrito em **Scilab**, a
linguagem numérica de matrizes: contagem exaustiva de rotulações,
autovalores da matriz de Gram e simulações com semente fixa, tudo
determinístico.

![print](assets/print.png)

![gráfico](assets/grafico.svg)

## Perguntas e respostas

| Pergunta | Resposta |
|---|---|
| Dimensão VC dos intervalos na reta? | **2** — 3 pontos geram só 7 das 8 rotulações |
| E dos retângulos no plano? | **4** — o losango de 4 pontos gera 16 rotulações; com o centro, 21 de 32 |
| Semiplanos em R^d? | VC = **d + 1** (d=2 → 3, d=9 → 10) |
| Lema de Sauer, d=4, m=6? | Π(m) ≤ **57**, contra 64 rotulações possíveis |
| PAC realizável, \|H\|=1024, ε=δ=0,05? | m ≥ **199** exemplos |
| PAC realizável, VC=4, ε=δ=0,05? | m ≥ **369** exemplos |
| Hoeffding: média a ±0,05 com δ=0,05? | m ≥ **738**; com m=1000, P(desvio) ≤ **0,013476** |
| Folga de Vapnik (d=4) com m=1000? | **0,182320** (m=100 → 0,490205; m=10000 → 0,065154) |
| Rademacher empírico dos intervalos, m=6? | **0,739583** (exato, enumerando os 64 sinais) |
| Rademacher da classe linear (R=2, m=100)? | limite **0,2**; Monte Carlo **0,177316** |
| Kernel RBF γ=0,5 entre (1,0) e (0,1)? | exp(−1) = **0,367879** |
| Gram RBF de (0,0),(1,0),(0,1) é PSD? | sim: autovalores **0,306675**, 0,632121, 2,061204 |
| Margem SVM do exemplo didático? | w=(1/3,1/3), b=−1, largura 2/‖w‖ = **4,242641** |
| Viés-variância: melhor grau (0,1,3,5,9)? | grau **3**: total **0,111982** (grau 0: 0,799725; grau 9: 0,141322) |

## Como rodar

Requer o Scilab (testado com o 2024.0.0 do Ubuntu 24.04, pacote
`scilab-cli`). O lançador procura, nesta ordem: `$SCILAB_BIN`,
`~/scilab-ara389` (extração local dos .deb ou tarball oficial),
`./scilab` e `scilab-cli`/`scilab` no PATH. Os argumentos chegam ao
núcleo pela variável `ARA389_ARGS`, porque o modo console do Scilab
(`-nwni`) não expõe argv de forma portável.

```sh
chmod +x bin/ara389
./bin/ara389 --version
./bin/ara389 demo
./bin/ara389 pac 1000
make test
make serve   # http://127.0.0.1:3890
```

Saída real de `./bin/ara389 vc`:

```text
ESPÉCIME 1 — Dimensão VC: quantos pontos a classe despedaça
Limiares na reta (x >= t): VC = 1
Intervalos na reta: VC = 2 (3 pontos geram só 7 de 8 rotulações)
Retângulos no plano: VC = 4 (losango de 4 pontos: 16 rotulações; + centro: 21 de 32)
Semiplanos em R^d: VC = d + 1 (d=2 -> 3, d=9 -> 10)
Crescimento dos intervalos Pi(m)=m(m+1)/2+1: m=4 -> 11, m=6 -> 22
Lema de Sauer, d=2, m=5: Pi(m) <= 16 (contra 32 rotulações possíveis)
Lema de Sauer, d=4, m=6: Pi(m) <= 57 (contra 64)
Lema de Sauer, d=10, m=20: Pi(m) <= 616666 (contra 1048576)
```

Saída real de `./bin/ara389 svm`:

```text
ESPÉCIME 5 — Margem SVM (didática, margem rígida)
Positivos (3,3),(4,2); negativos (0,0),(1,-1)
Solução: w=(0.333333, 0.333333), b=-1.000000, ||w||=0.471405
  ponto (3,3) y=+1: f=+1.000000, y*f=1.000000, hinge=0.000000
  ponto (4,2) y=+1: f=+1.000000, y*f=1.000000, hinge=0.000000
  ponto (0,0) y=-1: f=-1.000000, y*f=1.000000, hinge=0.000000
  ponto (1,-1) y=-1: f=-1.000000, y*f=1.000000, hinge=0.000000
Largura da margem 2/||w|| = 4.242641 (os 4 pontos são vetores de suporte)
Perceptron (ordem fixa): 3 correções até separar, w=(2,4), b=-1
Hinge de um erro confiante (y=1, f=-0.5): 1.500000
```

## Comandos

| Comando | O que faz |
|---|---|
| `--version` | `ARA 389 1.0.0` |
| `demo` | demonstração determinística completa (54 linhas) |
| `vc` | dimensão VC, contagem de rotulações e lema de Sauer |
| `pac [m]` | limites PAC/Hoeffding e folgas (m padrão 1000) |
| `rademacher` | Rademacher exato (intervalos) e Monte Carlo (linear) |
| `kernels` | kernels linear, polinomial e RBF; Gram e XOR |
| `svm` | margem SVM didática, hinge e perceptron |
| `vies` | viés-variância por grau polinomial |
| `grafico` | SVG da folga de generalização (stdout) |
| `pagina` | página HTML do caderno de campo (stdout) |
| `api <rota> [m]` | JSON: `resumo`, `vc`, `pac`, `rademacher`, `kernels`, `svm`, `vies` |
| `testes` | 67 verificações internas em Scilab |
| `ajuda` | ajuda |

## Web e API

`make serve` sobe um despachante Python mínimo em **127.0.0.1:3890**
(o núcleo é todo Scilab; o despachante só repassa rotas, porque o
Scilab em modo console não expõe um servidor HTTP). A página é o
caderno de campo: papel pautado, margem vermelha, etiquetas de
espécime e desenhos à mão.

- `GET /` — página do caderno
- `GET /api/resumo`, `/api/vc`, `/api/rademacher`, `/api/kernels`,
  `/api/svm`, `/api/vies` — JSON
- `GET /api/pac?n=1000` — JSON com as folgas para `n` exemplos
  (`n` de 10 a 100000; fora disso, 400)
- rota desconhecida: 404; método diferente de GET: 405

Exemplo real de `GET /api/pac?n=1000`:

```json
{"eps":0.05,"delta":0.05,"pac_finito_1024":199,"pac_vc_d4":369,"hoeffding_m":738,"m":1000,"folga_vapnik_d4":0.182320,"folga_agnostica_d4":0.128919}
```

## A matemática, espécime a espécime

**Espécime 1 — dimensão VC.** Uma classe despedaça m pontos se
realiza as 2^m rotulações. Intervalos na reta despedaçam 2 pontos,
mas não 3: a rotulação 101 é impossível, e Π(m) = m(m+1)/2 + 1.
Retângulos alinhados aos eixos têm VC = 4 — o losango
(0,1),(1,2),(2,1),(1,0) é despedaçado (16 rotulações por enumeração
exaustiva no núcleo), mas juntar o centro (1,1) dá só 21 de 32: o
centro dentro do retângulo força os vizinhos. O lema de Sauer amarra
o crescimento: Π(m) ≤ Σ_{i=0}^{d} C(m,i), polinomial em m quando
d é finito — é isso que torna a aprendizagem possível.

**Espécime 2 — PAC.** No caso realizável, classe finita pede
m ≥ (ln|H| + ln(1/δ))/ε; com VC = d, a forma didática usada aqui é
m ≥ (d ln(2/ε) + ln(2/δ))/ε. Hoeffding controla uma média isolada:
P(|média − μ| ≥ ε) ≤ 2exp(−2mε²). A folga de Vapnik,
√((d(ln(2m/d)+1) + ln(4/δ))/m), é o preço de trocar o erro
verdadeiro pelo erro empírico: cai como √(d/m).

**Espécime 3 — Rademacher.** R_emp mede quanto a classe consegue
acompanhar sinais aleatórios puros. Para os intervalos sobre 6
pontos o núcleo enumera os 64 vetores de sinais e as 22 rotulações:
0,739583 — classe pequena, mas m também é pequeno. Para a classe
linear ‖w‖ ≤ 1 com ‖x‖ ≤ R, R_emp ≤ R/√m; o Monte Carlo
determinístico (2000 sinais) dá 0,177316 contra o limite 0,2.

**Espécime 4 — kernels.** Um kernel é um produto interno em outro
espaço, sem visitar o espaço: linear, polinomial (1 + x·z)² e RBF
exp(−γ‖x−z‖²). A matriz de Gram precisa ser PSD — os autovalores
confirmam. O XOR, inseparável no plano, separa com o termo x₁x₂ do
kernel polinomial de grau 2.

**Espécime 5 — margem.** No exemplo, a fronteira x + y = 3 separa
com folga: w = (1/3, 1/3), b = −1, os quatro pontos sobre as margens
(y·f = 1, hinge zero) e largura 2/‖w‖ = 4,242641. Margem larga é
complexidade efetiva pequena — é o que a teoria de Rademacher
premia. O perceptron, em ordem fixa, separa com 3 correções, mas sem
garantia de margem máxima.

**Espécime 6 — viés-variância.** Ajustando polinômios a
f(x) = sin(2x) com ruído σ = 0,3 (300 repetições, semente fixa), o
erro esperado em x₀ = 0,5 se decompõe em viés² + variância + σ².
Grau 0: viés² = 0,703302. Grau 9: variância = 0,051295. Grau 3
equilibra: total 0,111982, perto do piso de ruído 0,09.

## Testes

```sh
make test
```

67 verificações internas em Scilab (âncoras: Sauer d=10/m=20 =
616666, PAC 199/369, Hoeffding 738, Rademacher exato 0,739583,
kernel RBF exp(−1), autovalores da Gram, margem 4,242641,
decomposição viés-variância e determinismo do gerador) mais testes
de integração em shell: comandos, API, demo determinística por MD5 e
`grafico.svg` byte a byte igual ao gerado pelo núcleo.

## Ressalvas

- As constantes dos limites PAC/VC são as formas didáticas usuais
  (constante 1 onde a literatura põe constantes absolutas); servem
  para comparar ordens de grandeza, não como garantia apertada.
- A SVM é didática: solução analítica de um exemplo separável, sem
  otimizador QP nem margem suave (a hinge aparece só como medida).
- As simulações usam um gerador Park-Miller próprio com semente 389:
  determinísticas entre execuções e versões do Scilab, mas são
  Monte Carlo — os valores têm erro de simulação.
- O despachante web é Python porque o Scilab em modo console não
  expõe HTTP; ele só repassa rotas para o núcleo Scilab e escuta em
  127.0.0.1.

## Licença

MIT — veja [LICENSE](LICENSE).
