// ARA 389 — Aprendizagem estatística em Scilab.
// Caderno de campo de naturalista: cada classe de hipóteses é um
// espécime coletado, etiquetado e medido — dimensão VC, limites PAC,
// complexidade de Rademacher, kernels, margem SVM e viés-variância.
// Todo o núcleo matemático vive neste arquivo .sce; o despachante web
// (src/web.py) só repassa rotas para este programa.
//
// Argumentos: o lançador bin/ara389 passa os argumentos do terminal na
// variável de ambiente ARA389_ARGS, separados por "|", porque o modo
// console do Scilab (-nwni) não expõe argv de forma portável.

global ESTADO PASSOU TOTAL
ESTADO = 389
PASSOU = 0
TOTAL = 0

// ---------- gerador determinístico (Park-Miller) ----------
// estado <- 48271 * estado mod 2147483647; produto < 2^53, exato em double.
function u = rnd()
    global ESTADO
    ESTADO = modulo(48271 * ESTADO, 2147483647)
    u = ESTADO / 2147483647
endfunction

function z = gauss()
    u1 = rnd()
    u2 = rnd()
    z = sqrt(-2 * log(u1)) * cos(2 * %pi * u2)
endfunction

function semear(s)
    global ESTADO
    ESTADO = s
endfunction

// Multiplicação modular exata em double (a, b < 2147483647), vetorizada:
// reparte b em 15 bits para os produtos parciais ficarem abaixo de 2^53.
function r = modmul(a, b)
    M = 2147483647
    hi = floor(b / 32768)
    lo = b - hi * 32768
    r = modulo(modulo(a .* hi, M) * 32768 + a .* lo, M)
endfunction

// n uniformes de uma vez, na mesma sequência de n chamadas a rnd():
// estado_k = 48271^k * estado_0 mod M, por exponenciação binária.
function u = uniformes(n)
    global ESTADO
    M = 2147483647
    expoentes = 1:n
    potencias = ones(1, n)
    base = 48271
    e = expoentes
    while max(e) > 0
        impares = find(modulo(e, 2) == 1)
        if ~isempty(impares) then
            potencias(impares) = modmul(potencias(impares), base)
        end
        e = floor(e / 2)
        if max(e) > 0 then
            base = modmul(base, base)
        end
    end
    estados = modmul(ESTADO, potencias)
    ESTADO = estados(n)
    u = estados / M
endfunction

// ---------- combinatória e dimensão VC ----------
function c = escolhe(n, k)
    if k < 0 | k > n then
        c = 0
        return
    end
    k = min(k, n - k)
    c = 1
    for i = 1:k
        c = c * (n - k + i) / i
    end
endfunction

// Lema de Sauer: Pi_H(m) <= soma_{i=0}^{d} C(m,i), d = dimensão VC.
function s = sauer(d, m)
    s = 0
    for i = 0:d
        s = s + escolhe(m, i)
    end
endfunction

// Intervalos na reta: Pi(m) = m(m+1)/2 + 1 (inclui o vazio).
function p = crescimento_intervalos(m)
    p = m * (m + 1) / 2 + 1
endfunction

// Conta rotulações distintas de retângulos alinhados aos eixos sobre
// os pontos dados (linhas de P), por enumeração exaustiva.
function n = rotulacoes_retangulos(P)
    xs = unique(P(:, 1))'
    ys = unique(P(:, 2))'
    // intervalos candidatos: vazio + [a,b] com a,b coordenadas dos pontos
    Ix = [1e9, -1e9]
    for i = 1:length(xs)
        for j = i:length(xs)
            Ix = [Ix; xs(i), xs(j)]
        end
    end
    Iy = [1e9, -1e9]
    for i = 1:length(ys)
        for j = i:length(ys)
            Iy = [Iy; ys(i), ys(j)]
        end
    end
    chaves = []
    for a = 1:size(Ix, "r")
        for b = 1:size(Iy, "r")
            chave = ""
            for i = 1:size(P, "r")
                dentro = (P(i, 1) >= Ix(a, 1) & P(i, 1) <= Ix(a, 2) & ..
                          P(i, 2) >= Iy(b, 1) & P(i, 2) <= Iy(b, 2))
                if dentro then
                    chave = chave + "1"
                else
                    chave = chave + "0"
                end
            end
            if isempty(find(chaves == chave)) then
                chaves = [chaves; chave]
            end
        end
    end
    n = size(chaves, "*")
endfunction

// ---------- PAC, Hoeffding e limites de generalização ----------
// Classe finita, caso realizável: m >= (ln|H| + ln(1/delta)) / eps.
function m = pac_finito(card, eps, delta)
    m = ceil((log(card) + log(1 / delta)) / eps)
endfunction

// Classe com VC = d, caso realizável (forma didática com constantes 1):
// m >= (d ln(2/eps) + ln(2/delta)) / eps.
function m = pac_vc(d, eps, delta)
    m = ceil((d * log(2 / eps) + log(2 / delta)) / eps)
endfunction

// Hoeffding: P(|média - mu| >= eps) <= 2 exp(-2 m eps^2).
function p = hoeffding_limite(m, eps)
    p = 2 * exp(-2 * m * eps ^ 2)
endfunction

function m = hoeffding_m(eps, delta)
    m = ceil(log(2 / delta) / (2 * eps ^ 2))
endfunction

// Folga de Vapnik (forma clássica): com prob. >= 1-delta,
// R(h) <= R_emp(h) + sqrt((d (ln(2m/d) + 1) + ln(4/delta)) / m).
function g = folga_vapnik(d, m, delta)
    g = sqrt((d * (log(2 * m / d) + 1) + log(4 / delta)) / m)
endfunction

// Folga agnóstica (forma didática):
// sqrt((d ln(2 e m / d) + ln(4/delta)) / (2m)).
function g = folga_agnostica(d, m, delta)
    g = sqrt((d * log(2 * %e * m / d) + log(4 / delta)) / (2 * m))
endfunction

// ---------- Rademacher ----------
// Classe linear {x -> w.x : ||w|| <= 1}, ||x_i|| <= R:
// R_emp <= R / sqrt(m).
function r = rademacher_linear_limite(R, m)
    r = R / sqrt(m)
endfunction

// Rademacher empírico EXATO da classe dos intervalos sobre m pontos
// (rótulos +-1), enumerando os 2^m vetores de sinais.
function r = rademacher_intervalos(m)
    rotulos = -ones(1, m)
    for a = 1:m
        for b = a:m
            linha = -ones(1, m)
            linha(a:b) = 1
            rotulos = [rotulos; linha]
        end
    end
    total = 0
    for s = 0:(2 ^ m - 1)
        sigma = zeros(1, m)
        resto = s
        for i = 1:m
            if modulo(resto, 2) == 1 then
                sigma(i) = 1
            else
                sigma(i) = -1
            end
            resto = floor(resto / 2)
        end
        melhor = -1e9
        for h = 1:size(rotulos, "r")
            v = sum(sigma .* rotulos(h, :)) / m
            if v > melhor then
                melhor = v
            end
        end
        total = total + melhor
    end
    r = total / (2 ^ m)
endfunction

// Rademacher empírico Monte Carlo da classe linear (||w|| <= 1):
// E_sigma sup_w (1/m) soma sigma_i w.x_i = (1/m) E ||soma sigma_i x_i||.
function r = rademacher_linear_mc(m, R, sorteios)
    semear(389)
    X = zeros(m, 2)
    for i = 1:m
        v = [gauss(), gauss()]
        X(i, :) = R * v / norm(v)
    end
    // sinais em bloco (mesma sequência do gerador, vetorizada)
    u = uniformes(sorteios * m)
    sinais = matrix(1 - 2 * bool2s(u >= 0.5), m, sorteios)'
    somas = sinais * X
    normas = sqrt(sum(somas .^ 2, "c"))
    r = mean(normas) / m
endfunction

// ---------- kernels ----------
function k = kernel_linear(x, z)
    k = x * z'
endfunction

function k = kernel_polinomial(x, z, grau)
    k = (1 + x * z') ^ grau
endfunction

function k = kernel_rbf(x, z, gama)
    d = x - z
    k = exp(-gama * (d * d'))
endfunction

function K = gram_rbf(P, gama)
    n = size(P, "r")
    K = zeros(n, n)
    for i = 1:n
        for j = 1:n
            K(i, j) = kernel_rbf(P(i, :), P(j, :), gama)
        end
    end
endfunction

// ---------- SVM didática (margem rígida, solução analítica) ----------
// Positivos (3,3),(4,2); negativos (0,0),(1,-1).
// w = (1/3,1/3), b = -1: y_i (w.x_i + b) = 1 nos quatro pontos.
function [P, y] = dados_svm()
    P = [3, 3; 4, 2; 0, 0; 1, -1]
    y = [1; 1; -1; -1]
endfunction

function perda = hinge(y, f)
    perda = max(0, 1 - y * f)
endfunction

// Perceptron determinístico (ordem fixa) sobre os dados do SVM.
function [w, b, erros] = perceptron()
    [P, y] = dados_svm()
    w = [0, 0]
    b = 0
    erros = 0
    for epoca = 1:100
        errou = %f
        for i = 1:4
            if y(i) * (w * P(i, :)' + b) <= 0 then
                w = w + y(i) * P(i, :)
                b = b + y(i)
                erros = erros + 1
                errou = %t
            end
        end
        if ~errou then
            break
        end
    end
endfunction

// ---------- viés-variância ----------
// f(x) = sin(2x), x em grade fixa de 15 pontos em [-1,1], ruído
// gaussiano sigma = 0.3, ajuste polinomial de vários graus, previsão
// em x0 = 0.5 repetida com sementes do gerador próprio.
// Devolve linhas [grau, viés^2, variância, viés^2+var+sigma^2].
function T = vies_variancia(repeticoes)
    semear(389)
    x = linspace(-1, 1, 15)'
    f = sin(2 * x)
    x0 = 0.5
    f0 = sin(2 * x0)
    sigma = 0.3
    graus = [0, 1, 3, 5, 9]
    previsoes = zeros(repeticoes, length(graus))
    for r = 1:repeticoes
        ruido = zeros(15, 1)
        for i = 1:15
            ruido(i) = sigma * gauss()
        end
        y = f + ruido
        for g = 1:length(graus)
            grau = graus(g)
            V = zeros(15, grau + 1)
            for j = 1:(grau + 1)
                V(:, j) = x .^ (j - 1)
            end
            coef = V \ y
            pred = 0
            for j = 1:(grau + 1)
                pred = pred + coef(j) * x0 ^ (j - 1)
            end
            previsoes(r, g) = pred
        end
    end
    T = zeros(length(graus), 4)
    for g = 1:length(graus)
        media = mean(previsoes(:, g))
        vies2 = (media - f0) ^ 2
        variancia = mean((previsoes(:, g) - media) .^ 2)
        T(g, :) = [graus(g), vies2, variancia, vies2 + variancia + sigma ^ 2]
    end
endfunction

// ---------- seções de saída ----------
function secao_vc()
    losango = [0, 1; 1, 2; 2, 1; 1, 0]
    mprintf("ESPÉCIME 1 — Dimensão VC: quantos pontos a classe despedaça\n")
    mprintf("Limiares na reta (x >= t): VC = 1\n")
    mprintf("Intervalos na reta: VC = 2 (3 pontos geram só %d de 8 rotulações)\n", ..
        crescimento_intervalos(3))
    mprintf("Retângulos no plano: VC = 4 (losango de 4 pontos: %d rotulações; + centro: %d de 32)\n", ..
        rotulacoes_retangulos(losango), ..
        rotulacoes_retangulos([losango; 1, 1]))
    mprintf("Semiplanos em R^d: VC = d + 1 (d=2 -> 3, d=9 -> 10)\n")
    mprintf("Crescimento dos intervalos Pi(m)=m(m+1)/2+1: m=4 -> %d, m=6 -> %d\n", ..
        crescimento_intervalos(4), crescimento_intervalos(6))
    mprintf("Lema de Sauer, d=2, m=5: Pi(m) <= %d (contra 32 rotulações possíveis)\n", sauer(2, 5))
    mprintf("Lema de Sauer, d=4, m=6: Pi(m) <= %d (contra 64)\n", sauer(4, 6))
    mprintf("Lema de Sauer, d=10, m=20: Pi(m) <= %d (contra 1048576)\n", sauer(10, 20))
endfunction

function secao_pac(m)
    mprintf("ESPÉCIME 2 — PAC: quantos exemplos bastam (eps=0.05, delta=0.05)\n")
    mprintf("Classe finita |H|=1024, realizável: m >= %d\n", pac_finito(1024, 0.05, 0.05))
    mprintf("Classe com VC=4, realizável: m >= %d\n", pac_vc(4, 0.05, 0.05))
    mprintf("Hoeffding: estimar uma média a +-0.05 pede m >= %d\n", hoeffding_m(0.05, 0.05))
    mprintf("Hoeffding com m=1000: P(desvio >= 0.05) <= %.6f\n", hoeffding_limite(1000, 0.05))
    mprintf("Folga de Vapnik (d=4): m=100 -> %.6f, m=1000 -> %.6f, m=10000 -> %.6f\n", ..
        folga_vapnik(4, 100, 0.05), folga_vapnik(4, 1000, 0.05), ..
        folga_vapnik(4, 10000, 0.05))
    mprintf("Folga agnóstica (d=4, m=%d): %.6f\n", m, folga_agnostica(4, m, 0.05))
    mprintf("Leitura: a folga cai como sqrt(d/m); quadruplicar m corta a folga ~pela metade.\n")
endfunction

function secao_rademacher()
    mprintf("ESPÉCIME 3 — Rademacher: a classe acompanha ruído puro?\n")
    mprintf("Intervalos sobre 6 pontos (exato, 64 sinais): R_emp = %.6f\n", ..
        rademacher_intervalos(6))
    mprintf("Classe linear ||w||<=1, ||x||<=2, m=100: limite R/sqrt(m) = %.6f\n", ..
        rademacher_linear_limite(2, 100))
    mprintf("Classe linear, Monte Carlo (2000 sinais, semente 389): R_emp = %.6f\n", ..
        rademacher_linear_mc(100, 2, 2000))
    mprintf("Leitura: R_emp pequeno = a classe não decora ruído; generaliza.\n")
endfunction

function secao_kernels()
    P = [0, 0; 1, 0; 0, 1]
    K = gram_rbf(P, 0.5)
    autovalores = gsort(real(spec(K)), "g", "i")
    mprintf("ESPÉCIME 4 — Kernels: produto interno em outro espaço\n")
    mprintf("Linear: k((1,2),(3,4)) = %.6f\n", kernel_linear([1, 2], [3, 4]))
    mprintf("Polinomial grau 2: k((1,1),(1,1)) = (1+2)^2 = %.6f\n", ..
        kernel_polinomial([1, 1], [1, 1], 2))
    mprintf("RBF gama=0.5: k((1,0),(0,1)) = exp(-1) = %.6f\n", ..
        kernel_rbf([1, 0], [0, 1], 0.5))
    mprintf("Gram RBF de (0,0),(1,0),(0,1): autovalores %.6f, %.6f, %.6f (todos >= 0: PSD)\n", ..
        autovalores(1), autovalores(2), autovalores(3))
    mprintf("XOR vira separável com o termo x1*x2: (1,1)->1, (-1,-1)->1, (1,-1)->-1, (-1,1)->-1\n")
endfunction

function secao_svm()
    [P, y] = dados_svm()
    w = [1 / 3, 1 / 3]
    b = -1
    [wp, bp, erros] = perceptron()
    mprintf("ESPÉCIME 5 — Margem SVM (didática, margem rígida)\n")
    mprintf("Positivos (3,3),(4,2); negativos (0,0),(1,-1)\n")
    mprintf("Solução: w=(%.6f, %.6f), b=%.6f, ||w||=%.6f\n", w(1), w(2), b, norm(w))
    for i = 1:4
        f = w * P(i, :)' + b
        mprintf("  ponto (%d,%d) y=%+d: f=%+.6f, y*f=%.6f, hinge=%.6f\n", ..
            P(i, 1), P(i, 2), y(i), f, y(i) * f, hinge(y(i), f))
    end
    mprintf("Largura da margem 2/||w|| = %.6f (os 4 pontos são vetores de suporte)\n", ..
        2 / norm(w))
    mprintf("Perceptron (ordem fixa): %d correções até separar, w=(%d,%d), b=%d\n", ..
        erros, wp(1), wp(2), bp)
    mprintf("Hinge de um erro confiante (y=1, f=-0.5): %.6f\n", hinge(1, -0.5))
endfunction

function secao_vies()
    T = vies_variancia(300)
    mprintf("ESPÉCIME 6 — Viés-variância (f(x)=sin(2x), sigma=0.3, x0=0.5, 300 repetições)\n")
    mprintf("grau   viés^2    variância   total (viés^2+var+sigma^2)\n")
    for i = 1:size(T, "r")
        mprintf("%4d   %.6f   %.6f      %.6f\n", T(i, 1), T(i, 2), T(i, 3), T(i, 4))
    end
    mprintf("Leitura: grau 0 erra por viés; grau 9, por variância; o meio vence.\n")
endfunction

function demo()
    mprintf("ARA 389 — Aprendizagem estatística em Scilab\n")
    mprintf("Caderno de campo: espécimes de classes de hipóteses, medidos um a um.\n\n")
    secao_vc()
    mprintf("\n")
    secao_pac(1000)
    mprintf("\n")
    secao_rademacher()
    mprintf("\n")
    secao_kernels()
    mprintf("\n")
    secao_svm()
    mprintf("\n")
    secao_vies()
endfunction

// ---------- gráfico SVG ----------
function grafico()
    // folga de Vapnik x m (escala log), d = 2, 4, 10
    x0 = 90; x1 = 760; y0 = 60; y1 = 380
    mprintf("<?xml version=""1.0"" encoding=""UTF-8""?>\n")
    mprintf("<svg xmlns=""http://www.w3.org/2000/svg"" width=""820"" height=""460"" viewBox=""0 0 820 460"">\n")
    mprintf("<rect width=""820"" height=""460"" fill=""#f6f0dc""/>\n")
    for yy = 40:28:440
        mprintf("<line x1=""0"" y1=""%d"" x2=""820"" y2=""%d"" stroke=""#c9d4e4"" stroke-width=""1""/>\n", yy, yy)
    end
    mprintf("<line x1=""64"" y1=""0"" x2=""64"" y2=""460"" stroke=""#c46a5a"" stroke-width=""1.5""/>\n")
    mprintf("<text x=""90"" y=""38"" font-family=""Georgia,serif"" font-size=""21"" fill=""#2e3a2a"">Folga de generalização (Vapnik) x tamanho da amostra</text>\n")
    mprintf("<text x=""90"" y=""58"" font-family=""Georgia,serif"" font-size=""13"" font-style=""italic"" fill=""#5a6b52"">delta = 0,05 — caderno de campo, espécime nº 2</text>\n")
    // eixos
    mprintf("<line x1=""%d"" y1=""%d"" x2=""%d"" y2=""%d"" stroke=""#2e3a2a"" stroke-width=""1.5""/>\n", x0, y0, x0, y1)
    mprintf("<line x1=""%d"" y1=""%d"" x2=""%d"" y2=""%d"" stroke=""#2e3a2a"" stroke-width=""1.5""/>\n", x0, y1, x1, y1)
    marcas_m = [50, 100, 1000, 10000]
    for i = 1:length(marcas_m)
        mm = marcas_m(i)
        px = x0 + (log10(mm) - log10(50)) / (log10(10000) - log10(50)) * (x1 - x0)
        mprintf("<line x1=""%.1f"" y1=""%d"" x2=""%.1f"" y2=""%d"" stroke=""#2e3a2a""/>\n", px, y1, px, y1 + 6)
        mprintf("<text x=""%.1f"" y=""%d"" font-family=""Georgia,serif"" font-size=""12"" fill=""#2e3a2a"" text-anchor=""middle"">%d</text>\n", px, y1 + 22, mm)
    end
    for gv = 0:0.2:0.8
        py = y1 - gv / 0.8 * (y1 - y0)
        mprintf("<line x1=""%d"" y1=""%.1f"" x2=""%d"" y2=""%.1f"" stroke=""#ddd2ae"" stroke-dasharray=""3 4""/>\n", x0, py, x1, py)
        mprintf("<text x=""%d"" y=""%.1f"" font-family=""Georgia,serif"" font-size=""12"" fill=""#2e3a2a"" text-anchor=""end"">%.1f</text>\n", x0 - 8, py + 4, gv)
    end
    mprintf("<text x=""425"" y=""432"" font-family=""Georgia,serif"" font-size=""13"" fill=""#2e3a2a"" text-anchor=""middle"">m (exemplos, escala log)</text>\n")
    cores = ["#3f6b35", "#a4552f", "#33526e"]
    ds = [2, 4, 10]
    for c = 1:3
        pontos = ""
        for i = 0:40
            mm = 50 * (10000 / 50) ^ (i / 40)
            g = folga_vapnik(ds(c), mm, 0.05)
            px = x0 + (log10(mm) - log10(50)) / (log10(10000) - log10(50)) * (x1 - x0)
            py = y1 - min(g, 0.8) / 0.8 * (y1 - y0)
            pontos = pontos + msprintf("%.1f,%.1f ", px, py)
        end
        mprintf("<polyline points=""%s"" fill=""none"" stroke=""%s"" stroke-width=""2.5""/>\n", pontos, cores(c))
        g1000 = folga_vapnik(ds(c), 1000, 0.05)
        px = x0 + (log10(1000) - log10(50)) / (log10(10000) - log10(50)) * (x1 - x0)
        py = y1 - g1000 / 0.8 * (y1 - y0)
        mprintf("<circle cx=""%.1f"" cy=""%.1f"" r=""4"" fill=""%s""/>\n", px, py, cores(c))
        mprintf("<text x=""%.1f"" y=""%.1f"" font-family=""Georgia,serif"" font-size=""13"" fill=""%s"">d=%d: %.3f</text>\n", px + 10, py - 6, cores(c), ds(c), g1000)
    end
    mprintf("<text x=""90"" y=""452"" font-family=""Georgia,serif"" font-size=""12"" font-style=""italic"" fill=""#5a6b52"">ARA 389 — a folga cai como sqrt(d/m): mais dados, menos surpresa.</text>\n")
    mprintf("</svg>\n")
endfunction

// ---------- página HTML (caderno de campo) ----------
function pagina()
    T = vies_variancia(300)
    mprintf("<!DOCTYPE html>\n<html lang=""pt-BR""><head><meta charset=""utf-8"">\n")
    mprintf("<title>ARA 389 — Aprendizagem estatística</title>\n")
    mprintf("<style>\n")
    mprintf("body{background:#e8e0c8;margin:0;font-family:Georgia,serif;color:#2e3a2a}\n")
    mprintf(".folha{max-width:880px;margin:24px auto;background:#f6f0dc;border:1px solid #b8a97e;padding:28px 36px 28px 72px;position:relative}\n")
    mprintf(".folha:before{content:'';position:absolute;left:52px;top:0;bottom:0;border-left:2px solid #c46a5a}\n")
    mprintf("h1{font-size:30px;margin:0 0 2px} .slogan{font-style:italic;color:#5a6b52;margin:0 0 18px}\n")
    mprintf(".especime{border-bottom:1px solid #c9d4e4;padding:14px 0}\n")
    mprintf(".etiqueta{display:inline-block;border:1px dashed #8a7a4e;background:#efe6c8;padding:2px 10px;font-size:12px;letter-spacing:1px;text-transform:uppercase}\n")
    mprintf("h2{font-size:19px;margin:8px 0 6px} p{line-height:1.55;margin:6px 0}\n")
    mprintf("table{border-collapse:collapse;margin:8px 0} td,th{border:1px solid #b8a97e;padding:4px 12px;text-align:right}\n")
    mprintf("th{background:#efe6c8} .nota{font-style:italic;color:#5a6b52}\n")
    mprintf("</style></head><body><div class=""folha"">\n")
    mprintf("<h1>ARA 389 — Aprendizagem estatística</h1>\n")
    mprintf("<p class=""slogan"">Generalizar é o espécime raro</p>\n")
    mprintf("<p>Caderno de campo: cada classe de hipóteses coletada, etiquetada e medida em Scilab. Anotações de 13 de dezembro de 2026.</p>\n")
    // espécime 1: VC
    mprintf("<div class=""especime""><span class=""etiqueta"">Espécime nº 1 · VC</span>\n")
    mprintf("<h2>Dimensão VC</h2>\n")
    mprintf("<p>Intervalos na reta: VC = 2 — três pontos geram só %d das 8 rotulações. Retângulos no plano: VC = 4 — o losango de 4 pontos gera %d rotulações; com o centro, %d de 32. Semiplanos em R<sup>d</sup>: VC = d + 1.</p>\n", ..
        crescimento_intervalos(3), rotulacoes_retangulos([0, 1; 1, 2; 2, 1; 1, 0]), ..
        rotulacoes_retangulos([0, 1; 1, 2; 2, 1; 1, 0; 1, 1]))
    mprintf("<p class=""nota"">Lema de Sauer (d=4, m=6): no máximo %d rotulações, contra 64 possíveis.</p></div>\n", sauer(4, 6))
    // espécime 2: PAC
    mprintf("<div class=""especime""><span class=""etiqueta"">Espécime nº 2 · PAC</span>\n")
    mprintf("<h2>Quantos exemplos bastam</h2>\n")
    mprintf("<p>Para eps = delta = 0,05: classe finita com |H| = 1024 pede m &gt;= %d; classe com VC = 4 pede m &gt;= %d; Hoeffding pede m &gt;= %d para uma média.</p>\n", ..
        pac_finito(1024, 0.05, 0.05), pac_vc(4, 0.05, 0.05), hoeffding_m(0.05, 0.05))
    mprintf("<p>Folga de Vapnik (d = 4): m = 100 → %.6f; m = 1000 → %.6f; m = 10000 → %.6f.</p></div>\n", ..
        folga_vapnik(4, 100, 0.05), folga_vapnik(4, 1000, 0.05), folga_vapnik(4, 10000, 0.05))
    // espécime 3: Rademacher
    mprintf("<div class=""especime""><span class=""etiqueta"">Espécime nº 3 · Rademacher</span>\n")
    mprintf("<h2>A classe acompanha ruído puro?</h2>\n")
    mprintf("<p>Intervalos sobre 6 pontos, exato: R<sub>emp</sub> = %.6f. Classe linear (||w|| &lt;= 1, ||x|| &lt;= 2, m = 100): limite %.6f, Monte Carlo %.6f.</p></div>\n", ..
        rademacher_intervalos(6), rademacher_linear_limite(2, 100), ..
        rademacher_linear_mc(100, 2, 2000))
    // espécime 4: kernels
    mprintf("<div class=""especime""><span class=""etiqueta"">Espécime nº 4 · Kernels</span>\n")
    mprintf("<h2>Produto interno em outro espaço</h2>\n")
    mprintf("<p>RBF (gama = 0,5): k((1,0),(0,1)) = exp(-1) = %.6f. Polinomial grau 2: k((1,1),(1,1)) = %.6f. O XOR, inseparável no plano, separa com o termo x<sub>1</sub>x<sub>2</sub>.</p></div>\n", ..
        kernel_rbf([1, 0], [0, 1], 0.5), kernel_polinomial([1, 1], [1, 1], 2))
    // espécime 5: SVM com desenho
    mprintf("<div class=""especime""><span class=""etiqueta"">Espécime nº 5 · Margem</span>\n")
    mprintf("<h2>Margem SVM (didática)</h2>\n")
    mprintf("<svg width=""300"" height=""240"" viewBox=""0 0 300 240"">\n")
    mprintf("<rect width=""300"" height=""240"" fill=""#fbf7ea"" stroke=""#b8a97e""/>\n")
    // fronteira x+y=3 e margens x+y=1, x+y=5; escala: px = 40+45x, py = 200-45y
    mprintf("<line x1=""40"" y1=""65"" x2=""175"" y2=""200"" stroke=""#a4552f"" stroke-width=""2""/>\n")
    mprintf("<line x1=""40"" y1=""155"" x2=""85"" y2=""200"" stroke=""#a4552f"" stroke-dasharray=""4 4""/>\n")
    mprintf("<line x1=""40"" y1=""-25"" x2=""265"" y2=""200"" stroke=""#a4552f"" stroke-dasharray=""4 4""/>\n")
    mprintf("<circle cx=""175"" cy=""65"" r=""6"" fill=""none"" stroke=""#3f6b35"" stroke-width=""2""/>\n")
    mprintf("<circle cx=""220"" cy=""110"" r=""6"" fill=""none"" stroke=""#3f6b35"" stroke-width=""2""/>\n")
    mprintf("<path d=""M34 194 L46 206 M46 194 L34 206"" stroke=""#33526e"" stroke-width=""2""/>\n")
    mprintf("<path d=""M79 239 L91 251 M91 239 L79 251"" stroke=""#33526e"" stroke-width=""2"" transform=""translate(0,-6)""/>\n")
    mprintf("<text x=""150"" y=""40"" font-family=""Georgia,serif"" font-size=""12"" fill=""#2e3a2a"">x + y = 3</text>\n")
    mprintf("</svg>\n")
    mprintf("<p>Positivos (3,3),(4,2); negativos (0,0),(1,-1). w = (1/3, 1/3), b = -1; largura da margem 2/||w|| = %.6f. Os quatro pontos são vetores de suporte.</p></div>\n", ..
        2 / norm([1 / 3, 1 / 3]))
    // espécime 6: viés-variância
    mprintf("<div class=""especime""><span class=""etiqueta"">Espécime nº 6 · Viés-variância</span>\n")
    mprintf("<h2>O meio vence</h2>\n")
    mprintf("<p>f(x) = sin(2x), ruído sigma = 0,3, previsão em x<sub>0</sub> = 0,5, 300 repetições com semente fixa.</p>\n")
    mprintf("<table><tr><th>grau</th><th>viés²</th><th>variância</th><th>total</th></tr>\n")
    for i = 1:size(T, "r")
        mprintf("<tr><td>%d</td><td>%.6f</td><td>%.6f</td><td>%.6f</td></tr>\n", ..
            T(i, 1), T(i, 2), T(i, 3), T(i, 4))
    end
    mprintf("</table>\n")
    mprintf("<p class=""nota"">Grau 0 erra por viés; grau 9, por variância. API JSON em /api/resumo, /api/vc, /api/pac, /api/rademacher, /api/kernels, /api/svm, /api/vies.</p>\n")
    mprintf("</div></div></body></html>\n")
endfunction

// ---------- API JSON ----------
function api(rota, m)
    if rota == "resumo" then
        mprintf("{""projeto"":""ARA 389"",""tema"":""aprendizagem estatística"",""linguagem"":""Scilab"",""vc_intervalos"":2,""vc_retangulos"":4,""pac_vc_d4"":%d,""margem_svm"":%.6f}\n", ..
            pac_vc(4, 0.05, 0.05), 2 / norm([1 / 3, 1 / 3]))
    elseif rota == "vc" then
        mprintf("{""vc_limiares"":1,""vc_intervalos"":2,""vc_retangulos"":4,""rotulacoes_intervalos_m3"":%d,""rotulacoes_losango"":%d,""rotulacoes_losango_centro"":%d,""sauer_d2_m5"":%d,""sauer_d4_m6"":%d,""sauer_d10_m20"":%d}\n", ..
            crescimento_intervalos(3), rotulacoes_retangulos([0, 1; 1, 2; 2, 1; 1, 0]), ..
            rotulacoes_retangulos([0, 1; 1, 2; 2, 1; 1, 0; 1, 1]), ..
            sauer(2, 5), sauer(4, 6), sauer(10, 20))
    elseif rota == "pac" then
        mprintf("{""eps"":0.05,""delta"":0.05,""pac_finito_1024"":%d,""pac_vc_d4"":%d,""hoeffding_m"":%d,""m"":%d,""folga_vapnik_d4"":%.6f,""folga_agnostica_d4"":%.6f}\n", ..
            pac_finito(1024, 0.05, 0.05), pac_vc(4, 0.05, 0.05), ..
            hoeffding_m(0.05, 0.05), m, folga_vapnik(4, m, 0.05), ..
            folga_agnostica(4, m, 0.05))
    elseif rota == "rademacher" then
        mprintf("{""intervalos_m6_exato"":%.6f,""linear_limite_R2_m100"":%.6f,""linear_mc"":%.6f}\n", ..
            rademacher_intervalos(6), rademacher_linear_limite(2, 100), ..
            rademacher_linear_mc(100, 2, 2000))
    elseif rota == "kernels" then
        autovalores = gsort(real(spec(gram_rbf([0, 0; 1, 0; 0, 1], 0.5))), "g", "i")
        mprintf("{""linear"":%.6f,""polinomial_grau2"":%.6f,""rbf_gama_0_5"":%.6f,""gram_autovalor_min"":%.6f,""gram_autovalor_max"":%.6f}\n", ..
            kernel_linear([1, 2], [3, 4]), kernel_polinomial([1, 1], [1, 1], 2), ..
            kernel_rbf([1, 0], [0, 1], 0.5), autovalores(1), autovalores(3))
    elseif rota == "svm" then
        [wp, bp, erros] = perceptron()
        mprintf("{""w"":[%.6f,%.6f],""b"":%.6f,""largura_margem"":%.6f,""vetores_suporte"":4,""perceptron_correcoes"":%d}\n", ..
            1 / 3, 1 / 3, -1, 2 / norm([1 / 3, 1 / 3]), erros)
    elseif rota == "vies" then
        T = vies_variancia(300)
        mprintf("{""sigma"":0.3,""graus"":[0,1,3,5,9],""vies2"":[%.6f,%.6f,%.6f,%.6f,%.6f],""variancia"":[%.6f,%.6f,%.6f,%.6f,%.6f],""total"":[%.6f,%.6f,%.6f,%.6f,%.6f]}\n", ..
            T(1, 2), T(2, 2), T(3, 2), T(4, 2), T(5, 2), ..
            T(1, 3), T(2, 3), T(3, 3), T(4, 3), T(5, 3), ..
            T(1, 4), T(2, 4), T(3, 4), T(4, 4), T(5, 4))
    else
        mprintf("{""erro"":""rota desconhecida""}\n")
    end
endfunction

// ---------- testes internos ----------
function verifica(cond, nome)
    global PASSOU TOTAL
    TOTAL = TOTAL + 1
    if cond then
        PASSOU = PASSOU + 1
    else
        mprintf("FALHOU: %s\n", nome)
    end
endfunction

function perto(a, b, tol)
    // devolve %t se |a-b| <= tol (função auxiliar via variável global)
    global RESULTADO_PERTO
    RESULTADO_PERTO = abs(a - b) <= tol
endfunction

function codigo = testes()
    global PASSOU TOTAL RESULTADO_PERTO
    PASSOU = 0
    TOTAL = 0
    // combinatória / Sauer
    verifica(escolhe(5, 2) == 10, "C(5,2)=10")
    verifica(escolhe(20, 10) == 184756, "C(20,10)")
    verifica(escolhe(6, 0) == 1, "C(6,0)=1")
    verifica(escolhe(6, 7) == 0, "C(6,7)=0")
    verifica(sauer(2, 3) == 7, "Sauer d2 m3 = 7")
    verifica(sauer(2, 5) == 16, "Sauer d2 m5 = 16")
    verifica(sauer(4, 6) == 57, "Sauer d4 m6 = 57")
    verifica(sauer(10, 20) == 616666, "Sauer d10 m20")
    verifica(sauer(2, 5) < 32, "Sauer abaixo de 2^m")
    // intervalos / VC
    verifica(crescimento_intervalos(1) == 2, "Pi intervalos m1")
    verifica(crescimento_intervalos(2) == 4, "Pi intervalos m2 (despedaça 2)")
    verifica(crescimento_intervalos(3) == 7, "Pi intervalos m3 = 7 < 8 (VC=2)")
    verifica(crescimento_intervalos(4) == 11, "Pi intervalos m4")
    verifica(crescimento_intervalos(6) == 22, "Pi intervalos m6")
    verifica(rotulacoes_retangulos([0, 1; 1, 2; 2, 1; 1, 0]) == 16, "losango despedaçado (VC retângulos >= 4)")
    verifica(rotulacoes_retangulos([0, 1; 1, 2; 2, 1; 1, 0; 1, 1]) == 21, "losango+centro = 21 < 32")
    verifica(rotulacoes_retangulos([0, 0; 0, 1; 1, 0; 1, 1]) == 10, "cantos do quadrado = 10 (diagonal impossível)")
    // PAC / Hoeffding
    verifica(pac_finito(1024, 0.05, 0.05) == 199, "PAC finito 1024 = 199")
    verifica(pac_vc(4, 0.05, 0.05) == 369, "PAC VC d4 = 369")
    verifica(pac_vc(10, 0.05, 0.05) > pac_vc(4, 0.05, 0.05), "PAC cresce com d")
    verifica(pac_vc(4, 0.01, 0.05) > pac_vc(4, 0.05, 0.05), "PAC cresce com 1/eps")
    verifica(hoeffding_m(0.05, 0.05) == 738, "Hoeffding m = 738")
    perto(hoeffding_limite(1000, 0.05), 0.013476, 1e-6)
    verifica(RESULTADO_PERTO, "Hoeffding limite m1000")
    perto(folga_vapnik(4, 100, 0.05), 0.490205, 1e-6)
    verifica(RESULTADO_PERTO, "folga Vapnik m100")
    perto(folga_vapnik(4, 1000, 0.05), 0.182320, 1e-6)
    verifica(RESULTADO_PERTO, "folga Vapnik m1000")
    perto(folga_vapnik(4, 10000, 0.05), 0.065154, 1e-6)
    verifica(RESULTADO_PERTO, "folga Vapnik m10000")
    verifica(folga_vapnik(4, 10000, 0.05) < folga_vapnik(4, 100, 0.05) / 4, "folga cai com m")
    perto(folga_agnostica(4, 1000, 0.05), 0.128919, 1e-6)
    verifica(RESULTADO_PERTO, "folga agnóstica m1000")
    // Rademacher
    perto(rademacher_intervalos(6), 0.739583, 1e-6)
    verifica(RESULTADO_PERTO, "Rademacher intervalos m6 exato")
    perto(rademacher_linear_limite(2, 100), 0.2, 1e-12)
    verifica(RESULTADO_PERTO, "Rademacher linear limite 0.2")
    rmc = rademacher_linear_mc(100, 2, 2000)
    verifica(rmc > 0.12 & rmc < 0.22, "Rademacher MC perto do limite")
    verifica(rademacher_linear_mc(100, 2, 200) == rademacher_linear_mc(100, 2, 200), "Rademacher MC determinístico")
    // kernels
    perto(kernel_linear([1, 2], [3, 4]), 11, 1e-12)
    verifica(RESULTADO_PERTO, "kernel linear = 11")
    perto(kernel_polinomial([1, 1], [1, 1], 2), 9, 1e-12)
    verifica(RESULTADO_PERTO, "kernel polinomial = 9")
    perto(kernel_rbf([1, 0], [0, 1], 0.5), 0.367879, 1e-6)
    verifica(RESULTADO_PERTO, "kernel RBF = exp(-1)")
    perto(kernel_rbf([2, 3], [2, 3], 0.5), 1, 1e-12)
    verifica(RESULTADO_PERTO, "RBF(x,x)=1")
    K = gram_rbf([0, 0; 1, 0; 0, 1], 0.5)
    verifica(norm(K - K') < 1e-12, "Gram simétrica")
    autovalores = gsort(real(spec(K)), "g", "i")
    perto(autovalores(1), 0.306675, 1e-6)
    verifica(RESULTADO_PERTO, "Gram autovalor mínimo")
    perto(autovalores(3), 2.061204, 1e-6)
    verifica(RESULTADO_PERTO, "Gram autovalor máximo")
    verifica(autovalores(1) >= 0, "Gram PSD")
    verifica(1 * 1 > 0 & (-1) * (-1) > 0 & 1 * (-1) < 0, "XOR separável por x1*x2")
    // SVM
    [P, y] = dados_svm()
    w = [1 / 3, 1 / 3]
    b = -1
    for i = 1:4
        perto(y(i) * (w * P(i, :)' + b), 1, 1e-12)
        verifica(RESULTADO_PERTO, msprintf("margem funcional ponto %d = 1", i))
        verifica(hinge(y(i), w * P(i, :)' + b) == 0, msprintf("hinge zero ponto %d", i))
    end
    perto(2 / norm(w), 4.242641, 1e-6)
    verifica(RESULTADO_PERTO, "largura da margem")
    perto(hinge(1, -0.5), 1.5, 1e-12)
    verifica(RESULTADO_PERTO, "hinge erro confiante = 1.5")
    perto(hinge(1, 2), 0, 1e-12)
    verifica(RESULTADO_PERTO, "hinge acerto confiante = 0")
    [wp, bp, erros] = perceptron()
    verifica(erros > 0 & erros < 50, "perceptron converge com poucas correções")
    separa = %t
    for i = 1:4
        if y(i) * (wp * P(i, :)' + bp) <= 0 then
            separa = %f
        end
    end
    verifica(separa, "perceptron separa os dados")
    // gerador determinístico
    semear(389)
    a = rnd()
    semear(389)
    verifica(a == rnd(), "gerador determinístico")
    semear(389)
    sequencia = zeros(1, 50)
    for i = 1:50
        sequencia(i) = rnd()
    end
    semear(389)
    verifica(norm(uniformes(50) - sequencia) == 0, "uniformes vetorizado = sequência")
    semear(389)
    soma = 0
    for i = 1:10000
        soma = soma + rnd()
    end
    verifica(abs(soma / 10000 - 0.5) < 0.02, "uniforme média ~0.5")
    // viés-variância
    T = vies_variancia(300)
    verifica(T(1, 2) > 0.5, "grau 0: viés^2 grande")
    verifica(T(3, 4) < T(1, 4), "grau 3 vence grau 0 no total")
    verifica(T(5, 3) > T(3, 3), "grau 9: variância maior que grau 3")
    verifica(T(3, 2) < 0.01, "grau 3: viés^2 pequeno")
    for i = 1:5
        perto(T(i, 4), T(i, 2) + T(i, 3) + 0.09, 1e-12)
        verifica(RESULTADO_PERTO, msprintf("decomposição linha %d", i))
    end
    T2 = vies_variancia(300)
    verifica(norm(T - T2) == 0, "viés-variância determinístico")
    mprintf("TESTES: %d/%d\n", PASSOU, TOTAL)
    if PASSOU == TOTAL then
        codigo = 0
    else
        codigo = 1
    end
endfunction

function ajuda()
    mprintf("ARA 389 — Aprendizagem estatística em Scilab\n")
    mprintf("Uso: ./bin/ara389 <comando> [argumentos]\n")
    mprintf("  --version        ARA 389 1.0.0\n")
    mprintf("  demo             demonstração determinística completa\n")
    mprintf("  vc               dimensão VC e lema de Sauer\n")
    mprintf("  pac [m]          limites PAC/Hoeffding (m padrão 1000)\n")
    mprintf("  rademacher       complexidade de Rademacher\n")
    mprintf("  kernels          kernels linear, polinomial e RBF\n")
    mprintf("  svm              margem SVM didática e perceptron\n")
    mprintf("  vies             viés-variância por grau polinomial\n")
    mprintf("  grafico          SVG da folga de generalização (stdout)\n")
    mprintf("  pagina           página HTML do caderno de campo (stdout)\n")
    mprintf("  api <rota> [m]   JSON: resumo, vc, pac, rademacher, kernels, svm, vies\n")
    mprintf("  testes           verificações internas em Scilab\n")
    mprintf("  ajuda            esta ajuda\n")
endfunction

// ---------- despacho ----------
args_brutos = getenv("ARA389_ARGS", "")
args = []
if args_brutos <> "" then
    partes = strsplit(args_brutos, "|")
    for i = 1:size(partes, "*")
        if partes(i) <> "" then
            args = [args; partes(i)]
        end
    end
end

codigo_saida = 0
if isempty(args) then
    ajuda()
else
    cmd = args(1)
    if cmd == "--version" | cmd == "versao" then
        mprintf("ARA 389 1.0.0\n")
    elseif cmd == "demo" then
        demo()
    elseif cmd == "vc" then
        secao_vc()
    elseif cmd == "pac" then
        m = 1000
        if size(args, "*") >= 2 then
            m = evstr(args(2))
        end
        secao_pac(m)
    elseif cmd == "rademacher" then
        secao_rademacher()
    elseif cmd == "kernels" then
        secao_kernels()
    elseif cmd == "svm" then
        secao_svm()
    elseif cmd == "vies" then
        secao_vies()
    elseif cmd == "grafico" then
        grafico()
    elseif cmd == "pagina" then
        pagina()
    elseif cmd == "api" then
        rota = "resumo"
        m = 1000
        if size(args, "*") >= 2 then
            rota = args(2)
        end
        if size(args, "*") >= 3 then
            m = evstr(args(3))
        end
        api(rota, m)
    elseif cmd == "testes" then
        codigo_saida = testes()
    elseif cmd == "ajuda" | cmd == "--help" | cmd == "-h" then
        ajuda()
    else
        mprintf("Comando desconhecido: %s\n", cmd)
        ajuda()
        codigo_saida = 2
    end
end
exit(codigo_saida)
