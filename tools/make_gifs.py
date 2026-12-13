#!/usr/bin/env python3
"""Gera assets/demo.gif e assets/print.png (820x460) do ARA 389.

Caderno de campo de naturalista desenhado com PIL: papel pautado,
margem vermelha, etiquetas de espécime e desenhos à mão (folha,
pontos com margem, curva da folga). Sem gradiente, sem brilho.
O GIF tem 75 quadros de 200 ms (~15 s): as anotações aparecem
linha a linha, como quem escreve no caderno.
"""
import math
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

RAIZ = Path(__file__).resolve().parent.parent
W, H = 820, 460
PAPEL = (246, 240, 220)
PAUTA = (201, 212, 228)
MARGEM = (196, 106, 90)
TINTA = (46, 58, 42)
MUSGO = (90, 107, 82)
VERDE = (63, 107, 53)
TERRA = (164, 85, 47)
AZUL = (51, 82, 110)
ETIQUETA = (239, 230, 200)
BORDA = (138, 122, 78)

SERIF = "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf"
SERIF_B = "/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf"
SERIF_I = "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf"
MONO = "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf"


def fonte(caminho, tamanho):
    return ImageFont.truetype(caminho, tamanho)


def folha_base():
    img = Image.new("RGB", (W, H), PAPEL)
    d = ImageDraw.Draw(img)
    for y in range(36, H, 28):
        d.line([(0, y), (W, y)], fill=PAUTA)
    d.line([(64, 0), (64, H)], fill=MARGEM, width=2)
    return img, d


def desenha_folha(d, ox, oy, escala=1.0):
    # folha de espécime: contorno + nervura central + nervuras laterais
    pts = []
    for i in range(41):
        t = i / 40
        x = ox + escala * (70 * math.sin(math.pi * t) * 0.9 + 30 * t)
        y = oy + escala * (150 * t)
        pts.append((x, y))
    pts2 = []
    for i in range(41):
        t = i / 40
        x = ox + escala * (-46 * math.sin(math.pi * t) + 30 * t)
        y = oy + escala * (150 * t)
        pts2.append((x, y))
    d.line(pts, fill=VERDE, width=3)
    d.line(pts2, fill=VERDE, width=3)
    d.line([(ox, oy), (ox + escala * 30, oy + escala * 150)], fill=VERDE, width=2)
    for t in (0.25, 0.45, 0.65, 0.85):
        cx, cy = ox + escala * 30 * t, oy + escala * 150 * t
        d.line([(cx, cy), (cx + escala * 34 * math.sin(math.pi * t),
                           cy - escala * 22)], fill=(90, 138, 76), width=2)
        d.line([(cx, cy), (cx - escala * 30 * math.sin(math.pi * t),
                           cy - escala * 22)], fill=(90, 138, 76), width=2)


def etiqueta(d, x, y, texto):
    f = fonte(MONO, 12)
    largura = d.textlength(texto, font=f) + 20
    d.rectangle([x, y, x + largura, y + 22], fill=ETIQUETA, outline=BORDA)
    # tracejado simples da etiqueta
    for xx in range(int(x), int(x + largura), 8):
        d.line([(xx, y), (xx + 4, y)], fill=BORDA)
        d.line([(xx, y + 22), (xx + 4, y + 22)], fill=BORDA)
    d.text((x + 10, y + 5), texto, font=f, fill=TINTA)


def desenha_margem(d, ox, oy):
    # fronteira e margens (x+y=const) com pontos + e x
    d.line([(ox + 20, oy), (ox + 150, oy + 130)], fill=TERRA, width=3)
    d.line([(ox - 10, oy + 30), (ox + 120, oy + 160)], fill=TERRA, width=1)
    d.line([(ox + 50, oy - 30), (ox + 180, oy + 100)], fill=TERRA, width=1)
    for cx, cy in [(ox + 118, oy + 28), (ox + 158, oy + 68)]:
        d.ellipse([cx - 8, cy - 8, cx + 8, cy + 8], outline=VERDE, width=3)
    for cx, cy in [(ox + 18, oy + 128), (ox + 58, oy + 168)]:
        d.line([(cx - 8, cy - 8), (cx + 8, cy + 8)], fill=AZUL, width=3)
        d.line([(cx - 8, cy + 8), (cx + 8, cy - 8)], fill=AZUL, width=3)


def desenha_curva(d, ox, oy, progresso):
    # folga de Vapnik d=4: sqrt((4(ln(m/2)+1)+ln 80)/m), m log 50..10000
    d.line([(ox, oy + 120), (ox + 210, oy + 120)], fill=TINTA, width=2)
    d.line([(ox, oy), (ox, oy + 120)], fill=TINTA, width=2)
    pts = []
    n = max(2, int(41 * progresso))
    for i in range(n):
        m = 50 * (200 ** (i / 40))
        g = math.sqrt((4 * (math.log(2 * m / 4) + 1) + math.log(80)) / m)
        px = ox + 210 * i / 40
        py = oy + 120 - min(g, 0.8) / 0.8 * 120
        pts.append((px, py))
    if len(pts) > 1:
        d.line(pts, fill=TERRA, width=3)
    d.text((ox + 60, oy + 128), "m (log)", font=fonte(SERIF_I, 13), fill=MUSGO)
    d.text((ox - 6, oy - 22), "folga d=4", font=fonte(SERIF_I, 13), fill=TERRA)


LINHAS = [
    ("ESPÉCIME Nº 1 · VC", "Intervalos VC=2; retângulos VC=4"),
    ("", "losango: 16 rotulações; + centro: 21/32"),
    ("ESPÉCIME Nº 2 · PAC", "|H|=1024: m>=199; VC=4: m>=369"),
    ("", "folga de Vapnik d=4, m=1000: 0,182320"),
    ("ESPÉCIME Nº 3 · RADEMACHER", "intervalos m=6, exato: R_emp=0,739583"),
    ("ESPÉCIME Nº 4 · KERNELS", "RBF gama=0,5: exp(-1)=0,367879"),
    ("ESPÉCIME Nº 5 · MARGEM SVM", "w=(1/3,1/3), b=-1; largura=4,242641"),
    ("ESPÉCIME Nº 6 · VIÉS-VARIÂNCIA", "grau 0: viés; grau 9: variância"),
]


def quadro(n_linhas, progresso_curva):
    img, d = folha_base()
    desenha_folha(d, 92, 130, 0.8)
    d.text((190, 22), "ARA 389 — Aprendizagem estatística",
           font=fonte(SERIF_B, 26), fill=TINTA)
    d.text((190, 56), "Generalizar é o espécime raro · Scilab · 13 dez 2026",
           font=fonte(SERIF_I, 15), fill=MUSGO)
    y = 92
    for i in range(min(n_linhas, len(LINHAS))):
        tag, texto = LINHAS[i]
        if tag:
            etiqueta(d, 190, y, tag)
            y += 26
        d.text((190, y), texto, font=fonte(SERIF, 14), fill=TINTA)
        y += 23
    if n_linhas >= 4:
        desenha_curva(d, 590, 312, progresso_curva)
    if n_linhas >= 7:
        desenha_margem(d, 596, 88)
    return img


def main():
    quadros = []
    total = 75
    for q in range(total):
        # linhas surgem ao longo dos primeiros ~55 quadros
        n = min(len(LINHAS), int(q / 7) + 1) if q < 60 else len(LINHAS)
        prog = min(1.0, max(0.0, (q - 20) / 35))
        quadros.append(quadro(n, prog))
    quadros[0].save(RAIZ / "assets" / "demo.gif", save_all=True,
                    append_images=quadros[1:], duration=200, loop=0)
    quadro(len(LINHAS), 1.0).save(RAIZ / "assets" / "print.png")
    print("demo.gif:", total, "quadros x 200 ms; print.png 820x460")


if __name__ == "__main__":
    main()
