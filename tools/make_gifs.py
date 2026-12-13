#!/usr/bin/env python3
"""Gera assets/demo.gif e assets/print.png (820x460) da demo real.

Estilo: placa do canal de navegação — papel, tinta azul-marinho,
quebra-mar de blocos de pedra e bóias vermelhas. Sem gradientes.
"""
import subprocess
import sys
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

RAIZ = Path(__file__).resolve().parent.parent
LARG, ALT = 820, 460
PAPEL = (242, 237, 224)
TINTA = (23, 58, 77)
VERMELHO = (166, 61, 47)
PEDRA = (107, 106, 96)
PEDRA_ESCURA = (61, 60, 53)
OURO = (138, 127, 99)
VERDE = (46, 107, 98)


def fonte(tamanho, negrito=False):
    nomes = [
        "/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf" if negrito
        else "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    ]
    for nome in nomes:
        try:
            return ImageFont.truetype(nome, tamanho)
        except OSError:
            continue
    return ImageFont.load_default()


def quadro(linhas, destaque=None):
    img = Image.new("RGB", (LARG, ALT), PAPEL)
    d = ImageDraw.Draw(img)
    d.rectangle([14, 14, LARG - 15, ALT - 15], outline=TINTA, width=2)
    d.rectangle([22, 22, LARG - 23, ALT - 23], outline=OURO, width=1)
    d.text((LARG // 2, 42), "CANAL DE NAVEGAÇÃO · QUEBRA-MAR 393",
           font=fonte(15), fill=VERMELHO, anchor="mm")
    d.line([60, 62, LARG - 60, 62], fill=OURO, width=1)
    y = 82
    for i, linha in enumerate(linhas):
        cor = VERMELHO if i == destaque else TINTA
        tamanho = 15 if linha.startswith("[") else 14
        f = fonte(tamanho, negrito=linha.startswith("["))
        while d.textlength(linha, font=f) > LARG - 100 and tamanho > 10:
            tamanho -= 1
            f = fonte(tamanho, negrito=linha.startswith("["))
        d.text((50, y), linha, font=f, fill=cor)
        y += 23
        if y > ALT - 64:
            break
    # quebra-mar de blocos e bóias na base
    for linha_i in range(2):
        for bloco in range(5):
            bx = 34 + bloco * 30 + linha_i * 8
            by = ALT - 34 - (linha_i + 1) * 16
            d.rectangle([bx, by, bx + 27, by + 13], fill=PEDRA,
                        outline=PEDRA_ESCURA)
    for bx in (640, 730):
        d.polygon([(bx, ALT - 52), (bx - 9, ALT - 34), (bx + 9, ALT - 34)],
                  fill=VERMELHO)
        d.line([bx, ALT - 52, bx, ALT - 66], fill=VERMELHO, width=2)
    d.line([200, ALT - 34, LARG - 34, ALT - 34], fill=VERDE, width=1)
    d.text((LARG // 2, ALT - 56), "ARA 393 · A onda que não se desfaz",
           font=fonte(14), fill=TINTA, anchor="mm")
    return img


def main():
    demo = subprocess.run([str(RAIZ / "bin" / "ara393"), "demo"],
                          capture_output=True, text=True, check=True).stdout
    linhas = [l for l in demo.splitlines() if l.strip()]
    quadro(linhas[:13]).save(RAIZ / "assets" / "print.png")
    paginas = [linhas[i:i + 13] for i in range(0, len(linhas), 13)]
    quadros = []
    for pagina in paginas:
        for corte in range(2, len(pagina) + 1, 2):
            quadros.append(quadro(pagina[:corte], destaque=corte - 1))
        quadros.append(quadro(pagina))
    duracao = max(300, 15000 // len(quadros))
    quadros[0].save(RAIZ / "assets" / "demo.gif", save_all=True,
                    append_images=quadros[1:], duration=duracao, loop=0)
    print(f"{len(quadros)} quadros, {duracao} ms cada, "
          f"total {len(quadros) * duracao / 1000:.1f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
