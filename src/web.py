#!/usr/bin/env python3
"""Despachante web mínimo do ARA 393.

O núcleo matemático é todo em Hare (src/main.ha); este arquivo só
escuta em 127.0.0.1:3930 e repassa as rotas para o executável,
porque a biblioteca padrão do Hare não traz um servidor HTTP pronto
para este uso didático.
"""
import json
import subprocess
import sys
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

RAIZ = Path(__file__).resolve().parent.parent
BIN = RAIZ / "bin" / "ara393"
ROTAS_API = {"resumo", "onda", "colisao", "invariantes", "dispersao"}


def rodar(*args):
    r = subprocess.run([str(BIN), *args], capture_output=True, text=True,
                       timeout=300)
    return r.stdout


class Manipulador(BaseHTTPRequestHandler):
    def responder(self, codigo, corpo, tipo="application/json; charset=utf-8"):
        dados = corpo.encode("utf-8")
        self.send_response(codigo)
        self.send_header("Content-Type", tipo)
        self.send_header("Content-Length", str(len(dados)))
        self.end_headers()
        self.wfile.write(dados)

    def do_GET(self):
        url = urlparse(self.path)
        if url.path == "/":
            self.responder(200, rodar("pagina"), "text/html; charset=utf-8")
        elif url.path == "/grafico.svg":
            self.responder(200, rodar("grafico"),
                           "image/svg+xml; charset=utf-8")
        elif url.path.startswith("/api/"):
            rota = url.path[len("/api/"):]
            if rota not in ROTAS_API:
                self.responder(404, json.dumps({"erro": "rota desconhecida"}))
                return
            qs = parse_qs(url.query)
            a = qs.get("a", ["3"])[0]
            try:
                valor = float(a)
            except ValueError:
                valor = -1.0
            if not (0.0 < valor <= 30.0):
                self.responder(400, json.dumps(
                    {"erro": "a deve ser número em (0, 30]"}))
                return
            self.responder(200, rodar("api", rota, a).strip())
        else:
            self.responder(404, json.dumps({"erro": "rota desconhecida"}))

    def do_POST(self):
        self.responder(405, json.dumps({"erro": "método não permitido"}))

    do_PUT = do_POST
    do_DELETE = do_POST
    do_PATCH = do_POST

    def log_message(self, *args):
        pass


if __name__ == "__main__":
    porta = int(sys.argv[1]) if len(sys.argv) > 1 else 3930
    HTTPServer(("127.0.0.1", porta), Manipulador).serve_forever()
