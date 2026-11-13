"""Local-only sequence report web interface; reverse-proxy behind authenticated OOD.

This is not an authentication server. Never expose it on a public interface; only bind
127.0.0.1 and put an authenticated, site-approved OOD proxy in front of it.
"""

# Keep HTML template and security header intact.
# ruff: noqa: E501
from __future__ import annotations

import argparse
import html
import os
import secrets
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlsplit

from .properties import SequenceError
from .report import MAX_INPUT_BYTES, generate_report

PAGE = """<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Protein report</title>
<style>:root{{--ink:#172033;--muted:#64748b;--line:#dbe4ee;--brand:#0e7490}}*{{box-sizing:border-box}}body{{margin:0;min-height:100vh;padding:3rem 1rem;font:1rem/1.55 system-ui;color:var(--ink);background:linear-gradient(145deg,#eef7f8,#f8fafc 48%,#eef2ff)}}.shell{{max-width:760px;margin:auto}}h1{{margin:0;font-size:clamp(2rem,7vw,3.4rem);letter-spacing:-.04em}}.subtitle,.hint{{color:var(--muted)}}.panel{{margin-top:1.5rem;padding:clamp(1.25rem,4vw,2.2rem);border-radius:22px;background:#fffffff0;box-shadow:0 24px 70px #1e40af1f}}form{{display:grid;gap:1.25rem}}.field{{display:grid;gap:.45rem}}label{{font-weight:700}}.hint{{font-size:.88rem}}input,textarea{{width:100%;border:1px solid var(--line);border-radius:12px;padding:.8rem .9rem;background:white;color:var(--ink);font:inherit}}textarea{{min-height:13rem;resize:vertical;font-family:ui-monospace,monospace}}input:focus,textarea:focus{{outline:none;border-color:var(--brand);box-shadow:0 0 0 4px #0e74901f}}button{{justify-self:start;border:0;border-radius:999px;padding:.78rem 1.25rem;background:var(--brand);color:white;font:inherit;font-weight:750;cursor:pointer}}[role=alert]{{padding:.8rem 1rem;border-radius:10px;background:#fff1f2;color:#9f1239}}</style></head><body><div class="shell">
<header><h1>Protein report</h1><p class="subtitle">Turn a protein identifier or sequence into a clear, downloadable report.</p></header><main class="panel">
{message}<form method="post" action="/run"><div class="field"><label for="accession">UniProt accession</label><span class="hint">Recommended when you know it.</span><input id="accession" name="accession" maxlength="13" pattern="[A-Za-z0-9]{{6,10}}(-[0-9]{{1,2}})?" placeholder="e.g. P05067" inputmode="text" autocomplete="off" spellcheck="false"></div>
<div class="field"><label for="sequence">Protein sequence</label><span class="hint">Optional with an accession. FASTA or bare sequence; maximum 5,000 residues (header and whitespace excluded).</span><textarea id="sequence" name="sequence" rows="12" maxlength="100000" spellcheck="false" placeholder=">protein_name&#10;MKT…"></textarea></div>
<button type="submit">Generate report</button></form></main></div></body></html>"""


def make_handler(output_root: Path) -> type[BaseHTTPRequestHandler]:
    class Handler(BaseHTTPRequestHandler):
        def _send(self, status: int, body: bytes, mime: str = "text/html; charset=utf-8") -> None:
            self.send_response(status)
            self.send_header("Content-Type", mime)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Content-Security-Policy", "default-src 'none'; img-src 'self'; style-src 'unsafe-inline'")
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self) -> None:
            path = urlsplit(self.path).path
            if path == "/":
                self._send(200, PAGE.format(message="").encode())
                return
            parts = path.strip("/").split("/")
            if len(parts) != 3 or parts[0] != "results" or len(parts[1]) != 32 or not all(
                c in "0123456789abcdef" for c in parts[1]
            ) or parts[2] not in {"report.html", "report.json", "hydropathy.png", "disorder.png",
                    "positions.png", "structure.png", "ligands.png"}:
                self.send_error(404)
                return
            file = output_root / parts[1] / parts[2]
            if not file.is_file():
                self.send_error(404)
                return
            mime = {"report.html": "text/html; charset=utf-8", "report.json": "application/json",
                    "hydropathy.png": "image/png", "disorder.png": "image/png",
                    "positions.png": "image/png", "structure.png": "image/png",
                    "ligands.png": "image/png"}[parts[2]]
            self._send(200, file.read_bytes(), mime)

        def do_POST(self) -> None:
            if urlsplit(self.path).path != "/run" or self.headers.get_content_type() != "application/x-www-form-urlencoded":
                self.send_error(400)
                return
            try:
                size = int(self.headers.get("Content-Length", "0"))
                if size < 1 or size > MAX_INPUT_BYTES * 3:
                    raise SequenceError("submission is empty or exceeds the 100 KB input limit")
                from urllib.parse import parse_qs

                raw = self.rfile.read(size).decode("utf-8", errors="strict")
                fields = parse_qs(raw, keep_blank_values=True)
                if (
                    set(fields) - {"sequence", "accession"}
                    or len(fields.get("sequence", [])) > 1
                    or len(fields.get("accession", [])) > 1
                ):
                    raise SequenceError("submit at most one sequence and one accession")
                text = (fields.get("sequence") or [""])[0]
                accession = (fields.get("accession") or [""])[0].strip().upper()
                if not text.strip() and not accession:
                    raise SequenceError("provide either a protein sequence or a UniProt accession")
                token = secrets.token_hex(16)
                folder = output_root / token
                folder.mkdir(mode=0o700, parents=True)
                source = folder / "input.fasta"
                source.write_text(text, encoding="utf-8")
                try:
                    # This server is documented root-mounted (form action "/run"), so the
                    # report's "Analyse another protein" link must point at "/"; the
                    # default "../../" happens to resolve the same way here, but stating
                    # it keeps the link correct if the report path ever changes.
                    generate_report(source, folder, accession=accession, home_url="/")
                finally:
                    source.unlink(missing_ok=True)
            except (SequenceError, UnicodeError, OSError, ValueError) as exc:
                message = f"<p role='alert'>Report not generated: {html.escape(str(exc))}</p>"
                self._send(400, PAGE.format(message=message).encode())
                return
            self.send_response(303)
            self.send_header("Location", f"/results/{token}/report.html")
            self.send_header("Content-Length", "0")
            self.send_header("Cache-Control", "no-store")
            self.end_headers()

    return Handler


def main() -> None:
    parser = argparse.ArgumentParser(description="Local sequence-report web server (no built-in auth)")
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--output", type=Path, default=Path.home() / "protein-reports")
    args = parser.parse_args()
    # Default process umask keeps submissions/results private to the service account.
    os.umask(0o077)
    with ThreadingHTTPServer(("127.0.0.1", args.port), make_handler(args.output)) as server:
        print(f"Serving locally on http://127.0.0.1:{args.port}/", flush=True)
        server.serve_forever()


if __name__ == "__main__":
    main()
