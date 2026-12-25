"""Standalone HTTP server for Cloud Run and self-hosting.

Runs the full ``danioprime`` web workbench natively in CPython with zero
third-party web framework dependencies (stdlib ``ThreadingHTTPServer`` only),
so ``pyproject.toml`` retains ``dependencies = []`` and the exact same pure
Python wheel powers both GitHub Pages (Pyodide WebAssembly) and Cloud Run.

Usage::

    danioprime serve --host 0.0.0.0 --port 8080

Endpoints
---------
* ``GET /`` and static assets from ``docs/`` (or ``--static-dir``)
* ``GET /api/health``    — liveness & native-engine detection for the frontend
* ``GET /api/metadata``  — presets, tails, assemblies, HCR amplifiers
* ``POST /api/run``      — executes :func:`danioprime.webapp.run` natively
* ``POST /api/fetch``    — server-side locus/transcript/dual-strain fetch
  (GRCz12tu, GRCz13ab, danRer11 via NCBI Datasets, UCSC GenArk, and Ensembl)
"""

from __future__ import annotations

import http.server
import json
import mimetypes
import os
import signal
import sys
import urllib.parse
from pathlib import Path
from typing import Any

from . import __version__
from .design.regions import parse_interval
from .errors import DanioPrimeError, RegionError
from .genome.remote import (
    Locus,
    fetch_locus,
    fetch_transcript,
    resolve_assembly,
)
from .sequence import _apply_softmask_case
from .specificity.external import available_aligners
from .variants.dual_strain import compare_strain_loci
from .variants.sources import assembly_warning
from .webapp import run as webapp_run
from .webapp import ui_metadata

MAX_BODY_BYTES = 16 * 1024 * 1024  # 16 MiB cap on POST payloads


def _default_static_dir() -> Path:
    """Locate ``docs/`` (or ``web/``) relative to the package or working directory."""
    env_dir = os.environ.get("DANIOPRIME_STATIC_DIR")
    if env_dir and Path(env_dir).is_dir():
        return Path(env_dir).resolve()
    here = Path(__file__).resolve()
    candidates = [
        here.parents[2] / "docs",
        here.parents[2] / "web",
        Path.cwd() / "docs",
        Path.cwd() / "web",
        Path("/app/docs"),
    ]
    for path in candidates:
        if (path / "index.html").is_file():
            return path.resolve()
    return candidates[0]


def _locus_to_fasta(locus: Locus, wrap: int = 70) -> str:
    rec = locus.to_record()
    body = _apply_softmask_case(rec.seq, rec.softmask)
    wrapped = "\n".join(body[i : i + wrap] for i in range(0, len(body), wrap))
    return f">{rec.name} {rec.description}\n{wrapped}\n"


def _discover_ohnologs(symbol: str, *, timeout: float = 5.0) -> list[dict[str, Any]]:
    """Best-effort zebrafish ohnolog / paralog lookup via Ensembl REST.

    Returns up to 3 candidate paralog symbols (prioritising teleost ``a``/``b``
    ohnolog counterparts such as ``myo7aa`` <-> ``myo7ab``) so the web UI can
    offer a one-click Avoid-Panel load without ever failing the primary fetch.
    """
    import urllib.request

    sym = symbol.strip()
    if not sym or ":" in sym:
        return []
    candidates: list[dict[str, Any]] = []
    seen: set[str] = {sym.lower()}

    # Fast check for classic teleost a/b ohnolog sibling (e.g. myo7aa -> myo7ab)
    low = sym.lower()
    if len(low) >= 4 and low[-1] in {"a", "b"} and low[-2].isalpha():
        sibling = sym[:-1] + ("b" if low[-1] == "a" else "a")
        try:
            url = (
                "https://rest.ensembl.org/lookup/symbol/danio_rerio/"
                f"{urllib.parse.quote(sibling)}?content-type=application/json"
            )
            req = urllib.request.Request(url, headers={"User-Agent": f"danioprime/{__version__}"})
            with urllib.request.urlopen(req, timeout=min(timeout, 4.0)) as resp:
                info = json.loads(resp.read().decode("utf-8"))
            if info.get("id") and info.get("display_name"):
                disp = str(info["display_name"])
                if disp.lower() not in seen:
                    seen.add(disp.lower())
                    candidates.append(
                        {
                            "symbol": disp,
                            "ensembl_id": str(info["id"]),
                            "kind": "ohnolog",
                            "description": str(info.get("description") or "").split("[")[0].strip(),
                        }
                    )
        except Exception:  # noqa: BLE001 - best-effort enrichment
            pass

    if candidates:
        return candidates

    # Fallback: query Ensembl paralogues for the primary gene symbol
    try:
        url = (
            "https://rest.ensembl.org/homology/symbol/danio_rerio/"
            f"{urllib.parse.quote(sym)}?type=paralogues;sequence=none;content-type=application/json"
        )
        req = urllib.request.Request(url, headers={"User-Agent": f"danioprime/{__version__}"})
        with urllib.request.urlopen(req, timeout=min(timeout, 5.0)) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        homs = (data.get("data") or [{}])[0].get("homologies") or []
        scored = sorted(
            (
                (float((h.get("target") or {}).get("perc_id") or 0.0), str((h.get("target") or {}).get("id") or ""))
                for h in homs
                if (h.get("target") or {}).get("species") == "danio_rerio"
            ),
            reverse=True,
        )
        for perc_id, gid in scored[:2]:
            if not gid or perc_id < 35.0:
                continue
            lurl = f"https://rest.ensembl.org/lookup/id/{urllib.parse.quote(gid)}?content-type=application/json"
            lreq = urllib.request.Request(lurl, headers={"User-Agent": f"danioprime/{__version__}"})
            with urllib.request.urlopen(lreq, timeout=min(timeout, 4.0)) as lresp:
                ginfo = json.loads(lresp.read().decode("utf-8"))
            disp = str(ginfo.get("display_name") or "").strip()
            if disp and disp.lower() not in seen:
                seen.add(disp.lower())
                candidates.append(
                    {
                        "symbol": disp,
                        "ensembl_id": gid,
                        "perc_id": round(perc_id, 1),
                        "kind": "paralog",
                        "description": str(ginfo.get("description") or "").split("[")[0].strip(),
                    }
                )
    except Exception:  # noqa: BLE001 - best-effort enrichment
        pass
    return candidates


def handle_fetch_request(payload: dict[str, Any], *, transport: Any = None) -> dict[str, Any]:
    """Execute a server-side gene or region fetch on GRCz12tu, GRCz13ab, or danRer11."""
    target = str(payload.get("target") or "").strip()
    if not target:
        return {"ok": False, "error": "enter a gene symbol (e.g. myo7aa) or region (e.g. chr18:3405001-3406000)"}

    assembly = str(payload.get("assembly") or "GRCz12tu").strip()
    source = str(payload.get("source") or "auto").strip().lower()
    flank = max(0, min(20_000, int(payload.get("flank") or 1500)))
    is_transcript = bool(payload.get("transcript"))
    dual_strain = bool(payload.get("dual_strain"))
    timeout = float(payload.get("timeout") or 30.0)
    base_url = str(payload.get("base_url") or "")

    warnings: list[str] = []
    asm_warn = assembly_warning(assembly)
    if asm_warn:
        warnings.append(asm_warn)

    try:
        if is_transcript:
            locus = fetch_transcript(
                target,
                kind=str(payload.get("transcript_type") or "cdna"),
                transport=transport,
                timeout=timeout,
                base_url=base_url,
            )
            resp_tx: dict[str, Any] = {
                "ok": True,
                "fasta": _locus_to_fasta(locus),
                "locus": locus.to_dict(),
                "warnings": [*warnings, *locus.warnings],
            }
            if transport is None and not payload.get("skip_ohnologs"):
                resp_tx["ohnologs"] = _discover_ohnologs(target, timeout=min(timeout, 5.0))
            return resp_tx

        chrom = start = end = None
        parsed_chrom, interval = (None, None)
        try:
            parsed_chrom, interval = parse_interval(target)
        except RegionError:
            pass

        if interval is not None:
            if parsed_chrom is None:
                return {
                    "ok": False,
                    "error": f"{target!r} needs a chromosome prefix, e.g. chr18:{target}",
                }
            chrom, start, end = parsed_chrom, interval.start + 1, interval.end
            chosen_source = "ucsc" if source == "auto" else source
            locus = fetch_locus(
                target,
                source=chosen_source,
                genome=assembly,
                chrom=chrom,
                start=start,
                end=end,
                transport=transport,
                timeout=timeout,
                base_url=base_url,
            )
            return {
                "ok": True,
                "fasta": _locus_to_fasta(locus),
                "locus": locus.to_dict(),
                "warnings": [*warnings, *locus.warnings],
            }

        # Symbol fetch: prefer NCBI Datasets + UCSC GenArk for GRCz12tu / GRCz13ab,
        # falling back to Ensembl REST if NCBI has no annotation for the symbol.
        asm_info = resolve_assembly(assembly)
        canonical = asm_info.name if asm_info else assembly
        if source == "auto":
            if canonical in {"GRCz12tu", "GRCz13ab"}:
                try:
                    locus = fetch_locus(
                        target,
                        source="ncbi",
                        genome=canonical,
                        flank=flank,
                        transport=transport,
                        timeout=timeout,
                        base_url=base_url,
                    )
                except DanioPrimeError:
                    locus = fetch_locus(
                        target,
                        source="ensembl",
                        genome=canonical,
                        flank=flank,
                        transport=transport,
                        timeout=timeout,
                        base_url=base_url,
                    )
                    warnings.append(
                        f"NCBI Datasets lookup failed for {target!r} on {canonical}; "
                        f"fetched from Ensembl REST ({locus.assembly}) instead."
                    )
            else:
                locus = fetch_locus(
                    target,
                    source="ensembl",
                    genome=canonical,
                    flank=flank,
                    transport=transport,
                    timeout=timeout,
                    base_url=base_url,
                )
        else:
            locus = fetch_locus(
                target,
                source=source,
                genome=canonical,
                flank=flank,
                transport=transport,
                timeout=timeout,
                base_url=base_url,
            )

        response: dict[str, Any] = {
            "ok": True,
            "fasta": _locus_to_fasta(locus),
            "locus": locus.to_dict(),
            "warnings": [*warnings, *locus.warnings],
        }
        if transport is None and not payload.get("skip_ohnologs"):
            response["ohnologs"] = _discover_ohnologs(target, timeout=min(timeout, 5.0))

        if dual_strain:
            other_asm = "GRCz13ab" if canonical != "GRCz13ab" else "GRCz12tu"
            try:
                sec = fetch_locus(
                    target,
                    source="ncbi",
                    genome=other_asm,
                    flank=flank,
                    transport=transport,
                    timeout=timeout,
                    base_url=base_url,
                )
                comp = compare_strain_loci(locus.to_record(), sec.to_record())
                response["secondary_fasta"] = _locus_to_fasta(sec)
                response["secondary_locus"] = sec.to_dict()
                response["dual_strain"] = comp.to_dict()
            except DanioPrimeError as exc:
                response["warnings"].append(
                    f"Dual-strain fetch for {other_asm} could not complete: {exc}"
                )
        return response
    except DanioPrimeError as exc:
        return {"ok": False, "error": str(exc)}
    except (ValueError, TypeError) as exc:
        return {"ok": False, "error": f"invalid fetch request: {exc}"}


def make_handler(static_dir: Path, *, fetch_transport: Any = None) -> type[http.server.BaseHTTPRequestHandler]:
    """Create a request handler bound to *static_dir*."""
    root = static_dir.resolve()

    class DanioPrimeHandler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def log_message(self, fmt: str, *args: Any) -> None:
            sys.stderr.write(f"[danioprime-server] {self.address_string()} - {fmt % args}\n")

        def _send_bytes(
            self,
            status: int,
            body: bytes,
            content_type: str,
            *,
            cache_control: str = "no-cache",
        ) -> None:
            self.send_response(status)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", cache_control)
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "no-referrer")
            self.end_headers()
            self.wfile.write(body)

        def _send_json(self, status: int, data: Any) -> None:
            raw = json.dumps(data).encode("utf-8")
            self._send_bytes(
                status,
                raw,
                "application/json; charset=utf-8",
                cache_control="no-store",
            )

        def _read_json_body(self) -> dict[str, Any] | None:
            length_s = self.headers.get("Content-Length", "0")
            try:
                length = int(length_s)
            except ValueError:
                self._send_json(400, {"ok": False, "error": "invalid Content-Length"})
                return None
            if length < 0 or length > MAX_BODY_BYTES:
                self._send_json(413, {"ok": False, "error": "request payload exceeds 16 MB limit"})
                return None
            raw = self.rfile.read(length) if length else b"{}"
            try:
                parsed = json.loads(raw.decode("utf-8"))
            except (UnicodeDecodeError, json.JSONDecodeError) as exc:
                self._send_json(400, {"ok": False, "error": f"malformed JSON body: {exc}"})
                return None
            if not isinstance(parsed, dict):
                self._send_json(400, {"ok": False, "error": "JSON body must be an object"})
                return None
            return parsed

        def do_GET(self) -> None:  # noqa: N802
            parsed = urllib.parse.urlsplit(self.path)
            path = parsed.path

            if path == "/api/health":
                self._send_json(
                    200,
                    {
                        "ok": True,
                        "service": "danioprime",
                        "version": __version__,
                        "engine": "native-python",
                        "python": ".".join(map(str, sys.version_info[:3])),
                        "aligners": {k: bool(v) for k, v in available_aligners().items()},
                    },
                )
                return

            if path == "/api/metadata":
                self._send_json(200, ui_metadata())
                return

            # Static file serving from static_dir (defaults to docs/)
            rel = "index.html" if path in {"", "/"} else path.lstrip("/")
            if rel == "favicon.ico":
                if (root / "favicon.png").is_file():
                    rel = "favicon.png"
                elif (root / "favicon.svg").is_file():
                    rel = "favicon.svg"
            try:
                target = (root / rel).resolve()
                target.relative_to(root)
            except ValueError:
                self._send_bytes(403, b"Forbidden", "text/plain; charset=utf-8")
                return

            if not target.is_file():
                self._send_bytes(404, b"Not Found", "text/plain; charset=utf-8")
                return

            ctype, _ = mimetypes.guess_type(target.name)
            if target.suffix == ".js" or target.suffix == ".mjs":
                ctype = "application/javascript; charset=utf-8"
            elif target.suffix == ".svg":
                ctype = "image/svg+xml"
            elif target.suffix == ".png":
                ctype = "image/png"
            elif target.suffix == ".html":
                ctype = "text/html; charset=utf-8"
            elif target.suffix == ".whl":
                ctype = "application/octet-stream"
            elif not ctype:
                ctype = "application/octet-stream"

            cache = (
                "public, max-age=3600"
                if target.suffix in {".whl", ".svg", ".png"}
                else "no-cache"
            )
            self._send_bytes(200, target.read_bytes(), ctype, cache_control=cache)

        def do_POST(self) -> None:  # noqa: N802
            path = urllib.parse.urlsplit(self.path).path
            body = self._read_json_body()
            if body is None:
                return
            if path == "/api/run":
                result = webapp_run(body)
                self._send_json(200, result)
                return
            if path == "/api/fetch":
                result = handle_fetch_request(body, transport=fetch_transport)
                self._send_json(200, result)
                return
            self._send_json(404, {"ok": False, "error": f"unknown endpoint {path}"})

    return DanioPrimeHandler


def create_server(
    host: str = "0.0.0.0",
    port: int | None = None,
    *,
    static_dir: str | Path | None = None,
    fetch_transport: Any = None,
) -> http.server.ThreadingHTTPServer:
    """Instantiate the threaded HTTP server without starting the serve loop."""
    resolved_port = int(os.environ.get("PORT", "8080")) if port is None else int(port)
    sdir = Path(static_dir).resolve() if static_dir else _default_static_dir()
    handler = make_handler(sdir, fetch_transport=fetch_transport)
    return http.server.ThreadingHTTPServer((host, resolved_port), handler)


def serve(
    host: str = "0.0.0.0",
    port: int | None = None,
    *,
    static_dir: str | Path | None = None,
) -> int:
    """Run the standalone HTTP server until interrupted (SIGINT / SIGTERM)."""
    sdir = Path(static_dir).resolve() if static_dir else _default_static_dir()
    server = create_server(host, port, static_dir=sdir)
    bound_host, bound_port = server.server_address[:2]
    sys.stderr.write(
        f"danioprime {__version__} server listening on http://{bound_host}:{bound_port} "
        f"(static: {sdir})\n"
    )
    sys.stderr.flush()

    def _stop(_signum: int, _frame: Any) -> None:
        raise KeyboardInterrupt

    signal.signal(signal.SIGTERM, _stop)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        sys.stderr.write("\ndanioprime server stopped.\n")
    finally:
        server.server_close()
    return 0


__all__ = ["create_server", "handle_fetch_request", "make_handler", "serve"]
