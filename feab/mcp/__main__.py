"""Start the MCP server: `python -m feab.mcp [--transport stdio|streamable-http] [--host H] [--port P] [--token T]
[--no-token] [--ssl-certfile F --ssl-keyfile F] [--insecure-http] [--workdir D] [--allow-dir D ...]`.

stdio (default) needs no token: only the client that started the server talks to it. streamable-http ALWAYS needs a
token, also on loopback (other programs and users of this computer can reach a loopback port): every request must send
`Authorization: Bearer <token>`. The token comes from `--token`, else the variable FEAB_MCP_TOKEN, else the token file
`token_file()` (made with a random token at the first start, readable by the user only). `--token` gives a warning:
other users of the computer can read the command line. `--no-token` switches the token off on loopback only, with a
warning. On loopback the Host / Origin headers are also checked (DNS rebinding).

A host that is not loopback needs TLS, or the token would travel in clear text: `--ssl-certfile` (and `--ssl-keyfile`)
make the server speak HTTPS; `--insecure-http` allows plain HTTP, with a warning, for a server behind a reverse proxy
that terminates TLS. The tools read and write files and start calculations.

The tools write files only into the work folder, the folder of the open project, the folder the server was started in
(these two not when they are the root of a drive, the home folder or a folder of the system or of the program: `too_wide`)
and the folders of `--allow-dir` (more than once) or of the variable FEAB_MCP_ALLOW_DIRS (`feab.mcp.server.allowed_dirs`).

Without the package `mcp` the server stops with the pip command for the Python that runs it, with the full path of
this FEAB folder (`install_hint`): FEAB is not on PyPI, so `pip install feab[...]` would fetch a foreign package.
"""
from __future__ import annotations

import argparse
import hmac
import os
import secrets
import sys
from pathlib import Path

DEFAULT_PORT = 8767
LOCAL = {"127.0.0.1", "::1", "localhost"}
ROOT = Path(__file__).resolve().parents[2]               # the FEAB folder


def is_loopback(host: str) -> bool:
    if host in LOCAL:
        return True
    import ipaddress
    try:
        return ipaddress.ip_address(host.strip("[]")).is_loopback
    except ValueError:
        return False


class BearerAuth:
    """ASGI middleware: only requests with `Authorization: Bearer <token>` pass, the others get 401."""

    def __init__(self, app, token: str):
        self.app = app
        self.expected = f"Bearer {token}".encode()

    async def __call__(self, scope, receive, send):
        if scope.get("type") == "http":
            got = next((v for k, v in scope.get("headers") or [] if k.lower() == b"authorization"), b"")
            if not hmac.compare_digest(got, self.expected):
                body = b"missing or wrong token (header Authorization: Bearer <token>)"
                await send({"type": "http.response.start", "status": 401,
                            "headers": [(b"content-type", b"text/plain"), (b"www-authenticate", b"Bearer"),
                                        (b"content-length", str(len(body)).encode())]})
                await send({"type": "http.response.body", "body": body})
                return
        await self.app(scope, receive, send)


def token_file() -> Path:
    """The token file of the HTTP transport: %LOCALAPPDATA%/FEAB (Windows) or $XDG_CONFIG_HOME/feab (else ~/.config/feab)."""
    if os.name == "nt":
        base = Path(os.environ.get("LOCALAPPDATA") or Path.home() / "AppData" / "Local") / "FEAB"
    else:
        base = Path(os.environ.get("XDG_CONFIG_HOME") or Path.home() / ".config") / "feab"
    return base / "mcp-http.token"


def file_token(path: Path | None = None) -> str:
    """The token of the token file; a new random token (256 bits) when the file is missing or empty. The file is made
    with the mode 0600 (on Windows the folder in the user profile is readable by the user only)."""
    path = path or token_file()
    if path.is_file():
        tok = path.read_text(encoding="ascii").strip()
        if tok:
            return tok
    path.parent.mkdir(parents=True, exist_ok=True)
    tok = secrets.token_urlsafe(32)
    tmp = path.with_suffix(".tmp")
    if tmp.exists():
        tmp.unlink()
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "w", encoding="ascii") as f:
        f.write(tok + "\n")
    os.replace(tmp, path)
    return tok


def http_token(host: str, token: str | None, no_token: bool, path: Path | None = None) -> tuple[str | None, str]:
    """-> (token or None, message for stderr). Raises ValueError when --no-token is given for a host that is not loopback."""
    if no_token:
        if not is_loopback(host):
            raise ValueError(f"host {host} is not this computer: --no-token is refused, a token is required")
        return None, ("feab.mcp: warning - --no-token: any program on this computer (on a shared computer also the other "
                      "users) can call the tools without a token and so read and write your files")
    if token:
        return token, ("feab.mcp: warning - other users of this computer can read the command line (ps, "
                       "/proc/<pid>/cmdline) and so the --token; give it in the variable FEAB_MCP_TOKEN instead, or leave "
                       "out --token to use the token file of the user")
    env = os.environ.get("FEAB_MCP_TOKEN")
    if env:
        return env, ""
    path = path or token_file()
    return file_token(path), f"feab.mcp: token in {path} (send the header Authorization: Bearer <token>)"


def http_tls(host: str, certfile: str | None, keyfile: str | None, insecure: bool) -> tuple[dict, str]:
    """-> (TLS arguments of `uvicorn.run`, message for stderr). Raises ValueError for a host that is not loopback without
    TLS (the token would travel in clear text) unless `insecure` (plain HTTP behind a reverse proxy that terminates TLS),
    and for a key without a certificate or a file that does not exist."""
    if keyfile and not certfile:
        raise ValueError("--ssl-keyfile needs --ssl-certfile (the certificate of the key)")
    for f in (certfile, keyfile):
        if f and not Path(f).is_file():
            raise ValueError(f"no such file: {f}")
    if certfile:
        return {"ssl_certfile": certfile, **({"ssl_keyfile": keyfile} if keyfile else {})}, ""
    if is_loopback(host):
        return {}, ""
    if not insecure:
        raise ValueError(f"host {host} is not this computer: plain HTTP would send the token and all data unencrypted. "
                         "Give --ssl-certfile and --ssl-keyfile (HTTPS), or --insecure-http when a reverse proxy in "
                         "front of the server terminates TLS")
    return {}, (f"feab.mcp: WARNING - --insecure-http: the server on {host} speaks plain HTTP, the token and all data "
                "travel unencrypted. Use it only behind a reverse proxy that terminates TLS (HTTPS) for the clients")


def install_hint() -> str:
    """The command that installs the MCP packages into the Python running FEAB: this FEAB folder with the extra `mcp`
    (by its full path; FEAB is not on PyPI), else the packages mcp and uvicorn."""
    from feab.modules import pip_install
    if (ROOT / "pyproject.toml").is_file():
        return pip_install("-e", f'"{ROOT}[mcp]"')
    return pip_install("mcp", "uvicorn")


def http_app(srv, host: str, token: str | None):
    from mcp.server.transport_security import TransportSecuritySettings
    if is_loopback(host):
        h = f"[{host}]" if ":" in host and not host.startswith("[") else host
        hosts = sorted({"127.0.0.1", "localhost", "[::1]", h})
        sec = TransportSecuritySettings(enable_dns_rebinding_protection=True, allowed_hosts=[f"{x}:*" for x in hosts],
                                        allowed_origins=[f"{s}://{x}:*" for s in ("http", "https") for x in hosts])
    else:
        sec = TransportSecuritySettings(enable_dns_rebinding_protection=False)   # the token protects
    app = srv.streamable_http_app(transport_security=sec, host=host)
    return BearerAuth(app, token) if token else app


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m feab.mcp", description="MCP server of FEAB (one tool per session command)")
    ap.add_argument("--transport", choices=("stdio", "streamable-http"), default="stdio")
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=DEFAULT_PORT)
    ap.add_argument("--token", default=None, help="token of the HTTP transport (default: the variable FEAB_MCP_TOKEN, "
                    "else the token file of the user; other users can read a token on the command line)")
    ap.add_argument("--no-token", action="store_true", help="HTTP on loopback without a token (not recommended)")
    ap.add_argument("--ssl-certfile", default=None, help="TLS certificate (PEM): the HTTP transport speaks HTTPS")
    ap.add_argument("--ssl-keyfile", default=None, help="private key (PEM) of the TLS certificate")
    ap.add_argument("--insecure-http", action="store_true", help="plain HTTP on a host that is not loopback: only behind a "
                    "reverse proxy that terminates TLS (the token travels unencrypted)")
    ap.add_argument("--workdir", default=None, help="folder for the mesh and solver files (default: a new temporary folder)")
    ap.add_argument("--allow-dir", action="append", default=[], metavar="DIR",
                    help="a further folder the tools may write files into (more than once; also the variable FEAB_MCP_ALLOW_DIRS); "
                         "always allowed: the work folder, the folder of the open project and the folder the server starts in "
                         "(these two not when they are the root of a drive, the home folder or a folder above it, or a folder "
                         "of the system or of the program)")
    a = ap.parse_args(argv)
    try:
        import mcp  # noqa: F401
    except ImportError:
        print(f"feab.mcp: the package 'mcp' is not installed. Install it into this Python with: {install_hint()}",
              file=sys.stderr)
        return 3
    token, tls = None, {}
    if a.transport == "streamable-http":
        try:
            tls, tls_note = http_tls(a.host, a.ssl_certfile, a.ssl_keyfile, a.insecure_http)
            token, note = http_token(a.host, a.token, a.no_token)
        except (ValueError, OSError) as e:
            print(f"feab.mcp: {e}", file=sys.stderr)
            return 2
        for n in (tls_note, note):
            if n:
                print(n, file=sys.stderr)
    from feab.mcp.server import build_server
    srv = build_server(workdir=a.workdir, allow_dirs=a.allow_dir)
    try:
        if a.transport == "stdio":
            srv.run("stdio")
        else:
            import uvicorn
            uvicorn.run(http_app(srv, a.host, token), host=a.host, port=a.port, log_level="warning", **tls)
    finally:
        srv.feab_host.close()                       # the compute worker ends, the temporary folder is removed
    return 0


if __name__ == "__main__":
    sys.exit(main())
