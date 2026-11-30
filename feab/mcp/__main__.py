"""Start the MCP server: `python -m feab.mcp [--transport stdio|streamable-http] [--host H] [--port P] [--token T]
[--no-token] [--workdir D]`.

stdio (default) needs no token: only the client that started the server talks to it. streamable-http ALWAYS needs a
token, also on loopback (other programs and users of this computer can reach a loopback port): every request must send
`Authorization: Bearer <token>`. The token comes from `--token`, else the variable FEAB_MCP_TOKEN, else the token file
`token_file()` (made with a random token at the first start, readable by the user only). `--no-token` switches the
token off on loopback only, with a warning. On loopback the Host / Origin headers are also checked (DNS rebinding).
The tools read and write files and start calculations.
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
        return None, "feab.mcp: --no-token - any program on this computer can call the tools"
    if token:
        return token, ""
    env = os.environ.get("FEAB_MCP_TOKEN")
    if env:
        return env, ""
    path = path or token_file()
    return file_token(path), f"feab.mcp: token in {path} (send the header Authorization: Bearer <token>)"


def http_app(srv, host: str, token: str | None):
    from mcp.server.transport_security import TransportSecuritySettings
    if is_loopback(host):
        h = f"[{host}]" if ":" in host and not host.startswith("[") else host
        hosts = sorted({"127.0.0.1", "localhost", "[::1]", h})
        sec = TransportSecuritySettings(enable_dns_rebinding_protection=True, allowed_hosts=[f"{x}:*" for x in hosts],
                                        allowed_origins=[f"http://{x}:*" for x in hosts])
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
                    "else the token file of the user)")
    ap.add_argument("--no-token", action="store_true", help="HTTP on loopback without a token (not recommended)")
    ap.add_argument("--workdir", default=None, help="folder for the mesh and solver files (default: a new temporary folder)")
    a = ap.parse_args(argv)
    try:
        import mcp  # noqa: F401
    except ImportError:
        print("feab.mcp: the package 'mcp' is not installed. Install it with: pip install \"feab[mcp]\" (or pip install mcp)",
              file=sys.stderr)
        return 3
    token = None
    if a.transport == "streamable-http":
        try:
            token, note = http_token(a.host, a.token, a.no_token)
        except (ValueError, OSError) as e:
            print(f"feab.mcp: {e}", file=sys.stderr)
            return 2
        if note:
            print(note, file=sys.stderr)
    from feab.mcp.server import build_server
    srv = build_server(workdir=a.workdir)
    try:
        if a.transport == "stdio":
            srv.run("stdio")
        else:
            import uvicorn
            uvicorn.run(http_app(srv, a.host, token), host=a.host, port=a.port, log_level="warning")
    finally:
        srv.feab_host.close()                       # the compute worker ends, the temporary folder is removed
    return 0


if __name__ == "__main__":
    sys.exit(main())
