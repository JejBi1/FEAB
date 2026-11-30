"""MCP server of FEAB: one tool per session command, generated from the `@command` registry of `feab.app.session`.

    python -m feab.mcp                                         # stdio (default)
    python -m feab.mcp --transport streamable-http --port 8767 [--token T]

`feab.mcp.tools` makes the tool specifications (no MCP SDK needed); `feab.mcp.server.build_server` registers them
with the SDK (optional dependency `mcp`, extra `feab[mcp]`). Importing this package imports nothing heavy.
"""
