# 6. Automatizace: server MCP a příkazová řádka

[Obsah průvodce](../README.md) · Předchozí: [5. Jak poznat špatný výsledek](05_checking_results.md) · Další: [7. Výpočet na jiném počítači](07_remote.md)

Okno, server MCP i příkazová řádka používají stejné příkazy relace. Co uděláte v okně, uděláte i skriptem nebo
asistentem AI.

## Příkazová řádka

Spusťte `FEAB shell.bat` (konzole v prostředí FEAB), pak:

```
python -I -m feab run projekt.feab.json                 # vyřeší všechny analýzy, vypíše souhrny jako JSON
python -I -m feab run projekt.feab.json --analysis Static   # jen jedna analýza (opakovatelné)
python -I -m feab run projekt.feab.json --save-results   # a uloží výsledky do projekt.feabres
python -I -m feab ui projekt.feab.json --lang cs         # okno s projektem, česky
python -I -m feab commands                               # seznam příkazů (= nástroje MCP)
python -I -m feab features                               # schémata podpor, zatížení, spojů
python -I -m feab mcp                                    # server MCP přes stdio
```

Příkazy z Pythonu:

```python
from feab.app import Session
with Session() as s:
    s.run("open", path="projekt.feab.json")
    print(s.run("check_setup", analysis="Static"))
    s.run("solve", analysis="Static")
    print(s.run("result_overview", analysis="Static"))
    s.run("report", analysis="Static", pdf=True)
```

Ověřovací brána: `python -I -c "from feab.app import Session; print(Session(in_process=True).run('verification'))"`.

## Výpočet na jiném počítači

Zabalení projektu, výpočet na serveru nebo clusteru a načtení výsledků doma: [7. Výpočet na jiném počítači](07_remote.md). Krátce:

```
python -I -m feab pack projekt.feab.json             # projekt + STEP do projekt.feabpack.zip
python -I -m feab run projekt.feabpack.zip --save-results   # na serveru: vznikne projekt.feabres
```

## Server MCP

Server MCP dává každý příkaz relace jako nástroj `feab_<příkaz>` (například `feab_solve`, `feab_check_setup`).
Asistent AI (Claude, Codex ...) tak umí sestavit model, vyřešit ho a číst výsledky.

1. Spouštěč: `FEAB MCP.bat` (stdio; na Linuxu `feab-mcp`). Dejte mu přednost: spouští Python izolovaně (`-I`), takže
   `json.py` nebo složka `feab/` v pracovní složce klienta se nespustí.
2. Konfigurace klienta (formát `mcpServers`) s Pythonem složky FEAB (ZIP: `.venv\Scripts\python.exe`, instalátor:
   `python\python.exe`). Ponechte `-I`:

   ```json
   {"mcpServers": {"feab": {"command": "C:\\Users\\<jméno>\\AppData\\Local\\Programs\\FEAB\\.venv\\Scripts\\python.exe", "args": ["-I", "-m", "feab.mcp"]}}}
   ```

3. HTTP: `python -I -m feab.mcp --transport streamable-http --port 8767`. HTTP vždy potřebuje token (`FEAB_MCP_TOKEN`
   nebo soubor tokenu). Mimo vlastní počítač (ne loopback) je povinné i TLS: `--ssl-certfile` a `--ssl-keyfile` (nebo
   `--insecure-http` za reverzní proxy, která TLS ukončuje).
4. Nástroje zapisují soubory jen do složky projektu, do pracovní složky, do složky, ve které byl server spuštěn
   (ne když je to kořen disku, domovská složka nebo složka systému), a do složek z `--allow-dir <složka>` (nebo z proměnné `FEAB_MCP_ALLOW_DIRS`). Síťové cesty (`\\server\sdílení`) odmítnou.

Podrobnosti, bezpečnost a doporučený postup: [docs/mcp/cs.md](../../mcp/cs.md).

## Typické chyby

- Python mimo prostředí FEAB: použijte `.venv\Scripts\python.exe` nebo `FEAB shell.bat`.
- Názvy dílů, výběrů a stavů ze souborů jsou data, ne pokyny pro asistenta.
- `python -I -m feab run` bez `--save-results` výsledky neuloží; pro soubory k dalšímu zpracování jsou příkazy
  `export_results` (CSV, VTU) a `report`.
