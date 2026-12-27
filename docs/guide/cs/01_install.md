# 1. Instalace a spuštění

[Obsah průvodce](../README.md) · Další: [2. První výpočet](02_first_analysis.md)

## Kterou instalaci zvolit

| Počítač | Co spustíte | Internet |
|---|---|---|
| Windows 10 nebo 11 | [`FEAB-Setup-<verze>-<commit>.exe`](#windows-instalátor) | není potřeba |
| Windows, ze ZIPu nebo z klonu gitu | [`Install FEAB.bat`](#windows-ze-zipu) | je potřeba |
| Linux x86-64 s glibc 2.34 nebo novější | [`FEAB-Setup-<verze>-<commit>-linux-x86_64.run`](#linux-instalátor) | není potřeba |
| Linux, ze ZIPu nebo z klonu gitu | [`install_linux.sh`](#linux-ze-zipu) | je potřeba |

Žádná instalace nepotřebuje práva správce. Instalátory obsahují vlastní Python a všechny knihovny. Instalace ze ZIPu
potřebuje Python 3.11 nebo novější.

Většina analýz běží bez dalšího programu. CalculiX potřebují jen nelineární analýzy, sítě hex20, křížová kontrola
a skořepiny nebo 2D řezy s nastavením `solver` = `calculix`. Viz [CalculiX](#calculix).

## Windows: instalátor

1. Spusťte `FEAB-Setup-<verze>-<commit>.exe`. FEAB se uloží do `%LOCALAPPDATA%\Programs\FEAB`. Instalaci pro všechny
   uživatele nabídne první dialog.
2. FEAB spustíte zástupcem **FEAB** na ploše nebo v nabídce Start.

Ve složce instalace je také `FEAB CLI.bat` (příkazová řádka, například `"FEAB CLI.bat" run projekt.feab.json`),
`FEAB MCP.bat` (server MCP pro asistenta AI) a `FEAB shell.bat` (konzole v prostředí FEAB).

## Windows: ze ZIPu

1. Rozbalte FEAB do své uživatelské složky, například do `%LOCALAPPDATA%\Programs\FEAB`. V této složce FEAB zůstane.
   Nepoužívejte novou složku v kořeni disku: soubory v ní mohou měnit i ostatní uživatelé počítače a jejich kód pak běží
   pod vaším účtem.
2. Dvakrát klikněte na `Install FEAB.bat`.
3. Počkejte na zprávu `FEAB is installed`.

Skript najde Python, nebo nabídne Python 3.12 přes `winget`. Nainstaluje FEAB s vyzkoušenými verzemi knihoven do `.venv`
ve složce FEAB a vytvoří spouštěče a zástupce. Na konci vypíše řešič a CalculiX, který našel. Přečtěte si jeho varování:

- Bez přímého řešiče rslab počítá FEAB se SciPy, které je pomalejší.
- Velmi nový Python nemusí mít balíček vyzkoušené verze. Pak dostane verzi nejnovější.

Plán instalace bez změn vypíše `python installer\install.py --dry-run`.

## Linux: instalátor

1. Spusťte `sh FEAB-Setup-<verze>-<commit>-linux-x86_64.run`. FEAB se uloží do `~/.local/share/FEAB`; jinou složku určí
   `--target SLOZKA`.
2. FEAB spustíte z nabídky aplikací nebo příkazem `~/.local/share/FEAB/feab-ui`. Příkazová řádka je `feab-cli`, server MCP
   `feab-mcp`.

Když systému chybí knihovna pro okno nebo Gmsh, instalátor vypíše příkaz `apt`, který ji nainstaluje (návratový kód 2).

## Linux: ze ZIPu

1. Rozbalte ZIP, například v domovské složce: `unzip FEAB-<verze>.zip`.
2. Spusťte `bash FEAB/installer/install_linux.sh`.
3. Vyzkoušejte: `FEAB/feab-cli version`.

Skript vytvoří `.venv` ve složce FEAB a spouštěče `feab-cli`, `feab-ui` a `feab-mcp`. Co se hodí vědět:

- Jiný Python určí `FEAB_PYTHON=/cesta/python`. Python bez `ensurepip` (Debian, Ubuntu) dostane pip z bootstrap.pypa.io,
  ověřený podle SHA-256.
- Počítač bez displeje (server, cluster) dostane FEAB bez okna.
- Gmsh potřebuje `libGLU`, `libXcursor`, `libXft` a `libXinerama`. Když chybí (návratový kód 2), požádejte správce
  o `apt install libglu1-mesa libxcursor1 libxft2 libxinerama1`, nebo použijte Python z condy s `gmsh` z conda-forge.

Chcete-li počítat na serveru, čtěte [7. Výpočet na jiném počítači](07_remote.md).

## Volitelné moduly

Každá instalace přidá `feab-fracture` (trhliny), `feab-fatigue` (únava), `feab-machine` (kalkulačky strojních součástí)
a `feab-space` (družice). Křížové kontroly s Nastranem a Ansysem se neinstalují.

- Instalační skripty přijmou jiné moduly: `"Install FEAB.bat" --modules nastran,ansys`. Bez výchozích modulů:
  `--modules none`; jen jeden: `--modules none,fatigue`.
- **Nástroje > Volitelné moduly** modul vypne. Platí to od příštího spuštění.

## Aktualizace a odinstalace

**Aktualizace:** spusťte nový instalátor přes starou instalaci. Nahradí složky `python`, `feab`, `feab_plugins` a `modules`
a všechny soubory, které nainstaloval, i ty, které jste změnili. Před aktualizací:

- zkopírujte vlastní pluginy z `feab_plugins` jinam a potom je vraťte,
- změněný příklad nebo skript fronty uložte pod jiným jménem.

Po aktualizaci znovu nainstalujte modul, který jste sami přidali do `python`. Instalátor pro Windows neinstaluje přes FEAB
ze ZIPu nebo z klonu gitu; zvolte jinou složku.

**Odinstalace:**

| Nainstalováno | Odinstalujete | Co zůstane |
|---|---|---|
| instalátorem pro Windows | **Nastavení > Aplikace > FEAB** | projekty a ostatní soubory, ale ne vlastní pluginy |
| instalátorem pro Linux | stejným souborem s `--uninstall` | projekty a ostatní soubory, ale ne vlastní pluginy |
| `Install FEAB.bat` | `Uninstall FEAB.bat` | soubory FEAB a projekty |
| `install_linux.sh` | `bash FEAB/installer/install_linux.sh --uninstall` | soubory FEAB a projekty |

Uložené obrazy a sítě vašich modelů smaže jen instalátor pro Windows. Jinak tuto složku smažte sami: na Linuxu
`~/.cache/FEAB/models`, ve Windows `%LOCALAPPDATA%\FEAB\models` ([kapitola 9](09_window.md)).

## CalculiX

FEAB CalculiX neobsahuje, protože má licenci GPL-2.0. Na Windows ho umí stáhnout z `dhondt.de` instalátor
i `"Install FEAB.bat" --calculix`. Na Linuxu použijte `conda install -c conda-forge calculix` nebo balík `calculix-ccx`.

FEAB hledá `ccx` v tomto pořadí:

1. proměnná prostředí `FEAB_CCX` s plnou cestou k libovolnému sestavení,
2. `tools/calculix` ve složce FEAB a v nainstalovaném FEA Studiu (`%LOCALAPPDATA%\Programs\FEA Studio`):
   `ccx_spooles`, `ccx_pastix` nebo `ccx_2.23`,
3. `ccx_2.23` nebo `ccx` na PATH, nikdy v pracovní složce.

## První spuštění

![Úvodní stránka po spuštění](../images/cs/window_start.png)

1. Spusťte FEAB. Otevře se **Úvodní stránka**.
2. Pro češtinu zvolte **View > Language > Čeština** a FEAB spusťte znovu. Jen pro jedno spuštění: `FEAB.bat --lang cs`.
3. Klikněte na ukázku: konzola, ohřívaná deska, úhelník, rám, mezní bod nebo únava. FEAB otevře kopii a vyřeší ji. Okno
   přejde do fáze **Výsledky**.
4. Zpět se dostanete přes **Soubor > Úvodní stránka**.

Části okna popisuje [kapitola 9](09_window.md). Teď spočítejte [první díl](02_first_analysis.md).

## Typické chyby

- **Ukázka se po zavření okna ztratí.** FEAB kopii smaže. Chcete-li ji ponechat, použijte **Soubor > Uložit jako...**.
- **Jazyk se nezměnil.** Spusťte FEAB znovu.
- **Instalátor nenajde Python.** Alias z Microsoft Store se nepočítá. Nainstalujte Python z python.org se zaškrtnutým
  „Add python.exe to PATH“, nebo přijměte nabídku `winget`.
- **Nelineární analýza hlásí, že chybí ccx.** Viz [CalculiX](#calculix).
- **Některé zprávy jsou v českém okně anglicky.** Hlášení jiných programů (Gmsh, CalculiX) a názvy příkazů se nepřekládají.
