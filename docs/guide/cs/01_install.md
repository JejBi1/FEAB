# 1. Instalace a spuštění

[Obsah průvodce](../README.md) · Další: [2. První výpočet](02_first_analysis.md)

## Co potřebujete

- Windows 10 nebo 11, nebo Linux (x86-64: počítač, školní server, cluster). Práva správce nejsou potřeba.
- Python 3.11 nebo novější. Když chybí, instalátor nabídne Python 3.12 přes `winget`.
- CalculiX (`ccx`) pro to, co počítá CalculiX: nelineární statika (`nonlinear_static`), síť hex20, křížová kontrola
  a skořepiny nebo 2D řezy s nastavením `solver` = `calculix`. Lineární statika, teplo, modální analýza, odezvy, vzpěr,
  pruty, skořepiny a 2D řezy (výchozí `solver` = `feab`) a topologie běží na vlastním jádře FEAB bez CalculiXu.

## Instalace z FEAB-Setup.exe (Windows, bez internetu)

1. Spusťte `FEAB-Setup-<verze>.exe`. Instalátor obsahuje vlastní Python 3.11 a všechny knihovny (okno, server MCP,
   přímý řešič rslab), takže Python ani internet nepotřebujete. Práva správce také ne: FEAB se instaluje do
   `%LOCALAPPDATA%\Programs\FEAB`. Instalaci pro všechny uživatele nabídne úvodní dialog.
2. FEAB spustíte zástupcem **FEAB** na ploše nebo v nabídce Start (zástupce na ploše lze v instalátoru odškrtnout). Ve složce instalace jsou spouštěče `FEAB.bat` (okno),
   `FEAB MCP.bat` (server MCP), `FEAB CLI.bat` (příkazová řádka, například `"FEAB CLI.bat" run projekt.feab.json`)
   a `FEAB shell.bat`.
3. Odinstalace: **Nastavení > Aplikace > FEAB**. Odstraní složky `python`, `feab`, `feab_plugins` a `modules` (i vaše
   pluginy v nich) a soubory, které nainstalovaly instalátory FEAB, i když jste je změnili; ostatní vaše soubory ve
   složce a projekty mimo ni zůstanou.
4. Aktualizace: nový instalátor se instaluje přes starý a nahradí složky `python`, `feab`, `feab_plugins` a `modules`:
   kopii vlastních pluginů mějte jinde a po aktualizaci ji vraťte do `feab_plugins`, ostatní vlastní soubory mějte mimo
   tyto složky (volitelný modul, který jste doinstalovali do `python`, nainstalujte znovu). Nahradí i ostatní soubory,
   které nainstaloval (příklady, dokumentaci), také ty, které jste změnili: změněný soubor uložte pod jiným jménem.
   Instalátor instaluje jen do nové složky, do složky bez souborů a složek FEAB (a bez odinstalátoru jiného programu)
   nebo přes FEAB nainstalovaný instalátorem, ne přes FEAB ze ZIPu nebo z klonu gitu.

Instalátor sestaví `python installer\build_exe.py` (potřebuje Inno Setup 6) do `dist\FEAB-Setup-<verze>-<commit>.exe`.
Obsahuje soubory FEAB, které sleduje git (`--include-untracked` přidá nové soubory). Knihovny mají stejné verze jako
vývojové `.venv`. Z volitelných modulů (`modules/`) instalátor nainstaluje
`feab-fracture` (trhliny), `feab-space` (družice: ohřev na dráze, GMAT, rezervy ECSS), `feab-fatigue` (únava) a `feab-machine`
(kalkulátory strojních součástí); moduly pro křížovou kontrolu s Nastranem a Ansysem ne. Jiný výběr určí `--modules`.
Modul vypnete v okně **Nástroje > Volitelné moduly** (platí od příštího spuštění).

## Instalace ze ZIPu

1. Rozbalte FEAB do složky, kde má zůstat, ve vaší uživatelské složce (například `%LOCALAPPDATA%\Programs\FEAB`).
   Instalace vše uloží do této složky. Nepoužívejte novou složku v kořeni disku: soubory v ní mohou měnit i ostatní
   uživatelé počítače a jejich kód pak běží pod vaším účtem. Na složku mimo vaši uživatelskou složku instalátor
   upozorní.
2. Dvakrát klikněte na `Install FEAB.bat`.
3. Počkejte, až skript vypíše `FEAB is installed`. Skript:
   - najde Python (spouštěč `py`, `python` na PATH nebo obvyklé uživatelské složky),
   - vytvoří virtuální prostředí `.venv` ve složce FEAB,
   - nainstaluje FEAB s oknem a serverem MCP, potom přímý řešič rslab (`--extras ui,mcp,direct`; když rslab nejde
     nainstalovat, FEAB počítá se SciPy a instalátor to vypíše),
   - nainstaluje vyzkoušené verze knihoven (`.github/constraints.txt`); Python, pro který taková verze balíček nemá
     (novější Python), dostane nejnovější verze a instalátor na to upozorní,
   - vytvoří spouštěče `FEAB.bat` (okno), `FEAB MCP.bat` (server MCP), `FEAB shell.bat` (konzole v prostředí)
     a zástupce v nabídce Start a na ploše,
   - ověří, že se spustí Gmsh, a vypíše řešič a který CalculiX a MYSTRAN našel.
4. Nainstalují se i volitelné moduly `feab-fracture`, `feab-space`, `feab-fatigue` a `feab-machine`. Další (křížová kontrola
   s Nastranem a Ansysem): `"Install FEAB.bat" --modules nastran,ansys`. Bez výchozích modulů: `--modules none`; jen jeden:
   `--modules none,fatigue`.

Plán instalace bez změn vypíše `python installer\install.py --dry-run`.
Odinstalace: `Uninstall FEAB.bat` odstraní `.venv`, spouštěče a zástupce. Soubory FEAB a vaše projekty zůstanou.

## Instalace na Linuxu z jednoho souboru (bez internetu)

1. Spusťte `sh FEAB-Setup-<verze>-<commit>-linux-x86_64.run`. Soubor obsahuje vlastní Python 3.11, všechny knihovny a moduly
   `feab-fracture`, `feab-space`, `feab-fatigue` a `feab-machine`; Python, internet ani práva správce nepotřebuje. FEAB se uloží do `~/.local/share/FEAB`, jinou složku
   určí `--target SLOZKA`. Nové vydání nainstalujte stejně přes staré; nahradí složky `python`, `feab`,
   `feab_plugins` a `modules` (kopii vlastních pluginů pak vraťte do `feab_plugins`) a ostatní soubory, které
   nainstaloval, také ty, které jste změnili (změněný příklad nebo skript fronty uložte pod jiným jménem).
2. FEAB spustíte z nabídky aplikací nebo `~/.local/share/FEAB/feab-ui`; příkazová řádka je `feab-cli`, server MCP `feab-mcp`.
3. Když systému chybí knihovny pro okno nebo Gmsh, instalátor je vypíše i s příkazem `apt` (návratový kód 2).
4. Odinstalace: stejný soubor s `--uninstall`. Odstraní složky `python`, `feab`, `feab_plugins` a `modules` (i vaše
   pluginy v nich) a soubory, které nainstalovaly instalátory FEAB, i když jste je změnili; ostatní vaše soubory ve
   složce zůstanou.

Instalátor sestaví `python installer/build_linux.py` (na Windows přes WSL) do `dist/`.

## Instalace na Linuxu ze ZIPu

1. Rozbalte balíček ZIP (`unzip FEAB-<verze>.zip`), například v domovské složce.
2. Spusťte `bash FEAB/installer/install_linux.sh`. Skript:
   - najde Python 3.11 nebo novější (`python3.13` ... `python3`, nebo `FEAB_PYTHON=/cesta/python`),
   - vytvoří `.venv` ve složce FEAB; Python bez `ensurepip` (Debian a Ubuntu bez `python3-venv`) dostane pip
     z bootstrap.pypa.io (jedno vydání pipu, ověřené podle SHA-256), takže správce není potřeba,
   - nainstaluje FEAB s oknem jen tam, kde je displej (server nebo cluster dostane `--extras mcp,direct`), ve
     vyzkoušených verzích knihoven jako na Windows,
   - vytvoří spouštěče `feab-cli` (příkazová řádka), `feab-ui` (okno), `feab-mcp` (server MCP) a s oknem i položku
     v nabídce aplikací,
   - ověří, že se spustí Gmsh. Gmsh potřebuje několik knihoven X a OpenGL (`libGLU`, `libXcursor`, `libXft`,
     `libXinerama`); když chybí, skript to vypíše (návratový kód 2). Požádejte správce
     (`apt install libglu1-mesa libxcursor1 libxft2 libxinerama1`) nebo použijte Python z condy s `gmsh` z conda-forge.
3. Zkouška: `FEAB/feab-cli version`. Výpočet na serveru: [7. Výpočet na jiném počítači](07_remote.md).

Odinstalace: `bash FEAB/installer/install_linux.sh --uninstall`. CalculiX na Linuxu: `conda install -c conda-forge
calculix`, balík `calculix-ccx`, nebo `FEAB_CCX`.

## Kde FEAB hledá CalculiX

Pořadí hledání (`feab/backends/calculix/run.py`):

1. proměnná prostředí `FEAB_CCX` = plná cesta k `ccx` (libovolné sestavení),
2. `tools/calculix/**/ccx_spooles.exe` (také `ccx_pastix`, `ccx_2.23`) ve složce FEAB a v nainstalovaném
   FEA Studiu (`%LOCALAPPDATA%\Programs\FEA Studio`),
3. `ccx_2.23` nebo `ccx` na PATH: jen složky zadané plnou cestou, nikdy pracovní složka; na Windows jen `.exe` (a `.com`).

Balík FEAB CalculiX neobsahuje (licence GPL). Na Windows ho instalátor (`FEAB-Setup.exe` i `Install FEAB.bat` / `--calculix`) umí volitelně stáhnout z `dhondt.de` do `tools\calculix`; bez internetu nebo s jiným buildem nastavte `FEAB_CCX` nebo zkopírujte `ccx` do `tools\calculix`.

## První spuštění

![Úvodní stránka po spuštění](../images/cs/window_start.png)

1. Spusťte `FEAB.bat` nebo zástupce FEAB na ploše či v nabídce Start.
2. Okno je anglicky. Čeština: **View > Language > Čeština** (v češtině **Zobrazení > Jazyk**). Jazyk platí od
   příštího spuštění. Jednorázově: `FEAB.bat --lang cs` nebo proměnná `FEAB_LANG=cs`.
3. Prázdné okno začíná **Úvodní stránkou**:
   - **Nový projekt**, **Otevřít projekt...**, **Importovat STEP...**,
   - **Naposledy otevřené** projekty,
   - **Ukázky: otevřete jednu, hned se vyřeší**: konzola, ohřívaná deska, úhelník s vlastními tvary, rám s posudkem
     EN 1993-1-1, mezní bod metodou délky oblouku, únava konzoly.
4. Klikněte na kartu ukázky. FEAB otevře kopii ukázky a hned ji vyřeší. Okno přepne do fáze **Výsledky**.
5. K úvodní stránce se vrátíte přes **Soubor > Úvodní stránka**.

## Okno ve zkratce

| Část | Kde | K čemu |
|---|---|---|
| Lišta fází | nahoře | **Schéma analýzy**, **Model**, **Sestava**, **Nastavení**, **Výsledky**; vpravo **Kalkulačky** |
| Pás karet | pod lištou fází | tlačítka fáze ve skupinách (například SÍŤ, ANALÝZA, POSUDKY) |
| Strom modelu | vlevo, panel **Model** | geometrie, díly, materiály, výběry, sítě, analýzy; pravé tlačítko = nabídka |
| Vlastnosti | vpravo | formulář vybrané položky, tlačítko **Použít** |
| Výsledky | dole | tabulky **Extrémy**, **Reakce**, **Bezpečnost**, **Tvary**, **Varování**; **Grafy** |
| Zobrazení výsledku | vedle pohledu, jen ve fázi Výsledky | pole, stav, deformace, barevná škála, legenda |
| Hlavička pohledu | nad 3D pohledem | **Plochy / Hrany / Body**, **Výběr z vybraných**, obarvení, **Hrany**, **Nastavení**, **Celý model**, **Sonda**, **Měřit**, **Řez**, **Porovnat** |

Síťování a řešení běží na pozadí. Průběh a tlačítko pro zrušení jsou ve stavovém řádku.
Strom, vlastnosti a příkazy souborů jsou během úlohy zamčené.

## Typické chyby

- **Ukázka se po zavření okna ztratí.** Kopie ukázky leží v dočasné pracovní složce, kterou FEAB při zavření smaže.
  Chcete-li ji ponechat, uložte ji přes **Soubor > Uložit jako...**.
- **Změna jazyka „nefunguje“.** Jazyk platí až od dalšího spuštění.
- **Instalátor nenajde Python.** Alias Microsoft Store (`WindowsApps\python.exe`) se nepočítá. Nainstalujte Python
  z python.org se zaškrtnutým „Add python.exe to PATH“, nebo přijměte nabídku `winget`.
- **Nelineární nebo skořepinový výpočet hlásí, že chybí ccx.** Viz [Kde FEAB hledá CalculiX](#kde-feab-hledá-calculix).
- **Hlášení řešiče jsou anglicky.** To je záměr: zprávy jádra (chyby příkazů, položky kontroly nastavení) zůstávají
  v angličtině i v českém okně.
