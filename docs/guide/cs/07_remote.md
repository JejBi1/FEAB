# 7. Výpočet na jiném počítači

[Obsah průvodce](../README.md) · Předchozí: [6. Automatizace: server MCP a příkazová řádka](06_automation.md) · Další: [8. Nástroje: nápověda ke každému oknu](08_tools.md)

Model, který se nevejde do paměti vašeho počítače, připravíte doma v okně, spočítáte na silnějším stroji (školní server,
cluster) a výsledky otevřete zase doma. Na serveru stačí příkazová řádka, okno tam není potřeba.

## Co rozhoduje o výkonu

FEAB počítá přímým řešičem na procesoru. Rozhoduje hlavně **paměť RAM**, potom počet jader. Grafická karta nepomáhá.
Kolik paměti výpočet potřebuje, ukáže plán paměti ve výpisu řešení (hláška „the factorization needs ... GB“).

| Stroj | Paměť | Poznámka |
|---|---|---|
| Školní server přes SSH | podle serveru | výpočet běží, dokud neskončí |
| MetaCentrum (CESNET) | uzly se stovkami GB | zdarma pro studenty a zaměstnance českých vysokých škol; úlohy přes frontu PBS |

## Postup

![Schéma vzdáleného výpočtu na serveru](../images/cs/sketch_remote.png)

1. **Doma: zabalit.** V okně **Soubor > Zabalit pro jiný počítač...**. Vznikne `projekt.feabpack.zip`: projekt a jeho
   soubory STEP (i STEP pojmenovaných sítí) se relativními cestami. Projekt doma se nemění. Bez okna:
   `python -I -m feab pack projekt.feab.json`.
2. **Na serveru: spočítat.**

   ```
   python -I -m feab run projekt.feabpack.zip --save-results
   ```

   - ZIP se rozbalí do složky `projekt/` vedle něj. Když tam je jiná verze projektu, použije se `projekt_2/`.
   - FEAB vyřeší všechny analýzy (jednu vybere `--analysis Název`) a zapíše `projekt/projekt.feabres`: ZIP se sítěmi
     a výsledky.
   - Když jedna analýza selže, ostatní se spočítají a uloží. Návratový kód je pak 1 a chyba je ve výpisu JSON.
   - `--memory-gb 40` omezí paměť řešiče. Na clusteru zadejte paměť úlohy.
3. **Doma: otevřít.** `projekt.feabres` dejte vedle `projekt.feab.json`. Okno ho načte samo při otevření projektu
   a přepne do fáze **Výsledky**. Jiný soubor výsledků: **Soubor > Načíst výsledky...**. Z Pythonu
   `s.run("load_results")`, asistent `feab_load_results`.

Výsledky otevřené relace uloží **Soubor > Uložit výsledky...** (příkaz `save_results`, jen aktuální analýzy).

## Kontroly při načtení

- **Verze.** Oba počítače potřebují stejnou verzi kódu, který počítá. Verzi a otisk toho kódu vypíše
  `python -I -m feab version`. Rozdíly jen v okně, zprávě, MCP nebo příkazové řádce nevadí. Soubor jiné verze FEAB odmítne,
  protože výsledky by mohly být v jiném tvaru. Okno se zeptá, zda ho přesto načíst; příkaz má `other_version=true`.
- **Vstupy.** Výsledek se převezme jen tehdy, když patří k otevřenému projektu: síť (nastavení a obsah souboru STEP,
  ne jeho umístění), materiály, výběry, analýza a analýzy, ze kterých bere vstupy. Výsledky projektu, který se od
  zabalení změnil, se nenačtou; okno je vypíše jako „nepřevzato“. Paměť řešiče (`--memory-gb`) výsledky nemění.
- **Síť.** Spolu s výsledky se načte síť ze serveru. Gmsh na jiném počítači může stejnou síť očíslovat jinak, výsledky
  patří k síti, na které vznikly.

## Instalace na Linux

FEAB na server nainstalujte podle [kapitoly 1](01_install.md#linux-ze-zipu). Práva správce nejsou potřeba. Skript potřebuje
Python 3.11 nebo novější; na MetaCentru `module add python/3.11...`, nebo Miniforge v domovské složce.
[CalculiX](01_install.md#calculix) je potřeba jen pro nelineární statiku, nelineární dynamiku, sítě hex20 a skořepiny
s `solver` = `calculix`.

Počet vláken: FEAB bere jádra, která úloha dostala (maska afinity procesu), ne všechna jádra uzlu. Proměnné
`NUMBA_NUM_THREADS` a `OMP_NUM_THREADS` mají přednost.

## Cluster s frontou úloh

Skripty pro frontu jsou v `examples/remote/`:

- `feab_pbs.sh` (PBS, MetaCentrum): `qsub -v PACK=/storage/.../projekt.feabpack.zip feab_pbs.sh`
- `feab_slurm.sh` (SLURM): `sbatch --export=ALL,PACK=$HOME/feab/projekt.feabpack.zip feab_slurm.sh`

1. Zkopírujte skript z `examples/remote` jinam: aktualizace FEAB soubory v té složce nahradí.
2. V hlavičce kopie nastavte jádra, paměť a čas.
3. Když FEAB není v `~/FEAB`, nastavte proměnnou `FEAB` na jeho složku (instalace ze ZIPu s `.venv`, nebo složka
   linuxového instalátoru).
4. Odešlete ho příkazem výše. Výsledky `projekt.feabres` (pojmenované podle ZIPu) a výpis `feab_run.json` se objeví vedle
   ZIPu.

Skript počítá v nové soukromé složce (`mktemp -d`) v lokálním scratch uzlu s 85 % paměti úlohy. Python běží izolovaně
(`-I`), takže soubory jiných uživatelů na uzlu se výpočtu neúčastní.

## Typické chyby

- „another version“ při načtení: na serveru je jiná verze FEAB. Nainstalujte tam balíček ze stejného commitu.
- Všechny výsledky „nepřevzato“: projekt doma se po zabalení změnil (zatížení, síť, materiál). Zabalte a spočítejte
  znovu.
- „the factorization needs ... GB, the budget is ... GB“: úloha má málo paměti. Požádejte o víc (`mem=` v PBS,
  `--mem` ve SLURM) nebo zvětšete prvky.
