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

   ZIP se rozbalí do složky `projekt/` vedle něj (když tam je jiná verze projektu, zůstane a použije se `projekt_2/`) a spočítají se všechny analýzy (jednu vybere `--analysis Název`).
   Vznikne `projekt/projekt.feabres`, ZIP se sítěmi a výsledky. Když jedna analýza selže, ostatní se spočítají
   a uloží; návratový kód je pak 1 a chyba je ve výpisu JSON. `--memory-gb 40` omezí paměť řešiče (na clusteru
   na paměť, kterou úloha dostala).
3. **Doma: otevřít.** `projekt.feabres` dejte vedle `projekt.feab.json`. Okno ho načte samo při otevření projektu
   a přepne do fáze **Výsledky**. Jiný soubor výsledků: **Soubor > Načíst výsledky...**. Z Pythonu
   `s.run("load_results")`, asistent `feab_load_results`.

Výsledky otevřené relace uloží **Soubor > Uložit výsledky...** (příkaz `save_results`, jen aktuální analýzy).

## Kontroly při načtení

- **Verze.** Soubor výsledků nese verzi FEAB a otisk kódu, který počítá (okno, report, MCP a příkazová řádka se
  nepočítají; konce řádků Windows a Linux také ne). Soubor jiné verze se odmítne: výsledky by mohly být v jiném tvaru.
  Okno se zeptá, zda ho přesto načíst; příkaz má `other_version=true`. Na server proto dávejte balíček ZIP ze stejného
  commitu jako doma (`installer/Package FEAB.bat`). Verzi a otisk vypíše `python -I -m feab version`.
- **Vstupy.** Výsledek se převezme jen tehdy, když patří k otevřenému projektu: síť (nastavení a obsah souboru STEP,
  ne jeho umístění), materiály, výběry, analýza a analýzy, ze kterých bere vstupy. Výsledky projektu, který se od
  zabalení změnil, se nenačtou; okno je vypíše jako „nepřevzato“. Paměť řešiče (`--memory-gb`) výsledky nemění.
- **Síť.** Spolu s výsledky se načte síť ze serveru. Gmsh na jiném počítači může stejnou síť očíslovat jinak, výsledky
  patří k síti, na které vznikly.

## Instalace na Linux

Práva správce nejsou potřeba. Ve složce FEAB (rozbalený balíček ZIP):

```
bash installer/install_linux.sh            # .venv, spouštěče, kontrola Gmshe a CalculiXu
./feab-cli version
```

Podrobně: [1. Instalace](01_install.md#instalace-na-linuxu-ze-zipu). Skript potřebuje Python 3.11 nebo novější (`python3 --version`; na MetaCentru `module add python/3.11...`, nebo
Miniforge v domovské složce). CalculiX je potřeba jen pro to, co počítá CalculiX (nelineární statika, hex20, skořepiny
s `solver` = `calculix`): `conda install -c conda-forge calculix`, balík `calculix-ccx` (Ubuntu, Debian), nebo cesta
v proměnné `FEAB_CCX`.

Počet vláken: FEAB bere jádra, která úloha dostala (maska afinity procesu), ne všechna jádra uzlu. Proměnné
`NUMBA_NUM_THREADS` a `OMP_NUM_THREADS` mají přednost.

## Cluster s frontou úloh

Skripty pro frontu jsou v `examples/remote/`:

- `feab_pbs.sh` (PBS, MetaCentrum): `qsub -v PACK=/storage/.../projekt.feabpack.zip feab_pbs.sh`
- `feab_slurm.sh` (SLURM): `sbatch --export=ALL,PACK=$HOME/feab/projekt.feabpack.zip feab_slurm.sh`

Skript zkopíruje ZIP do nové soukromé složky (`mktemp -d`, otevřít ji můžete jen vy) v lokálním scratch uzlu, spočítá
ho s 85 % paměti úlohy a zkopíruje `projekt.feabres` (pojmenovaný podle ZIPu) a výpis `feab_run.json` vedle ZIPu.
Python běží izolovaně (`-I`), takže soubory jiných uživatelů na uzlu se výpočtu neúčastní. Skript zkopírujte
z `examples/remote` jinam a prostředky (jádra, paměť, čas) upravte v hlavičce kopie: aktualizace FEAB
soubory v `examples` nahradí. Proměnná `FEAB` určuje složku FEAB (výchozí `~/FEAB`; instalace ze ZIPu s `.venv`
nebo složka linuxového instalátoru).

## Typické chyby

- „another version“ při načtení: na serveru je jiná verze FEAB. Nainstalujte tam balíček ze stejného commitu.
- Všechny výsledky „nepřevzato“: projekt doma se po zabalení změnil (zatížení, síť, materiál). Zabalte a spočítejte
  znovu.
- „the factorization needs ... GB, the budget is ... GB“: úloha má málo paměti. Požádejte o víc (`mem=` v PBS,
  `--mem` ve SLURM) nebo zvětšete prvky.
