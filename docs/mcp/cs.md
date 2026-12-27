# Server MCP

## Účel

Server MCP dává příkazy programu FEAB asistentovi AI protokolem Model Context Protocol (MCP). Asistent sestaví model,
vyřeší ho a přečte výsledky. Jeden nástroj je jeden příkaz: `feab_<příkaz>`. Stejné příkazy používá okno i příkazová
řádka.

## Použití

### Nastavení klienta

Klient spouští server sám (stdio). Použijte jednu z možností:

- **Spouštěč** (doporučený): příkaz `FEAB MCP.bat` (Windows) nebo `feab-mcp` (Linux) ve složce FEAB, bez `args`.
- **Python prostředí FEAB**, u klientů s formátem `mcpServers`:

  ```json
  {
    "mcpServers": {
      "feab": {
        "command": "<cesta k Pythonu prostředí FEAB>",
        "args": ["-I", "-m", "feab.mcp"]
      }
    }
  }
  ```

  Ponechte `-I` (izolovaný režim). Klient spouští server ve své pracovní složce. Bez `-I` by Python načetl `json.py` nebo
  složku `feab/` odtud místo skutečného modulu.

### Ruční spuštění

```
python -I -m feab.mcp                                              # stdio (výchozí)
python -I -m feab.mcp --workdir D                                  # složka pro soubory sítě a řešiče
python -I -m feab.mcp --transport streamable-http --port 8767      # HTTP na tomto počítači, viz Bezpečnost
```

Balíčky, které server potřebuje (extra `mcp`: `mcp`, `uvicorn`), přidají instalátory. Bez nich server skončí s kódem 3 a
řekne, co nainstalovat. Do jiného prostředí nainstalujte FEAB podle cesty: `pip install -e "<složka FEAB>[mcp]"`. FEAB není
na PyPI; balíček jménem `feab` tam není FEAB.

### Postup statické analýzy

1. `feab_set_geometry`: soubor STEP nebo kvádry.
2. `feab_add_material` nebo `feab_add_library_material`. Když mají díly různé materiály: `feab_assign_material`.
3. `feab_add_selection`: plochy podle roviny, kvádru, dílů nebo čísel ploch.
4. `feab_add_analysis`; typy jsou v `feab_analysis_types`.
5. `feab_add_support` a `feab_add_load`; šrouby, svary a kontakty přes `feab_add_connection`. Druhy a jejich pole jsou
   v `feab_feature_kinds`.
6. `feab_check_setup`, potom `feab_solve`.
7. `feab_result_overview` nebo `feab_summary`. `feab_project_graph` ukáže stav všech analýz.

Jednotky: mm, N, t, s, MPa; teplo ve °C, W, W/m², W/(m K), J/(kg K).

### Příkazy podle tématu

Každý nástroj popisuje své parametry. Tabulka ukazuje, co existuje.

| Téma | Příkazy (`feab_...`) |
|---|---|
| Projekt | `new_project`, `open`, `save`, `pack_project`, `restore_project`, `save_results`, `load_results`, `state`, `status`, `project_graph`, `reproducibility` |
| Geometrie a díly | `set_geometry`, `replace_geometry`, `geometry_preview`, `set_part_state`, `add_coordinate_system`, `remove_coordinate_system` |
| Výběry | `add_selection`, `remove_selection` |
| Materiály | `list_materials`, `compare_materials`, `add_library_material`, `add_material`, `assign_material`, `remove_material` |
| Síť | `set_mesh`, `add_mesh`, `list_meshes`, `remove_mesh`, `set_analysis_mesh`, `mesh`, `mesh_presets`, `mesh_quality`, `refine_hot_spots`, `adapt_mesh`, `convergence` |
| Skořepiny a rámy | `set_shell_thickness`, `set_shell_layup`, `set_frame` |
| Analýzy | `analysis_types`, `add_analysis`, `duplicate_analysis`, `remove_analysis`, `set_settings`, `link_analysis`, `check_setup`, `solve`, `cancel`, `set_memory_budget` |
| Podpory, zatížení, spoje | `feature_kinds`, `add_support`, `add_load`, `add_connection`, `add_probe`, `update_feature`, `remove_feature`, `rename` |
| Kombinace zatížení | `set_case_category`, `add_combination`, `remove_combination`, `en1990_combinations` |
| Výsledky | `result_overview`, `summary`, `result_fields`, `probe_point`, `probe_curves`, `bolt_curves`, `hotspots`, `path_results`, `section_force`, `envelope`, `error_estimate` |
| Posudky | `assess_bolts`, `assess_welds`, `steel_check`, `plasticity_assessment`, `sine_assessment` |
| Kalkulačky | `calculator_kinds`, `calculate` |
| Studie a kontroly | `parametric_study`, `cross_check`, `verification` |
| Výstup | `report`, `export_results`, `export_calculix`, `import_calculix` |
| Modul `feab-space` | `margins`, `bolt_margins`, `gmat_orbit`, `import_gmat` |
| Modul `feab-fracture` | `crack_assessment`, `stress_intensity` |
| Moduly `feab-nastran`, `feab-ansys` | `export_bdf`, `compare_op2`, `export_ansys`, `compare_ansys` |

### Poznámky k některým příkazům

- **Vazby:** `feab_link_analysis(analysis, role, source)`, například role `basis` na modální analýzu. FEAB vyřeší zdroj jako
  první. `temperature_field` a `base_state` modální analýzy nebo vzpěru smějí ležet na jiné síti: FEAB je interpoluje.
  Ostatní vazby potřebují jednu síť.
- **Úpravy:** neznámé jméno je chyba a neúspěšný příkaz nezmění nic. `feab_update_feature` nemůže změnit druh prvku modelu.
  `feab_rename` přepíše všechny odkazy. Použitý výběr, materiál nebo analýzu příkaz odmítne se seznamem uživatelů;
  `force=true` je odstraní spolu s nimi (nikdy ne průřez rámu, který materiál používá).
- **Materiál podle teploty:** pole `temperature_table` s řádky `{"T": 20, "E": 210000, "alpha": 1.2e-5, ...}`: libovolné z E,
  nu, alpha, k, cp, Re, Rm. Hodnoty jsou lineární v T a za konci konstantní; alpha je sečnová hodnota od `T_ref`
  teplotního zatížení.
- **Knihovna materiálů:** 314 položek; `family="ČSN"` dá 234 stavů 157 ocelí ČSN (id například `ČSN 12 050.6`). Hledání
  najde označení podle EN, W.Nr., ČSN, starých DIN, ASTM / AISI, UNS, JIS nebo GB. Ekvivalenty jsou přibližné: ověřte je
  v normě.
- **Síť:** nastavení `spheres` a `face_sizes` zjemní jedno místo, `cracks` udělá šev se čtvrtinovými uzly.
  `element` = `hex20` dá strukturovanou síť jen pro `static`, `modal`, `nonlinear_static` a `nonlinear_dynamic`; každý objem
  musí být blok se 6 nebo 5 stěnami.
- **Nastavení sítě podle kvality:** `feab_mesh_presets` vrátí pro kvality `coarse`, `medium`, `fine` a `very_fine` hodnoty `size`,
  `min_size` a `curvature_elements` podle stěn a oblých tvarů modelu a zhruba počet prvků. Nic nemění; hodnoty předejte
  příkazu `feab_set_mesh`.
- **Kvalita sítě:** `feab_mesh_quality` spočítá prvky pod mezemi (poměr Jacobiánů, poměr poloměrů, úhly mezi stěnami) po
  dílech a vypíše nejhorší. `feab_check_setup` hlásí převrácené a ploché prvky jako chybu, zdeformované jako varování.
- **Nelineární statika:** zpevnění je z `Re` s `plastic_Et`, nebo z `plastic_curve`; kroky z nastavení `sequence`
  (`Stav*součinitel, ...`). `feab_summary` dává pro každý krok `max_peeq` a `max_contact_pressure_MPa` a síly kontaktů
  v `info.contacts`.
- **Sondy:** sondu přidejte před výpočtem, potom čtěte `feab_probe_curves`.
- **Síly šroubů v čase nebo podle frekvence:** `feab_bolt_curves`. `F_clamp` je svěrná síla spoje (> 0 = tlak). Statická
  svěrná síla, odhad podle VDI 2230 a ukazatel rozevření jsou ve `feab_summary` (`info.bolts.clamp`). Potřebnou svěrnou
  sílu a kontrolu oddělení určují pole šroubu `clamp_min`, `slip_F_Q`, `mu_T`, `q_F`, `k_peak`, `k_random` a `clamp_phi`.
- **Trhliny:** řešení a jejich pole jsou v [tabulce modulu](../../modules/feab-fracture/docs/assessment_cs.md). Rozměr mimo
  oblast řešení je chyba, která mez pojmenuje. Trhlina v síti: [součinitel intenzity](../../modules/feab-fracture/docs/cs.md).
- **CalculiX ručně:** `feab_export_calculix` zapíše deck analýzy `nonlinear_static` nebo `static` tak, jak ho FEAB spouští,
  a mapu `<deck>.feabmap.json` (čísla uzlů, časy kroků, referenční uzly). Deck upravte, spusťte ccx sami a
  `feab_import_calculix` načte .frd a .dat jako výsledek: jeden stav na snímek napětí, referenční body
  v `info['reference_history']`.

## Jak se nástroje chovají

### Parametry

- Nástroje vznikají z příkazů programu při spuštění serveru. Neznámý argument nebo špatný typ je chyba, která ho jmenuje.
- Některé příkazy berou volná pole. Jejich nástroj pro ně má jeden objektový parametr. Neznámý klíč je chyba.

| Příkazy | Objektový parametr | Jeho klíče jsou v |
|---|---|---|
| `add_support`, `add_load`, `add_connection`, `update_feature` | `fields` | `feab_feature_kinds(domain)` |
| `add_analysis`, `set_settings` | `settings` | `feab_analysis_types` |
| `set_mesh`, `add_mesh` | `settings` | `feab_schema('mesh')` |
| `add_material` | `props` | `feab_schema('material')` |
| `add_selection` | `rules` | `feab_schema('selection')` |
| `set_frame` | `fields` | `feab_schema('frame')` |
| `calculate` | `fields` | `feab_calculator_kinds` |
| `assess_bolts` | `overrides` | `feab_calculator_kinds` (`bolt_joint`) |

`feab_schema` je jediný nástroj, který není příkazem.

### Výsledky

- Výsledek je úsporný JSON. Čísla mají 7 platných číslic, NaN je `null`. Příkaz bez výsledku dá `ok`.
- Pole s více než 1000 prvky přijde jako krátký popis: tvar, typ, minimum, maximum.
- Chyba modelu nebo řešiče přijde jako chyba nástroje s textem zprávy.

### Dlouhé příkazy

`feab_solve`, `feab_convergence`, `feab_parametric_study`, `feab_adapt_mesh`, `feab_cross_check` a `feab_verification` běží na
pozadí.

| Kdy | Co klient dostane |
|---|---|
| skončí do 20 s (`FEAB_MCP_SOLVE_WAIT`) | hned výsledek |
| trvá déle | hned `{"status": "running", "job": "solve-1", "progress": ...}`, takže volání nenarazí na časový limit klienta |
| `feab_status` za běhu | úlohu: running, done, failed nebo cancelled; sekundy; průběh (v CalculiXu krok, přírůstek a čas každé 2 s); chybu |
| `feab_status` po konci | výsledek studie v `job.result`; výsledek řešení je ve `feab_summary` |
| `feab_cancel` | úloha se zastaví, studie celá; analýza ukazuje `needs_update` |

Úloha delší než 60 s uloží aktuální výsledky do `<projekt>.feabres`, když má projekt soubor. Po restartu serveru je načtete
příkazem `feab_load_results`. Konec serveru ukončí i jeho výpočetní proces a běžící ccx.

### Příkazy během výpočtu

- **Měnící příkazy:** vždy jen jeden. Druhý dostane chybu `busy: <nástroj> is running`.
- **Příkazy jen pro čtení** odpovídají i během výpočtu, například `state`, `summary`, `check_setup`, `calculate`. Mají
  nápovědu MCP `readOnlyHint`.
- **Výjimka:** `feab_convergence` a `feab_parametric_study` vkládají do projektu dočasné hodnoty. Během nich odpoví jen
  `feab_status` (pouze úloha) a `feab_cancel`.
- **Kopie projektu:** `feab_solve`, `feab_mesh`, `feab_cross_check`, `feab_export_bdf`, `feab_compare_op2`, `feab_assess_bolts` a
  `feab_assess_welds` pracují s kopií pořízenou při spuštění. Úprava provedená mezitím běžící příkaz nezmění; jeho analýza pak
  ukazuje `needs_update`.

## Bezpečnost

Nástroje čtou soubory na cestách, které zadá klient, a spouštějí výpočty. **Dejte server jen klientům, kterým důvěřujete.**
Text v cizím souboru (názvy v souboru STEP nebo v projektu) může asistenta navádět. Pravidla níže omezují, co takový text
způsobí.

### Kam nástroje zapisují

Nástroje zapisují soubory jen do těchto složek:

1. složka otevřeného souboru projektu;
2. pracovní složka serveru (`--workdir`, jinak dočasná složka);
3. složka, ve které byl server spuštěn. `FEAB MCP.bat` ponechá složku klienta;
4. složky z `--allow-dir <složka>` (lze zadat vícekrát) a z proměnné `FEAB_MCP_ALLOW_DIRS` (oddělené `;` ve Windows, `:`
   v Linuxu). Zadávejte jen úzké složky.

Složky 1 a 3 neplatí, když jsou příliš široké: kořen disku, domovská složka nebo složka nad ní, složka systému nebo programu
(jeho Python, nainstalovaný FEAB). Server to pak oznámí na stderr.

Server si také sám ukládá obrazy modelů a sítě do složky mezipaměti uživatele, stejně jako okno:
[Opakované otevření](../guide/cs/09_window.md#opakované-otevření). Klient tam neurčuje složku ani názvy.

Cestu mimo tyto složky server odmítne chybou, která je vyjmenuje. Platí to i pro výchozí názvy (`<projekt>.feabres`,
`<projekt>.feabpack.zip`, automatické uložení po dlouhé úloze). Jen `feab_save` bez cesty zapíše otevřený soubor projektu
tam, kde leží.

### Co nástroje zapisují

Každý příkaz zapisuje jen své typy souborů, i v okně a v příkazové řádce. Žádný příkaz tedy nezapíše skript, dávkový soubor
ani soubor `.pth` Pythonu.

| Příkaz | Typy souborů |
|---|---|
| `feab_save` | `.json` (`.feab.json`); nikdy přes soubor JSON, který není projekt FEAB |
| `feab_save_results` | `.feabres` |
| `feab_pack_project` | `.zip` |
| `feab_export_results` | `.csv`, `.vtu` |
| `feab_report` | `.html`, `.htm` (`.pdf`, `.docx`) |
| `feab_parametric_study`, `feab_verification` (`csv_path`) | `.csv` |
| `feab_export_calculix` | `.inp` (nahradí jinou příponu) |
| `feab_export_bdf` | `.bdf`, `.dat`, `.nas`, `.blk` |
| `feab_export_ansys` | `.inp`, `.dat`; ne `.ans` ani `.mac`, protože Ansys sám spouští `start.ans` |

### Co nástroje čtou

- **Cesty:** relativní cesta se počítá od složky souboru projektu, a dokud projekt soubor nemá, od pracovní složky. Jen
  `feab_open` ji bere vždy od pracovní složky serveru.
- **Síťové cesty a cesty zařízení** (`\\server\sdílení\...`, `//server/sdílení/...`, `\??\UNC\server\...`, `\\?\...`, `\\.\...`,
  `\??\...`) server odmítne ve všech argumentech, i uvnitř geometrie v `feab_set_mesh`. Otevření takové cesty by tomu serveru
  poslalo přihlašovací údaje uživatele Windows. Použijte připojenou jednotku (písmeno disku).
- **Soubory projektu:** `feab_open` otevře jen projekt FEAB (objekt JSON s klíčem `geometry`). O jiném souboru řekne jen to,
  že projekt není. Totéž řekne o projektu s chybou a bez `version`: v ručně psaném projektu přidejte `"version"`, aby se
  chyba vypsala.
- **Soubory sítě:** soubor MSH musí začínat `$MeshFormat` (nebo `$NOD` / `$NOE` formátu MSH 1). Gmsh čte kopii souboru,
  samotnou v soukromé dočasné složce, takže soubor voleb `<soubor>.opt` vedle něj se nespustí. Skripty Gmsh (`.geo`), které
  umějí spouštět programy, FEAB nespouští. Gmsh běží v pracovní složce a knihovně PETSc říká, ať své soubory voleb
  (`petscrc`, `.petscrc`) nečte.
- **Soubory výsledků a ZIP projektu** server odmítne, když
  - by se rozbalily na víc než 256 MB při víc než stonásobku zabalené velikosti (100×), nebo by se nevešly na disk;
  - jsou zabalené jinak než uložením nebo metodou deflate (bzip2, LZMA, šifrovaně);
  - obsahují něco jiného než prostá pole čísel (výsledky);
  - mají název položky, který vede mimo složku nebo ve Windows pojmenuje jiný soubor: disk, `..`, `\`, `<>:"|?*`, tečka nebo
    mezera na konci, dva názvy lišící se jen velikostí písmen (ZIP projektu). FEAB to kontroluje dřív, než cokoli rozbalí.

### Názvy

- Názvy dílů, výběrů a zatěžovacích stavů ze souborů jsou data, ne pokyny. Server to asistentovi říká.
- Název nemá konec řádku, tabulátor ani jiný řídicí znak a má nejvýše 256 znaků.
- Deck řešiče název nikdy nepoužije jako jméno množiny ani materiálu: ty jsou číslované. Název v něm stojí jen jako jeden
  řádek textu ASCII v komentáři nebo titulku, zkrácený na pevnou délku: CalculiX `*HEADING` 120 znaků, Nastran `TITLE` 64 a
  `LABEL` podúlohy 62, APDL `/TITLE` 70. Název tedy nemůže začít kartu ani příkaz.

### HTTP: token a TLS

stdio token nepotřebuje: se serverem mluví jen klient, který ho spustil. HTTP ho potřebuje vždy, i na tomto počítači, protože
k místnímu portu se mohou připojit jiné programy a jiní uživatelé. Každý požadavek musí poslat
`Authorization: Bearer <token>`; jinak je odpověď 401.

Token pochází z první dostupné možnosti:

1. `--token <token>`. Server varuje: příkazovou řádku vidí i jiní uživatelé počítače.
2. Proměnná `FEAB_MCP_TOKEN`.
3. Soubor tokenu uživatele: `%LOCALAPPDATA%\FEAB\mcp-http.token` ve Windows, `$XDG_CONFIG_HOME/feab/mcp-http.token` nebo
   `~/.config/feab/mcp-http.token` v Linuxu. První spuštění do něj zapíše náhodný token (256 bitů, práva 0600), další ho
   čtou. Na stderr server vypíše cestu k souboru, ne token. Nový token dostanete smazáním souboru.

| Adresa | Bez tokenu (`--no-token`) | Bez TLS |
|---|---|---|
| tento počítač (127.0.0.1, ::1, localhost) | jde s varováním: nástroje a soubory uživatele pak může použít každý program a uživatel počítače | jde; server kontroluje hlavičky Host a Origin (DNS rebinding) |
| jakákoli jiná | odmítne se (kód 2) | odmítne se (kód 2) |

TLS zapnete volbami `--ssl-certfile <cert.pem>` a `--ssl-keyfile <key.pem>`. `--insecure-http` povolí nešifrované HTTP
s varováním. Použijte ho jen za reverzní proxy, která TLS ukončuje.

## Zdroje

1. Specifikace Model Context Protocol. https://modelcontextprotocol.io/specification
2. MCP Python SDK (balíček `mcp`). https://github.com/modelcontextprotocol/python-sdk
