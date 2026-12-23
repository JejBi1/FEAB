# Server MCP

## Účel

Server MCP dává příkazy sezení programu FEAB agentovi umělé inteligence.
Agent používá protokol Model Context Protocol (MCP).
Jeden nástroj je jeden příkaz sezení: `feab_<příkaz>`.
Okno, příkazová řádka i MCP používají stejné příkazy (`feab/app/`: `session.py` a moduly příkazů vedle něj).

## Jak vznikají nástroje

Server vytvoří nástroje z registru příkazů při spuštění (`feab/mcp/tools.py`). Pro jednotlivé příkazy se nic nepíše ručně.

- Každá funkce s dekorátorem `@command` je jeden nástroj. Nový příkaz je nový nástroj při dalším spuštění.
- Popis nástroje je docstring příkazu.
- Parametry nástroje jsou pojmenované parametry příkazu s jejich typy a výchozími hodnotami.
  Schéma JSON z nich vytvoří SDK. Příklad: `feab_solve(analysis: string)`.
- Některé příkazy berou volná pole (`**kwargs`): `add_support`, `add_load`, `add_material`, `add_selection`, `set_mesh`,
  `add_mesh`, `set_frame`, `add_analysis`, `set_settings`, `update_feature`, `calculate`, `assess_bolts` (přepsání polí kalkulátoru `bolt_joint`). Jejich nástroj má jeden objektový parametr se stejným jménem
  (`fields`, `props`, `rules`, `settings`). Jeho popis uvádí nástroj, který dává schéma klíčů:
  - podpory a zatížení: `feab_feature_kinds(domain)`;
  - nastavení analýz: `feab_analysis_types`;
  - kalkulátory: `feab_calculator_kinds`;
  - geometrie, síť, materiál, výběr, prutová konstrukce: `feab_schema(name)` (jediný nástroj, který není příkazem).
- Klíče objektu kontroluje sezení (schémata `feab/model/schema.py`). Neznámý klíč je chyba.
- Neznámý argument nejvyšší úrovně je chyba. Server ho nepřeskočí.
- Vypsaná schémata jsou úsporná: bez automatických titulků, bez `default: null`.

Výsledky:
- Výsledek je úsporný text JSON. Desetinná čísla mají 7 platných číslic. NaN je `null`.
- Hodnoty numpy jsou seznamy a čísla. Pole s více než 1000 prvky je krátký popis
  (tvar, typ, minimum, maximum). Objekt výsledků s velkými poli (`Session.results`) není příkaz ani nástroj.
- Příkaz, který nic nevrací, dává text `ok`.

Chyby:
- `CommandError`, `SchemaError` a chyby řešiče přicházejí jako chyba nástroje s textem zprávy.
- Argument špatného typu přichází jako chyba nástroje, která argument jmenuje.

Běh:
- V procesu serveru žije jedno sezení `Session`. Server ho vytvoří při prvním volání nástroje.
- Každý nástroj běží v pracovním vlákně. Dlouhý `feab_solve` nebo `feab_mesh` server nezastaví: dál odpovídá na ping.
- Najednou běží jeden měnící příkaz. Měnící volání během běžícího příkazu dostane chybu `busy: <nástroj> is running`.
- `feab_solve` běží jako úloha na pozadí. Volání čeká nejvýše 20 s (proměnná prostředí `FEAB_MCP_SOLVE_WAIT`) a vrátí
  shrnutí, když výpočet do té doby skončí; jinak hned vrátí `{"status": "running", "job": "solve-1", "progress": ...}`,
  takže výpočet trvající desítky minut nikdy nenarazí na časový limit klienta. `feab_status` pak ukazuje `job`: stav
  (running, done, failed, cancelled), sekundy, během běhu průběh (fáze výpočetního procesu; v CalculiX krok, přírůstek
  a celkový čas ze souboru .sta každé 2 s) a chybu neúspěšné úlohy. `feab_summary(analysis)` dá výsledek po doběhnutí;
  `feab_cancel` úlohu zastaví (analýza ukazuje `needs_update`, ne `failed`). Úloha delší než 60 s, jejíž projekt má soubor,
  uloží aktuální výsledky do `<projekt>.feabres` (`feab_load_results` po restartu serveru). Ukončení serveru ukončí
  výpočetní proces i s podřízenými procesy (i běžící ccx).
- Stejně na pozadí běží `feab_convergence`, `feab_parametric_study`, `feab_adapt_mesh`, `feab_cross_check` a
  `feab_verification`. Jejich výsledek je po doběhnutí v `feab_status` (`job.result`); `feab_cancel` zastaví celou studii.
- Příkazy jen pro čtení dostanou odpověď i během dlouhého příkazu: `status`, `state`, `project_graph`, `summary`,
  `analysis_types`, `feature_kinds`, `calculator_kinds`, `calculate`, `list_materials` (a `feab_schema`). Registr je označuje
  (`@command(readonly=True)`) a jejich nástroje mají nápovědu MCP `readOnlyHint`. Nový příkaz jen pro čtení potřebuje jen označení.
  Výjimka jsou `feab_convergence` a `feab_parametric_study`: po dobu běhu vkládají do projektu dočasné hodnoty, takže i volání
  jen pro čtení dostane v té době chybu `busy`. Odpoví jen `feab_status` (pouze úloha) a `feab_cancel`.
- `feab_solve`, `feab_mesh`, `feab_cross_check`, `feab_export_bdf`, `feab_compare_op2`, `feab_assess_bolts` a `feab_assess_welds`
  pracují s kopií projektu pořízenou při spuštění příkazu. Úprava provedená mezitím (oknem nebo jiným klientem) změní projekt,
  ale ne běžící příkaz; výsledek patří ke starým vstupům, takže analýza potom ukazuje `needs_update`.
- Spuštění nenačítá žádný řešič: žádnou numbu, Gmsh ani jádro (kontroluje `tests/test_mcp.py`).
- Výpis programu jde na stderr. Nikdy se nedostane do kanálu stdio protokolu.

## Použití

Instalace (`Install FEAB.bat`, `install_linux.sh`, instalátory FEAB-Setup) nainstaluje volitelnou závislost (extra `mcp`:
balíčky `mcp`, `uvicorn`). Do jiného prostředí ji nainstalujte ze složky FEAB podle cesty:
`pip install -e "<složka FEAB>[mcp]"`. Ne podle jména `feab`: FEAB na PyPI není a balíček toho jména tam FEAB není.
Bez této závislosti `python -I -m feab.mcp` skončí s kódem 3 a řekne, co nainstalovat.

Spuštění:

```
python -I -m feab.mcp                                              # stdio (výchozí)
feab mcp                                                        # totéž přes příkazovou řádku
python -I -m feab.mcp --transport streamable-http --port 8767      # HTTP na tomto počítači
python -I -m feab.mcp --workdir D                                  # složka pro soubory sítě a řešiče
```

Nastavení klienta (stdio) pro klienty s formátem `mcpServers`. Klient spouští server ve své pracovní složce (například
v projektu, ve kterém pracuje agent). Doporučený příkaz je spouštěč `FEAB MCP.bat` (Windows) nebo `feab-mcp` (Linux)
ve složce FEAB (bez `args`), pokud ho klient umí spustit. S Pythonem samotným ponechte `-I` (izolovaný režim): `json.py`
nebo složka `feab/` v pracovní složce se pak nenačte místo skutečného modulu.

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

Postup statické analýzy:
1. `feab_set_geometry` (soubor STEP nebo kvádry).
2. `feab_add_material`, potom `feab_assign_material`, když mají díly různé materiály.
   Teplotně závislé vlastnosti: `temperature_table` = řádky `{"T": 20, "E": 210000, "alpha": 1.2e-5, ...}` (libovolné z E, nu,
   alpha, k, cp, Re, Rm; lineárně v T, za konci konstantní; alpha = sečnová od T_ref teplotního zatížení).
3. `feab_add_selection` (plochy podle roviny, kvádru, dílů nebo čísel ploch).
4. `feab_add_analysis` (typy: `feab_analysis_types`).
5. `feab_add_support` a `feab_add_load` (schémata: `feab_feature_kinds`); šrouby přes `feab_add_connection`
   (volná pole `add_connection`, schémata: `feab_feature_kinds(domain='connection')`).
6. `feab_solve`, potom `feab_summary`, `feab_project_graph` nebo `feab_status`.

Nelineární statika (typ `nonlinear_static`, řeší CalculiX): zpevnění materiálu z polí `Re` a `plastic_Et` nebo `plastic_curve`
(`feab_add_material`), kroky z nastavení `sequence` ("Stav*součinitel, ..."), kontaktní dvojice přes
`feab_add_connection(kind='contact', slave, master, mu)`. `feab_summary` dává pro každý krok `max_peeq`
a `max_contact_pressure_MPa`; síly kontaktních dvojic jsou v `info.contacts`.

Vazby: `feab_link_analysis(analysis, role, source)`, například role `basis` na modální analýzu. Sezení vyřeší zdroj jako první.
Pojmenované sítě: `feab_add_mesh(name, copy_from, settings)`, `feab_set_mesh(mesh, settings)` (také `cracks` = šev a čtvrtinové uzly, místní zjemnění `spheres`
a `face_sizes`), `feab_set_analysis_mesh(analysis, mesh)`, `feab_list_meshes`, `feab_remove_mesh`. Nastavení `element` = "hex20" dá strukturovanou síť hex20 / wedge15 (každý objem blok se 6 nebo 5 stěnami), kterou berou jen
static, modal a nonlinear_static (v CalculiXu); ostatní analýzy a vyhodnocení pro tet10 ji odmítnou. Kvalita prvků
vygenerované sítě: `feab_mesh_quality(mesh, per_element, worst)` (jen čte; poměr Jacobiánů, poměr poloměrů, úhly mezi stěnami:
počty pod mezemi po dílech a nejhorší prvky s polohou; pole všech prvků jen s `per_element=true`). `feab_check_setup` hlásí
převrácené a ploché (degenerované) prvky jako chybu a zdeformované nebo mnoho špatně tvarovaných jako varování. Vazba temperature_field
nebo base_state analýzy modal / buckling na jinou síť se interpoluje (tvarové funkce tet10); ostatní vazby potřebují jednu síť.
Zjemnění v místech špiček napětí statického výsledku: `feab_refine_hot_spots`; řada sítí pro konvergenci s Richardsonovou
extrapolací a GCI: `feab_convergence`.
Úpravy (všechny odmítnou neznámé jméno; při chybě se nezmění nic):
`feab_new_project` (prázdný projekt, zahodí sítě a výsledky); `feab_remove_selection`, `feab_remove_material`,
`feab_remove_analysis`, `feab_remove_feature(analysis, domain, index | named | in_case)` (domain `support`, `connection`, `probe`,
`load` nebo `case`); `feab_update_feature(analysis, domain, index | named | in_case, fields)` změní pole existující vlastnosti
a zkontroluje je podle jejího schématu (druh se měnit nesmí); `feab_rename(kind, name, new_name, analysis)` přejmenuje výběr, materiál,
analýzu, síť, zatěžovací stav, spoj nebo sondu a přepíše všechny odkazy; `feab_duplicate_analysis(name, new_name)`.
Výběr, materiál nebo analýzu, které se ještě používají, příkaz odmítne se seznamem uživatelů; `force=true` je odstraní spolu s nimi
(průřez prutové konstrukce, který materiál používá, se takto neodstraní nikdy). `feab_set_geometry` kontroluje, že soubor STEP existuje.
Materiály: `feab_list_materials(query, group, family)` vypíše vestavěnou knihovnu (314 položek; `family="ČSN"` = 234 stavů 157 ocelí ČSN,
id např. `ČSN 12 050.6`; konstrukční, strojní, nerezové a nástrojové oceli,
litiny a lité oceli, hliník, slitiny mědi, titan, nikl, hořčík, plasty, beton, sklo, dřevo) v jednotkách projektu se zdrojem hodnot
a nejbližšími jakostmi podle EN, W.Nr., ČSN, starých DIN, ASTM / AISI, UNS, JIS a GB (hledání najde kterékoli z nich),
`feab_compare_materials(keys)` je postaví vedle sebe (označení, vlastnosti, Re / Rm podle normy každé ekvivalentní jakosti),
`feab_add_library_material(key, name)` přidá položku. Ekvivalenty jsou přibližné: ověřte je v normě.
Kalkulátory: `feab_calculator_kinds`, potom `feab_calculate(kind, fields)`.
Odezva v bodech: `feab_add_probe(analysis, name, point | selection, quantities)` před výpočtem, potom `feab_probe_curves(analysis, probe, quantity, case)`.
Vnitřní síly šroubů v analýzách odezvy a v časových integracích: `feab_bolt_curves(analysis, bolt, case)`. Složka
`F_clamp` je svěrná síla ve stykové ploše spoje (> 0 = tlak). Statická svěrná síla každé roviny spoje, odhad podle VDI 2230
a ukazatel rozevření jsou ve `feab_summary` (`info.bolts.clamp`). Pole šroubu `clamp_min`, `slip_F_Q`, `mu_T`, `q_F`,
`k_peak`, `k_random` a `clamp_phi` určují potřebnou svěrnou sílu a kontrolu oddělení.
Posouzení trhliny (BS 7910 FAD varianta 1, kritická velikost, Parisův růst; volitelný modul `feab-fracture`) na dráze přes stěnu statického výsledku:
`feab_crack_assessment(analysis, start, end, K_mat, a, c, geometry, crack, ...)`, `start` = povrch s trhlinou. `geometry`
'plate' (trhlina 'surface', 'embedded' s `d`, 'corner', 'through', 'edge' s `bending_restrained`, výchozí volná
v ohybu), 'cylinder' (`Ri`, `location` inside / outside, `orientation` axial / circumferential; 'surface', 'through'),
'bar' (`D`; 'surface', 'circumferential'), 'hole' (`hole_radius`, `cracks` 1 / 2, `width`; 'through'); `weld_toe`
s `weld_L` přidá povrchové trhlině M_k. Rozměr mimo oblast platnosti řešení je chyba, která mez pojmenuje; výsledek
uvádí `source` a historii růstu. Tabulka řešení: `modules/feab-fracture/docs/assessment_cs.md`.
Trhlina, která je v síti (stejný modul): `feab_stress_intensity(analysis, start, end, direction, case, points,
radius, contours)` dá J a K_I, K_II, K_III podél rovného čela trhliny. Popis: `modules/feab-fracture/docs/cs.md`.
Jednotky: mm, N, t, s, MPa; teplo ve °C, W, W/m^2, W/(m K), J/(kg K).

### Přehled dalších příkazů

- **Projekt, geometrie a souřadné systémy**: `feab_replace_geometry(kind, path, boxes)`, `feab_geometry_preview`,
  `feab_pack_project(path)`, `feab_restore_project(data)`, `feab_save_results(path)`, `feab_load_results(path, other_version)`,
  `feab_cancel`, `feab_set_memory_budget(gb)`, `feab_set_part_state(part, state)`,
  `feab_add_coordinate_system(name, kind, origin, z, x)`, `feab_remove_coordinate_system(name, force)`.
- **Skořepiny, kombinace a adaptivní síť**: `feab_set_shell_thickness(part, thickness, offset)`,
  `feab_set_shell_layup(part, plies, reference)`, `feab_set_case_category(analysis, case, category, psi_class, exclusive)`,
  `feab_add_combination(analysis, name, factors, kind)`, `feab_remove_combination(analysis, name)`,
  `feab_en1990_combinations(analysis, ...)`, `feab_adapt_mesh(analysis, target, cycles, spheres, factor, cases)`.
- **Výsledky a exporty**: `feab_result_fields(analysis)`, `feab_result_overview(analysis)`,
  `feab_probe_point(analysis, point, case, field, ...)`, `feab_hotspots(analysis, case, field, n, ...)`,
  `feab_path_results(analysis, start, end, ...)`, `feab_section_force(analysis, point, normal, ...)`,
  `feab_error_estimate(analysis, cases, top)`, `feab_envelope(analysis, field, over, kind, ...)`,
  `feab_export_results(analysis, path, format, case, step)`, `feab_report(analysis, path, lang, ...)`.
- **Posudky**: `feab_margins(analysis, cases, ...)` a `feab_bolt_margins(analysis, cases, ...)` (modul feab-space),
  `feab_plasticity_assessment(analysis, case, ...)`, `feab_sine_assessment(analysis, probe, case, ...)`,
  `feab_steel_check(analysis, cases, ...)`.
- **Ověření, studie a externí řešiče**: `feab_verification(cases, csv_path)`, `feab_reproducibility`,
  `feab_parametric_study(watch, parameters, mode, points, csv_path)`,
  `feab_export_ansys(analysis, path, modes)`, `feab_compare_ansys(analysis, folder, tol)` (modul feab-ansys),
  `feab_gmat_orbit(path, ...)` ukáže dráhu z reportu GMATu a `feab_import_gmat(analysis, case, path, selections, absorptivity,
  emissivity, attitude, ...)` z ní vytvoří zatížení `orbit_load` (modul feab-space).
- **Decky CalculiX a externí běhy**: `feab_export_calculix(analysis, path)` zapíše deck analýzy nonlinear_static (nebo
  static) tak, jak ho FEAB spouští (tuhé plochy jako *EQUATION k uzlům REF / ROT, kroky podle `sequence`), a mapu
  `<deck>.feabmap.json` (číslování uzlů FEAB + 1, časy konců kroků, uzly REF / ROT každého referenčního bodu);
  `feab_import_calculix(analysis, path, check_nodes)` načte .frd / .dat běhu ccx s tímto deckem (ručně upraveným,
  spuštěným mimo FEAB) jako výsledek analýzy: jeden stav na každý snímek napětí, historie referenčních bodů
  v info['reference_history'].

## Bezpečnost

- Nástroje čtou soubory na cestách, které zadá klient (`feab_open`, `feab_set_geometry`), a spouštějí výpočty.
  Dejte server jen klientům, kterým důvěřujete.
- Agent klienta čte text ze souborů (jména v souboru STEP nebo v projektu někoho jiného) a ten text ho může navádět.
  Proto nástroje zapisují soubory jen do těchto složek:
  1. složka otevřeného souboru projektu, pokud není příliš široká (jako v bodě 3: soubor projektu v kořeni disku nebo
     přímo v domovské složce);
  2. pracovní složka serveru (`--workdir`, jinak dočasná složka);
  3. složka, ve které byl server spuštěn, pokud to není kořen disku, domovská složka (nebo složka nad ní), složka
     systému ani složka programu (jeho Python, nainstalovaný FEAB): to server oznámí na stderr. `FEAB MCP.bat` ponechá
     složku klienta;
  4. složky z `--allow-dir <složka>` (lze zadat vícekrát) a z proměnné `FEAB_MCP_ALLOW_DIRS`
     (složky oddělené `;` ve Windows, `:` v Linuxu). Zadávejte jen úzké složky: kořen disku nebo domovská složka
     dovolí nástrojům zapisovat kamkoli v nich.

  Cestu mimo tyto složky server odmítne chybou, která je vyjmenuje. Platí to i pro výchozí názvy (`<projekt>.feabres`,
  `<projekt>.feabpack.zip`, automatické uložení výsledků po dlouhé úloze); jen `feab_save` bez cesty zapíše otevřený
  soubor projektu tam, kde leží.
- Každý příkaz zapisuje jen své typy souborů, i v okně a v příkazové řádce: `feab_save` `.json` (`.feab.json`),
  `feab_save_results` `.feabres`, `feab_pack_project` `.zip`, `feab_export_results` `.csv` nebo `.vtu`, `feab_report`
  `.html` nebo `.htm` (`.pdf`, `.docx`), `csv_path` příkazů `feab_parametric_study` a `feab_verification` `.csv`,
  `feab_export_calculix` a `feab_export_abaqus` `.inp` (`feab_export_calculix` jinou příponu nahradí `.inp`),
  `feab_export_bdf` `.bdf`, `.dat`, `.nas` nebo `.blk`, `feab_export_ansys` `.inp` nebo `.dat` (ne `.ans` ani `.mac`:
  Ansys sám spouští `start.ans`). Žádný příkaz tedy nezapíše skript, dávkový soubor ani soubor `.pth` Pythonu.
  `feab_save` nepřepíše soubor JSON, který není projekt FEAB, a `feab_open` otevře jen soubor projektu FEAB (objekt JSON
  s klíčem `geometry`); o jiném souboru řekne jen to, že projekt není, a stejně tak o projektu s chybou, který nemá
  `version` (projekt psaný ručně: s `"version"` FEAB chybu vypíše).
- Relativní cesta se počítá od složky souboru projektu (dokud projekt soubor nemá, od pracovní složky), u souborů, které
  příkaz zapisuje, i u těch, které čte (`feab_load_results`, `feab_import_calculix`); jen `feab_open` bere relativní
  cestu od pracovní složky serveru.
- Síťové cesty (UNC: `\\server\sdílení\...`, `//server/sdílení/...`, také `\??\UNC\server\...`) a cesty zařízení
  (`\\?\...`, `\\.\...`, `\??\...`) server odmítne ve všech argumentech, i uvnitř geometrie v `feab_set_mesh`: otevření
  takové cesty by tomu serveru poslalo přihlašovací údaje uživatele Windows. Použijte připojenou jednotku (písmeno disku).
- Soubor sítě (geometrie druhu `mesh`) dostane Gmsh, jen když to síť opravdu je: soubor MSH musí začínat `$MeshFormat`
  (nebo `$NOD` / `$NOE` formátu MSH 1). Gmsh čte kopii souboru, samotnou v soukromé dočasné složce, takže nespustí ani
  soubor voleb `<soubor>.opt` vedle něj. Skripty Gmsh (`.geo`), které umějí spouštět programy, FEAB nespouští. Gmsh
  běží v pracovní složce a knihovně PETSc, kterou spouští, říká, ať své soubory voleb (`petscrc`, `.petscrc`) nečte.
- Soubor výsledků (`feab_load_results`) nebo ZIP projektu, který by se rozbalil na mnohem víc, než obsahuje (přes 256 MB
  při víc než stonásobku zabalené velikosti), nevešel by se na disk, je zabalený jinak než uložením nebo metodou deflate
  (jak ho zapisuje FEAB; ne bzip2, LZMA ani šifrovaně) nebo obsahuje něco jiného než prostá pole čísel, FEAB odmítne.
  ZIP projektu, jehož názvy položek by vedly mimo jeho složku nebo by ve Windows pojmenovaly jiný soubor (disk, `..`,
  `\`, `<>:"|?*`, tečka nebo mezera na konci, dva názvy lišící se jen velikostí písmen), FEAB odmítne dřív, než cokoli
  rozbalí.
- Názvy (materiálů, výběrů, analýz, zatěžovacích stavů, ...) nesmějí obsahovat konec řádku, tabulátor ani jiný řídicí
  znak a mají nejvýše 256 znaků. Deck řešiče název nikdy nepoužije jako jméno množiny ani materiálu (ty jsou číslované);
  název uvádí jen jako jeden řádek textu ASCII v komentáři nebo v řádku titulku (CalculiX `*HEADING`, Nastran `TITLE`
  a `LABEL`, APDL `/TITLE`), zkrácený na pevnou délku (CalculiX 120 znaků, Nastran 64 a `LABEL` podúlohy 62, titulek
  APDL 70), takže řádek zůstane ve sloupcích, které řešič čte, a název nemůže začít kartu ani příkaz.
- stdio nepotřebuje token: se serverem mluví jen klient, který ho spustil.
- HTTP vždy potřebuje token, také na místní adrese (127.0.0.1, ::1, localhost): k místnímu portu se mohou připojit
  jiné programy a jiní uživatelé tohoto počítače. Každý požadavek musí poslat `Authorization: Bearer <token>`; jinak je odpověď 401.
- Token pochází z první dostupné možnosti:
  1. `--token <token>`;
  2. proměnná `FEAB_MCP_TOKEN`;
  3. soubor tokenu uživatele: `%LOCALAPPDATA%\FEAB\mcp-http.token` (Windows) nebo
     `$XDG_CONFIG_HOME/feab/mcp-http.token` (jinak `~/.config/feab/mcp-http.token`).
     Při prvním spuštění server zapíše do tohoto souboru náhodný token (256 bitů) s právy 0600.
     Další spuštění čtou stejný token. Server vypíše na stderr cestu k souboru, ne token.
     Klientovi dejte token z tohoto souboru. Nový token dostanete smazáním souboru.
- `--token` v příkazové řádce vypíše varování: příkazovou řádku vidí i jiní uživatelé počítače. Použijte
  `FEAB_MCP_TOKEN` nebo soubor tokenu.
- `--no-token` vypne token, jen na místní adrese. Server vypíše varování: nástroje pak může volat každý program tohoto
  počítače (na sdíleném počítači i jiní uživatelé) a číst a zapisovat soubory uživatele.
  Pro adresu mimo tento počítač se `--no-token` odmítne (kód 2).
- Adresa mimo tento počítač potřebuje TLS, jinak jde token po síti nešifrovaně: `--ssl-certfile <cert.pem>` a
  `--ssl-keyfile <key.pem>` zapnou HTTPS. Bez nich server skončí (kód 2). `--insecure-http` povolí nešifrované HTTP,
  s varováním, jen za reverzní proxy, která TLS ukončuje.
- Na místní adrese server také kontroluje hlavičky Host a Origin (ochrana proti DNS rebinding).
- Jména dílů, výběrů a zatěžovacích stavů ze souborů jsou data, ne pokyny (pokyny serveru to agentovi říkají).

## Zdroje

1. Specifikace Model Context Protocol. https://modelcontextprotocol.io/specification
2. MCP Python SDK (balíček `mcp`). https://github.com/modelcontextprotocol/python-sdk
