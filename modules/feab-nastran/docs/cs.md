# Kontrola v programu Nastran

Volitelný modul `feab-nastran` porovnává výsledky FEAB s Nastranem: NX / Simcenter Nastran, MSC Nastran nebo MYSTRAN. Zapíše
model FEAB jako soubor bulk data (BDF) a přečte výsledky ze souboru OP2.

## Postup

**Postup A: stejná síť** (doporučený, ověřuje řešiče uzel po uzlu)

1. Vytvořte model FEAB a vyřešte ho.
2. `export_bdf(analysis, "model.bdf")`.
3. Spusťte `model.bdf` v Nastranu, nebo ho importujte do NX (Simcenter). Síť neměňte.
4. `compare_op2(analysis, "model.op2")`.

U těles ve statice nebo vlastním kmitání udělá kroky 2 a 3 MYSTRAN: `compare_op2(analysis)` bez cesty.

**Postup B: model s vlastní sítí v NX**

1. Vyřešte model NX. Ponechte soubor OP2 s tabulkami geometrie (`PARAM,POST,-1`).
2. Vytvořte model FEAB stejné konstrukce (geometrie, materiály, podpory, zatížení) a vyřešte ho.
3. `compare_op2(analysis, "nx_model.op2")`. FEAB svá pole interpoluje do uzlů Nastranu. Když OP2 nemá geometrii uzlů,
   porovnají se jen celkové hodnoty: frekvence v pořadí, výslednice reakcí, největší posuv.

Zkontrolujte jednotky v NX: FEAB používá mm, t, s, N, MPa. Model NX v jiných jednotkách dá špatné porovnání.

## Co je potřeba

| K čemu | Potřebujete |
|---|---|
| zápis BDF | nic navíc k FEAB |
| čtení OP2 | balíček pyNastran (licence BSD-3); přinese ho modul, jinak `pip install pyNastran` v prostředí FEAB |
| výpočet bez NX a MSC | MYSTRAN (licence MIT), FEAB ho nedodává |

- Instalace modulu: `"Install FEAB.bat" --modules nastran`, nebo `pip install -e modules/feab-nastran` v prostředí FEAB.
- MYSTRAN hledá FEAB v proměnné `FEAB_MYSTRAN`, potom v `tools/mystran/mystran[.exe]` ve složce FEAB, potom v `PATH` (jen
  složky s plnou cestou, nikdy pracovní složka).

## Příkazy

| Příkaz | Použití |
|---|---|
| `export_bdf(analysis, path, modes=0, grid_forces=False)` | Zapíše diskrétní model; nepočítá. `modes` = 0 vezme nastavení analýzy. `grid_forces` přidá výstup pro síly v řezech. |
| `compare_op2(analysis, path="", mode="nx", tol=None, sections=None)` | Když je třeba, analýzu vyřeší, přečte OP2 a porovná. Prázdná `path` spustí MYSTRAN. `mode` je `nx` nebo `msc`. |

| Analýza | Řešení v Nastranu | MYSTRAN |
|---|---|---|
| `static` | SOL 101 | ano |
| `modal` | SOL 103 | ano, ne pro volné těleso |
| `shell_static`, `shell_modal` | SOL 101, SOL 103 | ne: nemá CTRIA6 |
| `harmonic`, metoda modal / direct | SOL 111 / SOL 108 | ne: nemá frekvenční odezvu |
| `random_vibration` | SOL 111 | ne |

## Verdikt a meze

`agrees` platí, když je každá hodnota níže v mezi. Mez změníte v `tol`.

| Hodnota | Stejná síť | Jiná síť |
|---|---|---|
| posuvy | `U` 1e-4 | `U_mapped` 0,05 |
| reakce každé podpory a výslednice | `reactions` 1e-4 | jen výslednice |
| frekvence | `frequency` 1e-3 | `frequency_mapped` 0,05 |
| tvary kmitů (MAC) | `mac` 0,99 | `mac_mapped` 0,9 |
| hmotnost, těžiště, setrvačnost | `mass` 1e-5 | jen informace |
| síly v řezech (síla / měřítko stavu, moment / měřítko x velikost modelu) | `sections` 1e-4 | - |
| harmonické křivky a obálky | `harmonic_direct` 1e-4, `harmonic` 2 % (statická korekce proti reziduálním vektorům) | - |
| RMS náhodného kmitání (1 sigma) | `random` 2 % | `random_mapped` 5 % |

- **Napětí jsou jen informace.** Nastran dává rohová napětí prvků a čtečka je zprůměruje. FEAB extrapoluje hodnoty
  z Gaussových bodů do rohů a zprůměruje je. Jsou to dvě rekonstrukce stejného pole.
- **Bez geometrie uzlů** říkají stejné výslednice jen to, že jsou stejná zatížení. Verdikt pak chybí (`agrees` = null);
  různé výslednice jsou neshoda.

## Jak porovnání pracuje

1. **Uzly.** FEAB najde své uzly v OP2 podle čísla GRID (uzel + 1, ověřeno souřadnicemi), nebo jen podle souřadnic
   (tolerance 1e-6 x velikost modelu). Na jiné síti interpoluje svá pole tvarovými funkcemi tet10 do uzlů uvnitř své sítě.
   Uzel dál než 5 % velikosti prvku vně sítě se vynechá; `mapped_grids` je počet použitých uzlů.
2. **Tvary kmitů.** Tuhé tvary se vynechají (pod 1 % první pružné frekvence). Ostatní se párují podle největšího celkového
   MAC (bez váhy, posuvy). Frekvence bližší než 1e-4 se porovnají jako podprostor.
3. **Hmotnostní vlastnosti.** Tabulka hmotností z OP2 se porovná s maticí hmotnosti tuhého tělesa R^T M R z FEAB
   (`feab.analyses.model_check.mass_properties`), obě 6 x 6 k počátku. U skořepin jen hmotnosti, jako informace.
4. **Síly v řezech** (`sections` = `[{name, point, normal, parts}]` jako u `section_force`). FEAB porovná sílu a moment,
   kterými záporná strana působí na kladnou, u statiky těles a OP2 z vlastního vstupu. `parts` bez normály je rozhraní mezi
   díly.
5. **Skořepiny.** Porovnají se posuvy, síly podpor a tvary kmitů. Momenty podpor k počátku jsou informace: FEAB je bere
   z celkové rovnováhy.
6. **Harmonická odezva.** Křivky největší amplitudy posuvu a největšího absolutního zrychlení (-w^2 u + základna) a jejich
   obálky v uzlech. Amplituda je |u|, největší přes fázi.
7. **Náhodné kmitání.** FEAB integruje RMS z přenosových funkcí v OP2 stejně jako ve své analýze: rozptyl je součet
   w S |H|^2 přes sloupce a frekvence. Náhodný výstup Nastranu k tomu nepotřebuje.

## Co obsahuje BDF

Všechna data jsou z diskrétního modelu, který používá řešič FEAB. Oba programy tedy řeší stejný model.

### Objemový model

- **Jednotky:** mm, t, s, N, MPa. Hmotnost je v t a `WTMASS` zůstává 1.
- **Síť:** `GRID` = uzel FEAB + 1, `CTETRA` (10 uzlů) = prvek FEAB + 1. Pořadí uzlů je stejné ve FEAB, v C3D10 CalculiXu
  i v Nastranu; test ho ověří tvarovými funkcemi a polohou středů hran.
- **Materiál:** jeden `PSOLID` a jeden `MAT1` pro každou dvojici materiálu a hustoty.
- **Podpory:** `SPC1` pro nulové hodnoty, `SPC` s hodnotou D pro předepsaný posuv. Jedna sada slouží všem zatěžovacím
  stavům.
- **Zatížení:** karty `FORCE` s konzistentními uzlovými silami FEAB. `PLOAD4` ani `GRAV` se nepoužívá: Nastran by zatížení
  integroval sám.
- **Teplota:** `TEMP` = T - T_ref, `TEMPD` 0 a `MAT1` s TREF = 0, takže teplotní přetvoření je v obou programech alfa x dT.
- **SOL 101:** jeden `SUBCASE` na zatěžovací stav (`LABEL` = jeho název) s posuvy, silami podpor a napětími.
- **SOL 103:** `EIGRL` s NORM = MASS a `PARAM,COUPMASS,1` (konzistentní hmotnost jako FEAB). Volné těleso dostane 6 tvarů
  navíc.
- **Formát:** reálná čísla ve velkém poli (16 znaků), zůstane tedy 10 platných číslic. Názvy jsou jen v `TITLE`, `LABEL` a
  v komentářích `$`: tisknutelné ASCII, jeden řádek, nejvýše 64 znaků. Název nemůže začít kartu ani příkaz.

### Části mimo síť

Zápis je přesný a přečte ho NX, MSC i MYSTRAN (MYSTRAN nemá DMIG, proto se nepoužívá):

| FEAB | Nastran |
|---|---|
| referenční bod tuhé plochy (vzdálené zatížení nebo podpora, bodová hmota, opěrná plocha šroubu) | `GRID` se 6 stupni volnosti, id = počet uzlů sítě + dvojice + 1 |
| vazbová rovnice (tuhé a slepené plochy, podpory v místních osách, cyklická symetrie) | jedna `MPC` (množina 2) |
| symetrický blok (tuhost a hmota FE šroubu, pružné uložení, bodová nebo plošná hmota) | jeho vlastní tvary: pomocný `GRID` se složkou 1, `MPC` q = phi . u a `CELAS2` (tuhost) nebo `CONM2` (hmota) s vlastním číslem; energie je přesně 1/2 u^T A u |
| držený referenční bod | `SPC` na jeho složkách |
| zrychlení ve statice na hmoty v referenčních bodech | `FORCE` / `MOMENT` na jejich GRID |

Stav předpětí šroubů není subcase a porovnání ho vynechá (`not_compared`): zatěžovací stavy jsou změny stavu jako ve FEAB.
Model postavený v Nastranu nativně (RBE2, CBAR, CONM2) dá stejné veličiny s jinými kartami.

### Skořepiny

| FEAB | Nastran |
|---|---|
| prvek e | `CTRIA6` e + 1 se stejným pořadím uzlů a normálou |
| díl bez skladby | `MAT1` + `PSHELL`: stejný materiál pro membránu, ohyb (12I/T^3 = 1) a smyk (TS/T = 5/6) |
| skladba | `MAT8` na materiál vrstvy, `PCOMP` s vrstvami odspodu, `CORD2R` osy skladby v poli MCID, úhel vrstvy THETA kolem normály |
| posunutí dílu | `ZOFFS` = -offset x t |
| uzel s místními osami | `CD` = `CORD2R`; porovnání jeho výsledky otočí zpět do základních os |
| podpory a zatížení | složky 1-6, `PARAM AUTOSPC YES` (CTRIA6 nemá tuhost v natočení kolem normály), `FORCE` a `MOMENT` |

S nastavením `beams` = 1 má vstup i pruty rámu. Prvek B32R jsou dva `CBAR` na stejných uzlech, zakřivený prut je řetěz
tětiv. `PBAR` nese hodnoty průřezu FEAB (A, I1 = Iz, I2 = Iy, J, K1 = A_sy / A, K2 = A_sz / A), i zaobleného rhs, jehož rohy
BOX CalculiXu vynechá. Příhradový prut je `CROD` + `PROD`. Uvolněný konec je `MPC` složek 1-3 k uzlu rámu.

### Frekvenční odezva a náhodné kmitání

- **Frekvence:** `FREQ` přesně s frekvencemi FEAB, oba programy tedy odpovídají ve stejných bodech.
- **Zatížení:** každý sloupec zatížení stavu je statická sada (`LSEQ`, `LOADSET`) s `RLOAD1` a `TABLED1` své amplitudy.
  Sloupce stavu tvoří jeden `DLOAD`.
- **Buzení základny:** setrvačné zatížení -M r d volných stupňů volnosti (`feab.analyses.harmonic.base_load_vector`). Není
  v něm vazba volných stupňů volnosti s uzly základny přes konzistentní hmotu. Model NX s předepsaným pohybem základny ji
  má. Rozdíl pochází z prvků u základny a s jemnější sítí klesá.
- **Tlumení:** poměrný útlum tvarů `TABDMP1`, strukturní eta `PARAM G`, Rayleigh `PARAM ALPHA1 / ALPHA2`.
- **SOL 111:** `EIGRL` s počtem pružných tvarů FEAB a `PARAM RESVEC YES` (reziduální vektory, obdoba statické korekce).
- **Náhodné kmitání:** jeden `SUBCASE` na sloupec `random_base` s jednotkovým zrychlením základny 1 g. Jeho PSD je v `RANDPS`
  a `TABRND1` (LOG LOG, nekorelované sloupce jako ve FEAB).

### Co se nezapisuje

Export skončí chybou pro:

- tepelné analýzy, rámy (`frame_static` ...), vzpěr (SOL 105), přechodovou odezvu (SOL 112);
- jinou síť než tet10 nebo tri6, statiku nebo vlastní kmitání s propojeným vstupem (předpětí);
- kontakty a teplotně závislé materiály;
- teplotní změnu v modelu s vazbovými rovnicemi a teplotu skořepin;
- předepsanou nenulovou hodnotu přes tuhou plochu nebo přes podporu v místních osách.

Nepodporuje se ani SOL 200 a volby výstupu napětí v PSOLID.

## Co čte čtečka OP2

- Posuvy a síly podpor každého subcase. Síla podpory má stejný význam jako reakce FEAB.
- Napětí CTETRA v rohových uzlech. Nastran je mezi prvky neprůměruje; čtečka ano.
- Vlastní čísla, frekvence a vlastní vektory; komplexní posuvy na každé frekvenci.
- Geometrii (`GRID`) a tabulku hmotnostních vlastností, když je soubor má. Každý vstup z FEAB o tabulku žádá
  (`PARAM GRDPNT 0`).
- Síly v uzlech od prvků (`GPFORCE`), které zapíše `export_bdf` s `grid_forces` nebo `compare_op2` se `sections`. Znaménko se
  liší: řádky prvků dají v uzlu součet minus zatížení v NX / MSC, plus zatížení v MYSTRAN 19.0 (změřeno). Čtečka znaménko
  určí ze souboru.

OP2 ukládá hodnoty float32, asi 7 platných číslic.

## Stav ověření

| Co | Jak | Shoda |
|---|---|---|
| BDF tělesa | pyNastran 1.4.1 ho přečte zpět | stejné uzly, prvky, materiály, zatížení, podpory, teploty |
| čtečka OP2 a porovnání | soubory OP2, které pyNastran zapíše ze známých polí | i přečíslované uzly, jiná síť, prohozené tvary, volné těleso |
| dvě sítě konzoly (`test_another_mesh_compares_mapped_displacements_and_mac`) | porovnání s interpolací | posuvy < 2 %, frekvence < 2 %, MAC > 0,99 |
| konzola, SOL 101 a 103; tuhá bodová hmota s gravitací a pružným uložením | MYSTRAN 19.0 | U 4e-8, reakce 6e-9, frekvence 4e-5, MAC 1,0 |
| tuhá vzdálená síla s momentem | MYSTRAN 19.0 | U 3e-8 |
| dvě desky s předepnutým M10 | MYSTRAN 19.0 | zatěžovací stav U 3e-8, tvary s hmotou šroubu 5e-4 |
| hmotnostní vlastnosti a dva řezy (`test_mystran_mass_properties_and_section_forces`) | MYSTRAN 19.0 | 3e-8, řezy 6e-8 |
| harmonická odezva, obě metody | OP2 přímého komplexního řešení matic FEAB | 5e-8 |
| RMS náhodného kmitání | stejné přenosové funkce | 1e-8 |
| skořepiny a pruty smíšeného modelu | pyNastran přečte vstup zpět; OP2 v místních osách | hodnoty průřezu 1e-9 |

- **NX / Simcenter Nastran: nespuštěno.** Vývojový počítač nemá spustitelný řešič. Skořepiny proto neběžely v žádném
  Nastranu.
- **MYSTRAN 19.0, volné těleso v SOL 103:** dává chybné tvary (falešný tvar 689 Hz, chybějící pružné tvary). Proto
  `compare_op2` volný modální model bez `path` odmítne.
- **MYSTRAN 19.0, hmotnost v SOL 103:** generátor hmotnosti sčítá diagonálu sdružené hmoty (změřeno: 37 % hmotnosti, přičemž
  frekvence souhlasí). Hmotnosti takového běhu jsou proto jen informace.

Kód: `modules/feab-nastran/feab_nastran/`. Testy: `test_nastran.py`, `test_nastran_response.py`, `test_nastran_shell.py` v `modules/feab-nastran/tests/`.

## Zdroje

- MSC Nastran Quick Reference Guide a Simcenter Nastran Quick Reference Guide: formáty bulk data, karty a case control. Pole
  karet jsou zapsaná podle známého formátu a **neověřená proti dokumentu**: ověřte je v příručce své verze Nastranu.
- Dokumentace pyNastran: https://pynastran-git.readthedocs.io/
- MYSTRAN: https://github.com/MYSTRANsolver/MYSTRAN (licence MIT).
