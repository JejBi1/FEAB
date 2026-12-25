# Kontrola v programu Nastran

Tento modul porovná výsledky FEAB s výsledky programu Nastran: NX / Simcenter Nastran, MSC Nastran nebo MYSTRAN. Modul
je volitelný. FEAB pracuje i bez něj.

Kód: volitelný modul `feab-nastran` (`modules/feab-nastran/feab_nastran/`: `bdf.py`, `extras.py`, `op2.py`, `comparison.py`, `run.py`, příkazy relace v `commands.py`). Testy: `modules/feab-nastran/tests/`.

## Co je potřeba

- Pro zápis souboru bulk data (BDF): nic navíc k FEAB.
- Pro čtení souboru OP2: balíček pyNastran (licence BSD-3, slučitelná s GPL-3.0-or-later). Nainstaluje se s tímto
  modulem (`"Install FEAB.bat" --modules nastran`, nebo `pip install -e modules/feab-nastran` v prostředí FEAB);
  samotný: `pip install pyNastran` v prostředí FEAB. FEAB ho načte, až když čte soubor OP2. Když chybí,
  příkaz skončí zprávou s instalačním příkazem.
- Pro výpočet BDF bez NX: MYSTRAN (licence MIT). FEAB ho nedodává. FEAB ho hledá v proměnné prostředí `FEAB_MYSTRAN`,
  potom v `tools/mystran/mystran[.exe]` (ve složce FEAB), potom v `PATH` (jen složky zadané plnou cestou, nikdy
  pracovní složka).

## Příkazy relace

| Příkaz | Použití |
|---|---|
| `export_bdf(analysis, path, modes=0)` | Zapíše diskrétní model analýzy `static` (SOL 101) nebo `modal` (SOL 103) do `path`. Nepočítá. |
| `compare_op2(analysis, path, mode="nx", tol=None)` | Vyřeší analýzu (když je třeba), přečte soubor OP2 a porovná. `path` = "" zapíše BDF, spustí MYSTRAN a porovná jeho OP2. |

MCP: nástroje `feab_export_bdf` a `feab_compare_op2`.

## Co obsahuje BDF

Všechna data jsou ze stejného diskrétního modelu, který používá řešič FEAB. Oba programy tedy řeší stejný model.

- Jednotky: mm, t, s, N, MPa. Hustota v t/mm^3. Hmotnost je tedy v t a `WTMASS` zůstává 1.
- `GRID` = uzel FEAB + 1. `CTETRA` (10 uzlů) = prvek FEAB + 1.
- Pořadí uzlů: pořadí tet10 ve FEAB je pořadí C3D10 programu CalculiX: rohy 1-4, potom středy hran 1-2, 2-3, 3-1,
  1-4, 2-4, 3-4. Pořadí CTETRA G1 ... G10 v Nastranu je stejné. Zápis kopíruje konektivitu. Test to ověří tvarovými
  funkcemi a polohou středů hran.
- Jeden `PSOLID` a jeden `MAT1` pro každou dvojici (materiál, hustota). `MAT1`: E, NU (z izotropní matice
  pružnosti), RHO, A = alfa, TREF = 0.
- Podpory: `SPC1` pro nulové hodnoty. `SPC` s hodnotou D pro předepsaný posuv. FEAB má jeden vektor předepsaných
  hodnot pro všechny zatěžovací stavy, stačí tedy jedna sada SPC. (`SPCD` k tomu není nutná.)
- Zatížení: karty `FORCE` z konzistentních uzlových sil FEAB (F = 1, N = vektor síly). Vektory zatížení jsou tedy
  stejné. Zápis nepoužívá `PLOAD4` ani `GRAV`, protože Nastran by pak zatížení integroval sám.
- Teplota: FEAB používá dT = T - T_ref. BDF má pro každý stav `TEMP` = dT a `TEMPD` 0, v subcase `TEMPERATURE(LOAD)`
  a v `MAT1` TREF = 0. Teplotní přetvoření je tedy v obou programech alfa x dT.
- SOL 101: jeden `SUBCASE` pro každý zatěžovací stav (`LABEL` = název stavu). Výstup: `DISPLACEMENT`, `SPCFORCES`,
  `STRESS`.
- SOL 103: `EIGRL` s ND tvary a NORM = MASS. `PARAM,COUPMASS,1` dává konzistentní hmotnost, kterou používá FEAB.
  Pro volné těleso přidá `export_bdf` 6 tvarů pro pohyby tuhého tělesa.
- `PARAM,POST,-1`: Nastran zapíše soubor OP2 s tabulkami geometrie.
- Formát: pevný malý formát polí (8 znaků) pro karty jen s celými čísly. Pevný velký formát (16 znaků, `GRID*`,
  `MAT1*`, `FORCE*`, `SPC*`, `TEMP*`) pro karty s reálnými čísly, zůstane tedy 10 platných číslic. Každé pokračování
  má výslovnou značku ve sloupcích 73-80 a 1-8.
- Názvy (titulek, zatěžovací stavy, materiály) jsou jen v `TITLE`, `LABEL` a v komentářích `$`. Zápis ponechá
  tisknutelné ASCII, jeden řádek, nejvýše 64 znaků. Název nemůže začít novou kartu ani nový příkaz.

Části mimo síť (`feab_nastran/extras.py`), přesně a čitelně pro MSC / NX Nastran i MYSTRAN (MYSTRAN nezná
DMIG, proto se DMIG nepoužívá):
- referenční bod tuhé plochy (vzdálené zatížení nebo podpora, bodová hmota, opěrná plocha FE šroubu) = jeden `GRID`
  se 6 stupni volnosti (id = počet uzlů sítě + dvojice + 1);
- každá vazbová rovnice (tuhé plochy, slepené plochy, podpory v lokálních osách, cyklická symetrie) = jedna `MPC`
  (množina 2, `MPC = 2` v řízení případů);
- symetrický blok (tuhost a hmota nosníku FE šroubu, plošné pružiny pružného uložení, bodová nebo plošná hmota) = jeho
  vlastní tvary: pro každý tvar pomocný `GRID` (volná jen složka 1) svázaný `MPC` q = phi . u, s `CELAS2` lambda
  k uzemněnému `GRID` (tuhost) nebo s `CONM2` lambda na něm (hmota). Energie je přesně 1/2 u^T A u;
- držený referenční bod (vzdálená podpora): `SPC` na složkách GRID;
- statika se zrychlením: setrvačnost hmot v referenčních bodech (šroub, hlava, matice, tuhá bodová hmota) jako `FORCE`
  / `MOMENT` na jejich GRID.
Stav předpětí šroubů FEAB není subcase: zatěžovací stavy jsou změny stavu (superpozice) jako ve FEAB; porovnání stav
předpětí vynechá (`not_compared`). Při porovnání s modelem postaveným v Nastranu nativně (RBE2, CBAR, CONM2) souhlasí
stejné veličiny, karty se liší.

Zápis skončí chybou pro: tepelné analýzy, vazbovou rovnici s posunem (předepsaná nenulová hodnota přes tuhou plochu),
teplotní změnu s vazbovými rovnicemi, prvky jiné než tet10, analýzy s propojenými vstupy (předpětí).

### Skořepiny (shell_static, shell_modal)

`feab_nastran/shell.py` zapíše stejný model jako vstup S6 pro CalculiX:
- `CTRIA6` e + 1 pro prvek FEAB e: pořadí tri6 ve FEAB (rohy, středy hran 1-2, 2-3, 3-1) je pořadí CTRIA6, normála prvku
  je tedy stejná jako ve FEAB;
- díl bez skladby: `MAT1` + `PSHELL` (stejný materiál pro membránu, ohyb s 12I/T^3 = 1 a příčný smyk s TS/T = 5/6);
  skladba: `MAT8` pro každý materiál vrstvy (E1 E2 NU12 G12 G1Z = G13 G2Z = G23 RHO) a `PCOMP` s vrstvami odspodu;
  osa materiálu je `CORD2R` pro každou skladbu (x = osa skladby, z = normála dílu) v poli MCID prvků, úhel vrstvy
  THETA se otáčí kolem normály prvku;
- posunutí dílu (plocha sítě ve vzdálenosti `offset` x t od střednice) je `ZOFFS` = -offset x t;
- uzel s místními osami (šikmá podpora) dostane `CD` = `CORD2R` svých os: jeho složky SPC i výsledky jsou v těchto
  osách (porovnání je otočí zpět do základních);
- podpory na složkách 1-6, `PARAM AUTOSPC YES` (CTRIA6 nemá tuhost v natočení kolem normály); zatížení jako `FORCE` a
  `MOMENT`;
- pruty rámu modelu s nosníky (nastavení `beams` 1): prvek B32R CalculiX (konec, střed, konec) jsou dva `CBAR` na
  stejných uzlech (zakřivený prut je řetěz tětiv), jeden `PBAR` na prut s hodnotami průřezu FEAB (A, I1 = Iz, I2 = Iy,
  J, K1 = A_sy / A, K2 = A_sz / A: skutečný průřez, i zaoblený rhs, jehož rohy BOX CalculiX vynechá), `MAT1` na prut,
  orientační vektor = osa y prutu v prvku; příhradový prut je `CROD` + `PROD`; uvolněný konec (kulový kloub: vlastní
  uzel svázaný v posuvech) je `MPC` složek 1-3 k uzlu rámu, CBAR na něm si nechá všechny stupně volnosti (= příznaky
  kloubu 456). Zatížení zůstávají uzlové síly FEAB (FORCE / MOMENT), takže vektory zatížení jsou shodné.
MYSTRAN nemá CTRIA6, proto `compare_op2` skořepiny potřebuje OP2 z NX nebo MSC Nastranu (`path`). Porovnání skořepin
srovná posuvy, síly podpor (momenty podpor k počátku jsou informativní: FEAB bere moment kompozitní podpory z celkové
rovnováhy) a tvary kmitů podle MAC posuvů.

### Frekvenční odezva (harmonic: SOL 111 / SOL 108)

`feab_nastran/response.py` zapíše harmonickou analýzu (objemový model) jako SOL 111 (metoda modal) nebo SOL 108 (metoda
direct):
- `FREQ` přesně s frekvencemi FEAB (mřížka nastavení a body kolem každého tvaru), oba programy tedy odpovídají na
  stejných frekvencích;
- každý sloupec zatížení stavu (jako `feab.analyses.harmonic`): konstrukční zatížení stavu (amplituda 1) a každé buzení
  `sine_base` jako jeho setrvačné zatížení na 1 g; každý sloupec je statická sada zatížení (`FORCE` / `MOMENT`, `LSEQ`,
  `LOADSET`) s `RLOAD1` a `TABLED1` své amplitudy na frekvencích FEAB; sloupce stavu tvoří jeden `DLOAD` jeho SUBCASE;
- zatížení od základny je vektor FEAB -M r d volných stupňů volnosti (`feab.analyses.harmonic.base_load_vector`,
  umístěný na stupně volnosti neznámých, takže redukce vazeb v Nastranu dá zatížení FEAB). Je to konvence pevné
  základny činitelů účasti FEAB: vazba volných stupňů volnosti s uzly základny přes konzistentní hmotu v něm není. Model
  postavený v NX s předepsaným pohybem základny tuto vazbu obsahuje; rozdíl pochází z prvků u základny a s jemnější
  sítí klesá;
- tlumení: poměrný útlum tvarů jako `TABDMP1` (CRIT, `SDAMPING`), strukturní eta jako `PARAM G`, Rayleigh jako
  `PARAM ALPHA1 / ALPHA2`;
- SOL 111: `EIGRL` s počtem pružných tvarů báze FEAB a `PARAM RESVEC YES` (reziduální vektory, obdoba statické
  korekce FEAB);
- výstup: komplexní `DISPLACEMENT` (relativní k základně).
`compare_op2` harmonické analýzy (OP2 z NX / MSC; MYSTRAN frekvenční odezvu nemá) porovná na společných frekvencích
křivky největší amplitudy posuvu a největšího absolutního zrychlení (-w^2 u + zrychlení základny) a jejich obálky v
uzlech; amplituda = |u| největší přes fázi, jako ve FEAB. Meze: `harmonic_direct` 1e-4 (metoda direct), `harmonic` 2 %
(metoda modal: statická korekce proti reziduálním vektorům).

Náhodné kmitání (`random_vibration`) používá stejný vstup s jedním SUBCASE pro každý sloupec `random_base`: jednotkové
zrychlení základny 1 g (přenosové funkce) na frekvencích FEAB (hustá mřížka kolem tvarů), jeho PSD jako `RANDPS`
(J = K = subcase: sloupce jsou nekorelované jako ve FEAB) s `TABRND1` (LOG LOG jako FEAB) v sadě `RANDOM` jeho stavu,
takže si lze ve vstupu vyžádat i vlastní náhodný výstup Nastranu. `compare_op2` ho nepotřebuje: RMS integruje z
přenosových funkcí v OP2 přesně jako FEAB (rozptyl = součet přes sloupce stavu a frekvence w S |H|^2, lichoběžníkové
váhy mřížky FEAB, vektorový součet složek) a porovná RMS (1 sigma) relativního posuvu a absolutního zrychlení v uzlech
(`random` 2 %; jiná síť: RMS FEAB interpolované do uzlů Nastranu, `random_mapped` 5 %).

## Co čte čtečka OP2

- Posuvy a síly SPC každého subcase SOL 101. Síla SPC je síla podpory na konstrukci. To je stejné jako reakce FEAB
  (vnitřní síla minus vnější síla ve vázaných stupních volnosti).
- Napětí CTETRA. Nastran je zapíše pro každý prvek v těžišti a ve 4 rohových uzlech. Mezi prvky je nepřůměruje.
  Čtečka zprůměruje rohové hodnoty v každém uzlu.
- SOL 103: vlastní čísla, frekvence a vlastní vektory.
- SOL 108 / 111: komplexní posuvy každého subcase na jeho frekvencích.
- Geometrii (`GRID`), když ji soubor OP2 má.
- Tabulku hmotnostních vlastností (`PARAM GRDPNT 0`, zapisuje se do každého vstupu): matici hmotnosti tuhého tělesa
  MO 6 x 6 k počátku.
- Síly v uzlech od prvků (`GPFORCE(PLOT) = ALL`: `export_bdf grid_forces=true` nebo `compare_op2` se `sections`):
  řádky prvků jako vnitřní síly prvků v uzlech. Znaménko řádků se určí ze souboru: v uzlu se zatížením nebo silou SPC
  dají řádky prvků NX / MSC součet minus tato síla (síly prvků na uzel, každý uzel má součet nula), řádky MYSTRAN 19.0
  plus tato síla (změřeno); čtečka obojí převede na vnitřní síly.
- OP2 ukládá hodnoty float32. Každá hodnota má tedy přibližně 7 platných číslic.

## Jak porovnání pracuje

1. Přiřazení uzlů. Čtečka najde každý uzel FEAB v souboru OP2:
   - podle čísla GRID (uzel + 1), ověřeno souřadnicemi, nebo
   - jen podle souřadnic (preprocesor uzly přečísloval), tolerance 1e-6 x velikost modelu.
   Když jsou sítě různé, pole FEAB se interpolují do uzlů Nastranu, které leží v síti FEAB (tvarové funkce tet10 prvku
   FEAB, který uzel obsahuje; uzel dál než 5 % velikosti prvku vně sítě se vynechá, `mapped_grids` = jejich počet). Bez
   geometrie uzlů v OP2 se porovnají jen celkové hodnoty (`limits`). Stejná výslednice reakcí pak říká jen to, že jsou
   stejná zatížení, proto verdikt chybí (`agrees` = null). Různé výslednice jsou neshoda.
2. Statika, stejná síť: největší relativní rozdíl posuvů, reakce každé podpory FEAB a výslednice reakcí. Tyto
   hodnoty dávají verdikt `agrees`.
3. Statika, jiná síť: výslednice reakcí a posuvy interpolované do přiřazených uzlů `U_mapped` (verdikt), největší
   posuv (jen informace).
4. Vlastní kmity: tvary tuhého tělesa se neporovnávají (frekvence pod 1 % první elastické frekvence FEAB). Se
   stejnou sítí: matice MAC (bez váhy, posuvy všech uzlů), párování podle největšího celkového MAC, rozdíl frekvencí
   každého páru. Téměř stejné frekvence (1e-4) se porovnají jako podprostor. S jinou sítí: stejné párování MAC na tvarech
   FEAB interpolovaných do přiřazených uzlů; bez geometrie uzlů frekvence v pořadí, bez MAC.
5. Napětí jsou jen informace. Nejsou ve verdiktu. Nastran dává rohová napětí prvků (čtečka je zprůměruje). FEAB dává
   uzlová napětí (hodnoty z Gaussových bodů extrapolované do rohů a zprůměrované, pravidlo CalculiX). Jsou to dvě různé
   rekonstrukce stejného pole. Porovnání použije jen rohové uzly.

6. Hmotnostní vlastnosti (OP2 má tabulku hmotnostních vlastností): hmotnost, těžiště a setrvačnost k počátku z MO
   proti matici hmotnosti tuhého tělesa R^T M R konzistentní hmoty FEAB (`feab.analyses.model_check.mass_properties`,
   stejná matice 6 x 6). Ve verdiktu při stejné síti (`mass` 1e-5), informativně při jiné síti nebo u skořepin (jen
   hmotnosti). MYSTRAN 19.0 v generátoru hmotnosti sčítá diagonálu sdružené hmoty SOL 103 (`PARAM COUPMASS`) (změřeno:
   37 % hmotnosti, přičemž frekvence souhlasí), proto modální běh MYSTRAN ukáže hmotnosti jen informativně.
7. Síly v řezech (`sections` = [{name, point, normal, parts}] jako u `section_force`; statika objemového modelu, stejná
   síť, OP2 ze vstupu, který zapsal FEAB: číslo prvku = prvek FEAB + 1): síla a moment, kterými záporná strana působí na
   kladnou, z vnitřních sil prvků FEAB a ze sil v uzlech Nastranu od stejných prvků ve stejných uzlech řezu. Verdikt
   `sections` 1e-4 (síla / měřítko stavu, moment / měřítko x velikost modelu). Rozhraní mezi díly (parts bez normály)
   je síla v rozhraní dílů.

Výchozí meze (mění je `tol`): posuvy 1e-4, reakce 1e-4, frekvence 1e-3, MAC 0,99; jiná síť (jiná diskretizace):
`U_mapped` 0,05, `frequency_mapped` 0,05, `mac_mapped` 0,9. Ověření:
`tests/test_nastran.py::test_another_mesh_compares_mapped_displacements_and_mac` (dvě sítě konzoly: posuvy < 2 %,
MAC > 0,99, frekvence < 2 %).

## Postup porovnání (konstrukce spočtená v NX)

Postup A - stejná síť (doporučený pro ověření řešičů):

1. Vytvořte model FEAB a vyřešte ho.
2. `export_bdf(analysis, "model.bdf")`.
3. Otevřete `model.bdf` v NX (Simcenter, import souboru Nastran) nebo ho spusťte řešičem Nastran. Síť neměňte.
4. `compare_op2(analysis, "model.op2")`. Přiřazení uzlů je `ids`. Posuvy, reakce, frekvence a MAC se porovnají uzel po
   uzlu.

Postup B - model NX (vlastní síť v NX):

1. Vyřešte model NX. Ponechte soubor OP2 (`PARAM,POST,-1`).
2. Vytvořte model FEAB stejné konstrukce (stejná geometrie, materiály, podpory a zatížení) a vyřešte ho.
3. `compare_op2(analysis, "nx_model.op2")`. Když uzly nesouhlasí, výsledek má jen celkové hodnoty: frekvence v
   pořadí, výslednici reakcí, největší posuv. Pro porovnání polí exportujte síť FEAB do NX (postup A).

Zkontrolujte jednotky v NX: FEAB používá mm, t, s, N, MPa. Model NX v jiných jednotkách dá špatné porovnání.

## Stav ověření

- pyNastran 1.4.1 přečte BDF, který FEAB zapíše: stejné uzly, prvky, materiály, zatížení, podpory a teploty (test).
- Čtečka OP2 a porovnání: ověřeno soubory OP2, které zapíše pyNastran ze známých polí (také přečíslované uzly, jiná
  síť, prohozené tvary, volné těleso).
- Celý cyklus s MYSTRAN 19.0 (`tools/mystran`): SOL 101 a SOL 103 konzoly; tuhá bodová hmota na tuhé ploše s gravitací
  a pružným uložením: U na 4e-8, reakce na 6e-9, frekvence na 4e-5, MAC 1,0; tuhá vzdálená síla s momentem: U na 3e-8;
  dvě desky s předepnutým M10: zatěžovací stav U na 3e-8, tvary s hmotou šroubu na 5e-4 (`tests/test_nastran.py`).
- Hmotnostní vlastnosti a síly v řezech s MYSTRAN 19.0 (`test_mystran_mass_properties_and_section_forces`):
  hmotnost, těžiště a setrvačnost statického vstupu na 3e-8; dva rovinné řezy konzoly na 6e-8. Volné těleso v SOL 103
  dává v MYSTRAN 19.0 chybné tvary (falešný tvar 689 Hz, chybějící pružné tvary; posun EIGRL nepomůže), proto
  `compare_op2` volný modální model bez `path` odmítne.
- Frekvenční odezva: pyNastran přečte zpět vstup (FREQ = body FEAB, tabulky = amplitudy FEAB, zatížení od základny
  po redukci vazeb = zatížení FEAB, i s tuhou bodovou hmotou); porovnání s OP2 přímého komplexního řešení matic FEAB:
  5e-8 pro obě metody; náhodné kmitání: karty RANDPS / TABRND1 přečtené zpět, RMS přímých přenosových funkcí proti
  FEAB 1e-8 (`tests/test_nastran_response.py`).
- NX / Simcenter Nastran: nespuštěno. Instalace NX na vývojovém počítači nemá spustitelný řešič.

- Skořepiny: pyNastran přečte zpět vstup (uzly s místními osami, CTRIA6, smíšený model s CTETRA za skořepinami, PSHELL / PCOMP / MAT8 a osa materiálu,
  posunutí, podpory, FORCE / MOMENT = zatížení FEAB); porovnání s OP2 v místních osách uzlů
  (`tests/test_nastran_shell.py`). V Nastranu nespuštěno (zde žádný řešič, MYSTRAN nemá CTRIA6).
- Nosníky smíšeného modelu: dva CBAR na prvek B32R na jeho uzlech, PBAR = hodnoty průřezu FEAB na 1e-9 (velké pole),
  K1 K2 = smykové plochy, CROD + PROD příhradového prutu, vazba MPC uvolněného konce, uzly zakřiveného prutu na oblouku
  (`tests/test_nastran_shell.py`).

Zatím ne: rámové analýzy (frame_static, ...) jako vstup, nativní karty RBE2 / CONM2 (části mimo síť jsou přesné MPC a pružiny
a hmoty tvarů), SOL 105 (vzpěr), SOL 112 (přechodová odezva), SOL 200, volby výstupu napětí v PSOLID.

## Zdroje

- MSC Nastran Quick Reference Guide a Simcenter Nastran Quick Reference Guide: formáty bulk data (malý a velký formát
  polí, pokračování), GRID, CTETRA, PSOLID, MAT1, SPC, SPC1, FORCE, TEMP, TEMPD, EIGRL, PARAM POST a COUPMASS, příkazy
  case control. V této práci neověřeno proti dokumentu (zapsáno podle známého formátu); pole karet ověřte v příručce
  své verze Nastranu.
- Dokumentace pyNastran: https://pynastran-git.readthedocs.io/ (čtení BDF a OP2, zápis OP2 použitý v testech).
- MYSTRAN: https://github.com/MYSTRANsolver/MYSTRAN (licence MIT).
