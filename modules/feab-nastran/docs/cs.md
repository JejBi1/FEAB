# Kontrola v programu Nastran

Tento modul porovná výsledky FEAB s výsledky programu Nastran: NX / Simcenter Nastran, MSC Nastran nebo MYSTRAN. Modul
je volitelný. FEAB pracuje i bez něj.

Kód: volitelný modul `feab-nastran` (`modules/feab-nastran/feab_nastran/`: `bdf.py`, `extras.py`, `op2.py`, `comparison.py`, `run.py`, příkazy relace v `commands.py`). Testy: `modules/feab-nastran/tests/`.

## Co je potřeba

- Pro zápis souboru bulk data (BDF): nic navíc k FEAB.
- Pro čtení souboru OP2: balíček pyNastran (licence BSD-3, slučitelná s GPL-3.0-or-later). Instalace:
  `pip install pyNastran` nebo `pip install feab[nastran]`. FEAB ho načte, až když čte soubor OP2. Když chybí,
  příkaz skončí zprávou s instalačním příkazem.
- Pro výpočet BDF bez NX: MYSTRAN (licence MIT). FEAB ho nedodává. FEAB ho hledá v proměnné prostředí `FEAB_MYSTRAN`,
  potom v `tools/mystran/mystran[.exe]` (ve složce FEAB nebo v nadřazené složce), potom v `PATH`.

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

## Co čte čtečka OP2

- Posuvy a síly SPC každého subcase SOL 101. Síla SPC je síla podpory na konstrukci. To je stejné jako reakce FEAB
  (vnitřní síla minus vnější síla ve vázaných stupních volnosti).
- Napětí CTETRA. Nastran je zapíše pro každý prvek v těžišti a ve 4 rohových uzlech. Mezi prvky je nepřůměruje.
  Čtečka zprůměruje rohové hodnoty v každém uzlu.
- SOL 103: vlastní čísla, frekvence a vlastní vektory.
- Geometrii (`GRID`), když ji soubor OP2 má.
- OP2 ukládá hodnoty float32. Každá hodnota má tedy přibližně 7 platných číslic.

## Jak porovnání pracuje

1. Přiřazení uzlů. Čtečka najde každý uzel FEAB v souboru OP2:
   - podle čísla GRID (uzel + 1), ověřeno souřadnicemi, nebo
   - jen podle souřadnic (preprocesor uzly přečísloval), tolerance 1e-6 x velikost modelu.
   Když jsou sítě různé, pole FEAB se interpolují do uzlů Nastranu, které leží v síti FEAB (tvarové funkce tet10 prvku
   FEAB, který uzel obsahuje; uzel dál než 5 % velikosti prvku vně sítě se vynechá, `mapped_grids` = jejich počet). Bez
   geometrie uzlů v OP2 se porovnají jen celkové hodnoty (`limits`).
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

Výchozí meze (mění je `tol`): posuvy 1e-4, reakce 1e-4, frekvence 1e-3, MAC 0,99; jiná síť (jiná diskretizace):
`U_mapped` 0,05, `frequency_mapped` 0,05, `mac_mapped` 0,9. Ověření:
`tests/test_nastran.py::test_another_mesh_compares_mapped_displacements_and_mac` (dvě sítě konzoly: posuvy < 2 %,
MAC > 0,99, frekvence < 2 %).

## Postup pro diplomovou práci (konstrukce spočtená v NX)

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
- NX / Simcenter Nastran: nespuštěno. Instalace NX na vývojovém počítači nemá spustitelný řešič.

Zatím ne: skořepiny, prutové konstrukce, nativní karty RBE2 / CBAR / CONM2 (části mimo síť jsou přesné MPC a pružiny
a hmoty tvarů), SOL 105 (vzpěr), SOL 111 / 112 (odezva), SOL 200, volby výstupu napětí v PSOLID.

## Zdroje

- MSC Nastran Quick Reference Guide a Simcenter Nastran Quick Reference Guide: formáty bulk data (malý a velký formát
  polí, pokračování), GRID, CTETRA, PSOLID, MAT1, SPC, SPC1, FORCE, TEMP, TEMPD, EIGRL, PARAM POST a COUPMASS, příkazy
  case control. V této práci neověřeno proti dokumentu (zapsáno podle známého formátu); pole karet ověřte v příručce
  své verze Nastranu.
- Dokumentace pyNastran: https://pynastran-git.readthedocs.io/ (čtení BDF a OP2, zápis OP2 použitý v testech).
- MYSTRAN: https://github.com/MYSTRANsolver/MYSTRAN (licence MIT).
