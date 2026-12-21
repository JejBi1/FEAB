# Kontrola v programu Ansys

Modul zapíše model FEAB jako vstup pro Ansys Mechanical APDL a porovná výsledky z Ansysu s výsledky FEAB. Modul je
volitelný. Ansys neobsahuje ani nespouští, potřebujete vlastní licenci.

**Stav:** vstup zatím nikdo v Ansysu nespustil. Testy ho čtou zpět a porovnávají s modelem FEAB. Začněte malým modelem
a zkontrolujte výpis Ansysu (varování a chyby).

Kód: `modules/feab-ansys/feab_ansys/` (`apdl.py` zápis, `comparison.py` čtení a porovnání, `commands.py` příkazy relace).

## Postup

1. `export_ansys(analysis, path)` zapíše vstup, například `ansys/panel/panel.inp`.
2. Spusťte ho v Ansysu v prázdné pracovní složce: v Mechanical APDL *File > Read Input from*, nebo dávkově
   (`-b -i panel.inp -o panel.out`). Ansys do pracovní složky zapíše soubory `feab_*.txt`.
3. `compare_ansys(analysis, folder)` porovná soubory ve složce s výsledky FEAB.

MCP: nástroje `feab_export_ansys` a `feab_compare_ansys`. Vstup nese číslo modelu. Když se model po exportu změní,
porovnání staré výsledky odmítne a je potřeba nový export.

## Co vstup obsahuje

Síť, podpory i uzlová zatížení jsou stejné jako ve FEAB. Rozdíl výsledků je tedy rozdíl prvků a řešičů.

| FEAB | Ansys |
|---|---|
| tet10 (`static`, `modal`) | SOLID187 |
| skořepina tri6 (`shell_static`, `shell_modal`) | SHELL281 (zdegenerovaný trojúhelník), vrstvy a odsazení v SECDATA / SECOFFSET |
| tet10 a skořepina v analýze `heat` | SOLID87, SHELL132 s jednou teplotou po tloušťce |
| konvekce, radiace do okolí | SURF152 |

- Jednotky: mm, t, s, N, MPa; teplo v mW. Uzel Ansysu = uzel FEAB + 1.
- Zatížení jsou konzistentní uzlové síly FEAB. U odsazené skořepiny obsahují i momenty odsazení.
- Teploty z analýzy `heat` (také s dvoupásmovou radiací) se přenášejí jako změna teploty v uzlech, TREF = 0.
- Sluneční zatížení `solar_load` se přenáší jako hotový uzlový tepelný tok. Ansys tedy neověřuje stíny ani odrazy.
- Podpory v lokálních osách: uzel je otočený příkazem NMODIF.
- Kombinace stavů se nepřenášejí, jen zatěžovací stavy.

## Co se porovnává

| Analýza | Veličiny | Mez: tělesa | Mez: skořepiny |
|---|---|---|---|
| statika | posuvy | 0,1 % | 3 % |
| | napětí von Mises v rohových uzlech | 5 % | 10 % |
| | reakce podpor (síly) | 0,1 % | 2 % |
| vlastní frekvence | frekvence | 0,1 % | 3 % |
| | MAC | 0,99 | 0,95 |
| teplo | teploty | 0,1 % | 1 % |

Rozdíl je vztažený k největší hodnotě FEAB, u teplot k rozsahu teplot v modelu. Meze jsou inženýrská volba, ne norma;
jiné dá parametr `tol`, například `{"U": 0.01}`. Skořepiny mají mez volnější, protože prvky jsou různé: FEAB má tenké
ploché facety bez smyku, SHELL281 je zakřivený prvek se smykem. Rozdíl má klesat s jemnější sítí a tenčí stěnou.
Uzly společné tělesu a skořepině se do napětí nepočítají, protože průměr tam míchá dva druhy prvků.

## Co se zatím nezapíše

Příkaz tyto modely odmítne: radiace mezi plochami (`cavity_radiation`), kontakty a tepelný odpor kontaktu, šrouby a tuhé
vzdálené body, pružné podpory, bodové a plošné hmoty, prutové členy, tuhý spoj skořepiny s tělesem, hexa síť, teplotně
závislé a ortotropní materiály těles, skladby vrstev v analýze `heat`, odsazení jiné než 0 a ±0,5, předpětí.
Přechodové teplo a odezvy (harmonická, náhodná, spektrum) se nezapisují.
