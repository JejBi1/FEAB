# 4. Kalkulačky a knihovna materiálů

[Obsah průvodce](../README.md) · Předchozí: [3. Typické úlohy](03_typical_tasks.md) · Další: [5. Jak poznat špatný výsledek](05_checking_results.md)

## Kalkulačky

Analytické výpočty bez sítě: rychlý odhad před MKP a kontrola MKP výsledku.

### Otevření

**Nástroje > Kalkulačky...** nebo tlačítko **Kalkulačky** vpravo na liště fází. Okno **Analytická kalkulačka**.

### Skupiny v pásu

| Skupina | Kalkulačky |
|---|---|
| Průřezy a nosníky | Průřez (v pásu „Řez“), Nosník, Spojitý nosník, Zakřivený prut, Prstenec, Krut, Ohyb + krut |
| Stabilita | Vzpěr |
| Spoje | Šroubový spoj, Skupina šroubů, Svary, Lepený spoj, Lisovaný spoj, Zaklapávací spoj, Pero, drážkování, Čep, kolík, Nýty, Příruba |
| Desky | Deska |
| Dynamika | Frekvence, Tlumení, Kritické otáčky |
| Strojní součásti | Tření, Pružiny, Hřídel, Ložiska, Únava |
| Materiály | Tvrdost |

Metody a normy každé kalkulačky: [docs/methods/cs/analytic.md](../../methods/cs/analytic.md).

### Postup

1. V pásu klikněte na kalkulačku. Nahoře je název, popis a schéma.
2. **Příklad** vyplní formulář řešeným příkladem. Začněte jím: uvidíte, co pole znamenají a jaký výsledek čekat.
3. Změňte hodnoty. Popis pole je v bublině nad jeho názvem. Průřez se vybírá tlačítky s náčrtkem druhu (I, U, L, T,
   obdélník, kruh, trubka, uzavřený profil, ohýbaný C), pak profil EN z tabulek (IPE, HEA, HEB, HEM, UPE, UPN, L, CHS, SHS,
   RHS) a velikost, nebo **Vlastní rozměry**; pod výběrem jsou A, I_y, I_z a I_t.
4. **Spočítat**.
5. Vpravo je výsledek:
   - stav: **Spočítáno**, **Spočítáno, ale samokontrola selhala** nebo **Nespočítáno**,
   - tabulka **Veličina / Hodnota / Jednotka**,
   - **Posudky** s pruhy **Využití** (**Účinek** proti **Mez**), nahoře nejvyšší využití,
   - **Průběhy** (například M(x), průhyb), **Poznámky** (meze platnosti, předpoklady).

### Živé schéma

- Schéma ukazuje zadané hodnoty u symbolů a kreslí rozměry v poměru podle zadání.
- Překreslí se 250 ms po poslední změně formuláře.
- Po **Spočítat** ukáže rozhodující hodnotu, obarvenou podle nejhoršího využití. Změna formuláře výsledek ze schématu smaže.

### Typické chyby

- Jednotky: délky v mm, síly v N, napětí v MPa, jako v celém FEAB.
- Výsledek se samokontrolou, která selhala, nepoužívejte. Přečtěte **Poznámky**.
- Kalkulačka platí v mezích svého modelu (štíhlost, tenká stěna, rozsah tabulek). Meze jsou v **Poznámkách**.

## Knihovna materiálů

68 jakostí v 9 skupinách (konstrukční oceli, strojní oceli, nerezové oceli, litiny a lité oceli, hliník, slitiny mědi,
titan / nikl / hořčík, plasty, ostatní) s ekvivalenty podle
EN, W.Nr., ČSN, starých DIN, ASTM / AISI, UNS, JIS a GB.

### Hledání a přidání

1. **Materiály > Knihovna materiálů...**
2. Pole **Hledat: název, W.Nr., ASTM, ČSN, JIS ...**: napište libovolné označení (`1.4301`, `17 240`, `304`, `SUS304`).
   Rozbalovací seznam omezí skupinu (**Všechny skupiny**).
3. Klik na sloupec seřadí tabulku.
4. Karta **Podrobnosti**: **Označení podle norem**, **Vlastnosti**, **Re / Rm podle normy dané jakosti**, **Zdroj**.
5. **Přidat do projektu**. Materiál dostane jméno podle id knihovny.

### Materiály s teplotní závislostí

Položky s příponou **-T** (např. `S355J2-T`, `1.4301-T`, `6082-T6-T`, a nádobové oceli `P265GH`, `P355GH`) mají tabulku
vlastností podle teploty (EN 1993-1-2, EN 10088-2, EN 1999-1-2, EN 10028-2). Použijte je u teplotně namáhaných dílů.
Analýza bez teplotního stavu u nich ukáže varování a počítá s hodnotami při referenční teplotě; pro běžné výpočty za
pokojové teploty volte položku bez přípony.

### Srovnání norem

1. **Materiály > Srovnání norem...** (knihovna se otevře na kartě **Porovnat**).
2. **Ctrl** nebo **Shift + klik** vybere víc materiálů.
3. Karta **Porovnat** ukáže materiály vedle sebe: označení podle norem, vlastnosti, Re / Rm podle normy každé ekvivalentní jakosti.

### Na co pozor

- Hodnoty jsou typické pro první návrh. Ekvivalentní jakosti jsou přibližné: ověřte je v normě
  (poznámka dole v okně; celá poznámka v bublině).
- Re a Rm závisí na tloušťce polotovaru. Pro posudek použijte hodnotu pro vaši tloušťku.
- Únavové a teplotní vlastnosti nemá každá jakost. Chybějící doplňte v dialogu materiálu: pravé tlačítko na materiálu ve stromu > **Upravit...**.
