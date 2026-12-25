# Zpracování výsledků

Co lze udělat s výsledkem vyřešené analýzy:

| Úloha | Heslo | Potřebuje |
|---|---|---|
| Zatěžovací stavy společně, se součiniteli nebo podle EN 1990 | [combinations](#combinations) | `static`, `shell_static` |
| Který stav kde rozhoduje | [envelope](#envelope) | statický výsledek |
| Hodnoty podél přímky, membránové a ohybové napětí stěny | [path_results](#path_results) | síť tet10 |
| Síla a moment v řezu | [section_force](#section_force) | `static`, tet10 |
| Je síť dost jemná a kde není | [error_estimate](#error_estimate) | `static`, tet10 |
| Detail s jemnější sítí | [submodel_boundary](#submodel_boundary) | statický výsledek celku |
| Přetvoření ve vrubu nad mezí kluzu | [plasticity_assessment](#plasticity_assessment) | statický výsledek |
| Rezonance a notching sinusové zkoušky | [sine_assessment](#sine_assessment) | `harmonic` se sondami |
| Pruty ocelového rámu podle EN 1993-1-1 | [steel_check](#steel_check) | `frame_static` |

Kromě `combinations` a `submodel_boundary` (podpora) jsou názvy příkazy relace. Kód: `feab/post/`,
`feab/app/combine.py`, `feab/app/evaluate.py`, `feab_plugins/submodel.py`. Posouzení trhliny `crack_assessment` je v modulu
[feab-fracture](../../../modules/feab-fracture/docs/assessment_cs.md).

## combinations

### Účel
Kombinace zatěžovacích stavů lineární statické analýzy (`static`, `shell_static`): vlastní se součinitelem pro každý stav,
nebo podle EN 1990 z kategorie zatížení každého stavu.

### Metoda
| Příkaz | Použití |
|---|---|
| `add_combination` | vlastní kombinace: název, {stav: součinitel}, `kind` |
| `set_case_category` | zatížení stavu: stálé, proměnné nebo mimořádné; `psi_class`; vylučovací skupina `exclusive` |
| `en1990_combinations` | vytvoří kombinace zvolených sad `sets` |
| `remove_combination` | odstraní jednu, bez názvu všechny |

Superpozice se součiniteli w_c:
```
U = sum w_c U_c,   S = sum w_c S_c,   dT = sum w_c dT_c
```
Reakce se sečtou stejně; von Mises se počítá z kombinovaného tenzoru S. Kombinace jsou ve výsledku za stavy, takže je
převezme každý nástroj (pole, přehled, hot-spoty, protokol, únava).

Zatížení podle EN 1990: stálé G, proměnné Q, mimořádné A_d. Proměnné stavy jedné skupiny `exclusive` nikdy nepůsobí
současně. Pro každé hlavní proměnné zatížení Q_1 vznikne jedna kombinace; Q_i jsou ostatní.

| Sada | Výraz | Kombinace |
|---|---|---|
| `uls` | 6.10 (výchozí) | gamma_G G + gamma_Q Q_1 + gamma_Q psi0,i Q_i |
| `uls`, `expression` 6.10ab | 6.10a | gamma_G G + gamma_Q psi0 sum Q |
| | 6.10b | xi gamma_G,sup G + gamma_Q Q_1 + gamma_Q psi0 Q_i |
| `accidental` | 6.11b | G + A_d + psi1,1 (nebo psi2,1) Q_1 + psi2,i Q_i |
| `characteristic` | 6.14b | G + Q_1 + psi0 Q_i |
| `frequent` | 6.15b | G + psi1 Q_1 + psi2 Q_i |
| `quasi_permanent` | 6.16b | G + psi2 sum Q |

- `sets` bere ve výchozím stavu všechny kromě `accidental`.
- MSÚ: všechna G s gamma_G,sup = 1.35, nebo všechna s gamma_G,inf = 1.0; také samotné G. Další výchozí hodnoty: gamma_Q 1.5,
  xi 0.85.
- `psi_class` = A až H, snow, snow_high, wind, temperature (tabulka A1.1), nebo tři čísla psi0, psi1, psi2.
- `accidental_psi` volí pro Q_1 psi1 (výchozí) nebo psi2.

### Proč tato volba
- Výsledky lineární analýzy se sčítají přesně; řešení kombinace by dalo stejné pole.
- Každé proměnné zatížení se bere jako nepříznivé. Kombinace bez něj existují také: každé proměnné zatížení je jednou
  hlavní a vytvoří se i samotné G.
- Příznivé části stálého zatížení (gamma_G,inf na některá G, gamma_G,sup na jiná) se nevytvářejí. Rozdělte takový stav na
  dva, nebo kombinaci přidejte sami.

### Vnitřní postup
- Kombinace jsou uložené v `Analysis.combinations`. Vytvořené nesou svůj druh (ULS, ULS accidental, SLS characteristic,
  SLS frequent, SLS quasi-permanent); `replace` odstraní jen je.
- Nulové součinitele se vynechají; stejné kombinace se vytvoří jednou; více než 2000 se odmítne.
- Síly šroubů a zpráva o svěrné síle se nekombinují: zůstávají pro jednotlivé stavy.
- `shell_static` (vlastní řešič): nejdřív se složí posuvy. Napětí obou povrchů, porušení vrstev, síly v prutech a momentové
  reakce proto patří součtu zatížení.

### Kontroly
Odmítnuto (`DiscretizationError`, `CommandError`, `CombinationError`):
- jiný typ analýzy, nebo `shell_static` se `solver` = calculix;
- neznámý stav, žádný součinitel, název stavu nebo jiné kombinace;
- třída psi, která není v tabulce ani to nejsou tři čísla v 0 ... 1.

### Ověření
- `tests/test_combinations.py`: U, S, von Mises a reakce jsou superpozice; součinitele všech výrazů, 6.10a a 6.10b,
  mimořádná kombinace, vylučovací skupiny; příkazy v relaci.
- `tests/test_shell_own.py`: vrstvená deska se žebrem, kombinace se rovná stavu s násobenými zatíženími (napětí 1e-8,
  rezerva první vrstvy 1e-6).

### Zdroje
1. ČSN EN 1990:2004 + A1 Eurokód - Zásady navrhování konstrukcí, 6.4.3, 6.5.3, tabulka A1.1, A1.2(B). (neověřeno)

## envelope

### Účel
Největší (nebo nejmenší) hodnota uzlového pole přes stavy nebo kombinace a který stav kde rozhoduje.

### Metoda
V každém uzlu e = max_c v_c (nebo min); rozhodující stav = argmax. `over` = combinations, cases nebo all; `kind` vezme jen
kombinace jednoho druhu.

### Proč tato volba
Posouzení čte obálku jednoho pole: von Mises, složka, |U|. Obálka všech složek tenzoru by míchala stavy a není stavem
napjatosti.

### Vnitřní postup
Vrací extrém, jeho uzel a bod, rozhodující stav a stavy, které rozhodují v nejvíce uzlech (`top`, výchozí 5).

### Kontroly
Výsledek není statický, neznámé pole, žádný stav k obálce: `CommandError`.

### Ověření
`tests/test_combinations.py`, `test_session_generates_combinations_and_the_envelope_names_the_governing_case`.

### Zdroje
1. ČSN EN 1990:2004, 6.4.3 (návrhová hodnota z rozhodující kombinace). (neověřeno)

## path_results

### Účel
Uzlová pole na přímce skrz model (přes stěnu, přes nosný průřez). Statický výsledek napětí se také linearizuje: membránové,
ohybové a špičkové napětí linie klasifikace napětí (tlakové nádoby: ASME VIII-2 příloha 5-A, EN 13445-3 příloha C).

### Metoda
n rovnoměrně rozložených bodů z A do B (`points`, výchozí 41). Každý se najde ve svém prvku tet10; uzlová pole
interpolují tvarové funkce. Linearizace každé složky tenzoru sigma(s), s v [0, t]:
```
sigma_m    = 1/t int sigma ds
sigma_b    = 6/t^2 int sigma (t/2 - s) ds        v s = 0; - sigma_b v s = t
sigma_p(s) = sigma(s) - sigma_m - sigma_b (1 - 2 s/t)
```
Integrály používají složené Simpsonovo pravidlo (přesné pro kvadratické napětí). Ekvivalentní napětí (von Mises a Tresca)
na obou koncích: membránové, membránové + ohybové, celkové, špičkové.

### Proč tato volba
- Normy linearizují složky a berou ekvivalent linearizovaného tenzoru. Linearizované ekvivalentní napětí nepatří žádnému
  tenzoru.
- Uzlová napětí jsou průměrovaná rekonstrukce FEAB. Přímka přes málo prvků dá hrubý průběh: použijte 3 a více prvků přes
  tloušťku.

### Vnitřní postup
- Ohyb se počítá pro všech šest složek. Některá vydání norem vynechávají smyk přes tloušťku: když na tom záleží, čtěte
  hodnoty složek.
- Pořadí složek napětí: xx, yy, zz, xy, xz, yz (i v názvech polí Sxz a Syz).

### Kontroly
`CommandError`:
- bod dál mimo síť než `tolerance` (výchozí 5 % velikosti prvku); zpráva bod uvede;
- začátek rovný konci, nebo méně než 3 body.

### Ověření
`tests/test_path.py`:
- lineární pole nemá špičku, kvadratické má přesný průměr a špičku;
- tlustostěnná trubka proti Lamému: obvodová membrána p a / (b - a) do 0.5 %, ohyb do 2 %;
- pořadí smykových polí; přímka mimo síť se odmítne.

### Zdroje
1. ASME Boiler and Pressure Vessel Code, Section VIII Division 2, Annex 5-A (Linearization of stress results). (neověřeno)
2. EN 13445-3:2021, příloha C (kategorizace napětí). (neověřeno)

## section_force

### Účel
Síla a moment v řezu modelu: rovina, nebo rozhraní dílů. Použití: vnitřní síly hřídele, oka nebo šroubované příruby, tok
zatížení konstrukcí, kontrola řezu submodelu.

### Metoda
- Kladná strana E+ = prvky s těžištěm na straně normály roviny (v dílech `parts`, když jsou zadané). Bez roviny: prvky dílů
  `parts`.
- Uzly řezu = uzly, které E+ sdílí se zbytkem.
- f+ = vnitřní uzlové síly samotného E+ v uzlech řezu, včetně teplotního přetvoření.

Síla záporné strany na kladnou:
```
T = sum f+
M = sum (x - p) x f+
N = - T . n        (tah kladný),   krut M . n
```
Výsledek má také posouvající sílu a ohybový moment.

### Proč tato volba
- Uzlové síly prvků drží E+ v přesné rovnováze pro libovolnou síť. Rovina mezi stěnami prvků dá zubatý řez, stále přesný.
- Integrál uzlových napětí by nesl chybu rekonstrukce napětí.

### Vnitřní postup
- **Plošné pružiny, tuhé plochy a šrouby MKP, které řez kříží, se nepočítají**: nejsou to síly prvků.
- Zatížení nebo podpora v uzlech řezu se rozdělí mezi strany tak, jak je rozdělí síly prvků.

### Kontroly
Řez bez prvku na jedné straně nebo bez společného uzlu: `CommandError`.

### Ověření
`tests/test_section.py`:
- řez konzolou dá posouvající sílu P a moment P (L - z) do 1e-9;
- rozhraní dvou dílů se rovná rovinnému řezu;
- ohřátá tyč mezi posuvnými podporami nese - E alpha dT A do 1e-9, i s teplotně závislou tuhostí.

### Zdroje
1. K. J. Bathe: Finite Element Procedures, 2. vydání, 2014 (uzlové síly prvků). (neověřeno)

## error_estimate

### Účel
Odhad chyby diskretizace lineárního statického výsledku v energetické normě, pro celý model a po prvcích. Ukazuje, kde
zjemnit, a dává číslo do protokolu vedle GCI z [konvergence sítě](kernel.md#mesh_convergence).

### Metoda
Zienkiewicz-Zhu, integrace čtyřbodovým pravidlem:
```
||e||_e^2 = int (sigma* - sigma_h)^T C^-1 (sigma* - sigma_h) dV
||u||_e^2 = int sigma_h^T C^-1 sigma_h dV
eta   = sqrt(sum ||e||^2 / (sum ||u||^2 + sum ||e||^2))
eta_e = ||e||_e / sqrt(celkem / m)
```
- sigma_h = C (B u - alpha dT) ve 4 Gaussových bodech;
- sigma* = rekonstruovaná uzlová napětí interpolovaná tvarovými funkcemi;
- eta = relativní chyba modelu, eta_e = indikátor prvku (1 = rovnoměrný podíl z m prvků).

### Proč tato volba
- Extrapolace a průměr v uzlech jsou rekonstrukce původního odhadu ZZ. Superkonvergentní rekonstrukce (SPR) by byla
  ostřejší, ale potřebuje okolí každého uzlu.
- Řešení MKP minimalizuje energetickou normu. Singularita se ukáže jako velké eta_e, které zjemněním neklesá.

### Vnitřní postup
- Prvky po blocích 20000, bez matice.
- Výstup: eta pro každý stav, prvky s největším eta_e (`top`, výchozí 10: těžiště, díl), počet prvků nad 2.

### Kontroly
Analýza není `static`, neznámý stav: `CommandError`.

### Ověření
`tests/test_error_estimate.py`:
- napětí v Gaussových bodech se rovnají rekonstrukci jádra;
- rovnoměrný tah má eta < 1e-9;
- eta konzoly klesá s každým ze tří zjemnění; příkaz určí vetknutý konec jako první.

### Zdroje
1. O. C. Zienkiewicz, J. Z. Zhu: A simple error estimator and adaptive procedure for practical engineering analysis.
   Int. J. Numer. Methods Eng. 24 (1987) 337-357. (neověřeno)

## submodel_boundary

### Účel
Podrobný model oblasti (zaoblení, pata svaru, díra). Jeho řezné plochy řídí posuvy hrubého globálního modelu.

### Metoda
1. Vytvořte pro detail pojmenovanou síť: jemnější síť, síť některých dílů (`MeshSettings.parts`), nebo síť vlastní
   geometrie (`MeshSettings.geometry`).
2. Přidejte na této síti statickou analýzu a na její řezné plochy podporu `submodel_boundary`. `source` = globální analýza,
   `case` = její jeden stav nebo kombinace (prázdné = jediný).
3. Zatížení uvnitř submodelu (tlak, tíhu, teplotu) zadejte v jeho vlastním stavu.
4. Porovnejte reakci řezu se [section_force](#section_force) globálního modelu.

Relace přenese globální posuvy do uzlů submodelu tvarovými funkcemi tet10 globální sítě
([vazby: mesh_transfer](links.md#mesh_transfer)). Každý uzel řezných ploch dostane vlastní hodnotu.

**Řez musí ležet daleko od detailu** (St. Venant).

### Proč tato volba
- Řezné plochy řízené posuvy jsou klasické submodelování (interpolace řezné hranice). Řezné plochy řízené silami potřebují
  navíc podporu proti tuhému pohybu.
- FEAB má jednu sadu předepsaných hodnot pro všechny stavy. Jeden stav na analýzu ponechá řešič beze změny.

### Vnitřní postup
`parts`: síťovač zasíťuje všechny díly a ponechá prvky zadaných; bývalá rozhraní se stanou vnějšími plochami.

### Kontroly
- Zdroj, který není statický výsledek, neznámý stav, výsledky, které nesedí na uzly: `DiscretizationError`.
- Přenos odmítne zdroj se šrouby MKP nebo otevřenými kontakty na jiné síti a uzel dál než 0.5 velikosti prvku od globální
  sítě.

### Ověření
`tests/test_submodel.py`:
- na stejných uzlech se U a S rovnají globálnímu řešení, reakce řezu se rovná síle v řezu globálního modelu;
- jemnější submodel změní napětí v kořeni a zachová sílu v řezu;
- síť jen některých dílů (pomalý, Gmsh).

### Zdroje
1. A. K. Cormier, B. R. Smallwood, G. B. Sinclair, G. Meda: Aggressive submodelling of stress concentrations.
   Int. J. Numer. Methods Eng. 46 (1999) 889-909. (neověřeno)

## plasticity_assessment

### Účel
Lokální pružně-plastické napětí a přetvoření ve špičkách napětí lineárního výsledku nad mezí kluzu (vruby, zaoblení).
Rychlá kontrola před [nonlinear_static](analyses_nonlinear.md#nonlinear_static) a přetvoření pro mezní přetvoření.

### Metoda
Křivka materiálu, eps_p po částech lineární:
```
eps(s) = s / E + eps_p(s)
```
- bilineární z `Re` a `plastic_Et`, H = E Et / (E - Et);
- nebo tabulka `plastic_curve`, poslední sklon pokračuje. Nahrazuje `Re`: mez kluzu je její první napětí, stejně jako v
  `nonlinear_static`.

Lokální napětí s z pružného napětí von Mises e:
```
Neuber:  s eps(s) = e^2 / E
Glinka:  s^2 / (2E) + int s d eps_p = e^2 / (2E)
```
Na ideálně plastické prodlevě je s = napětí prodlevy a přetvoření dá pravidlo.

Parametry:
- `n` (5): počet špiček na stav, nejméně `radius` od sebe (výchozí 5 % velikosti modelu);
- `strain_limit`: dovolené celkové přetvoření, porovnané s přetvořením podle Neubera;
- `plastic_zone_limit` (5 %): větší podíl uzlů dílu nad mezí kluzu dá varování.

### Proč tato volba
- Pro lokální plastickou zónu obě pravidla přetvoření ohraničují: Neuber shora, Glinka zdola.
- Jednoosá křivka s ekvivalentním napětím je nejjednodušší víceosé použití (Hoffmann-Seeger bez poměru napětí).
- `nonlinear_static` používá stejná data materiálu, takže se obě dají porovnat.

### Vnitřní postup
- Rovnice se řeší půlením intervalu (s <= e).
- Uzel rozhraní se posuzuje jednou pro každý díl, s napětím a materiálem dílu.
- Teplotně závislé materiály: E, Re a Rm při teplotě uzlu.
- Lokální napětí nad Rm se označí.

### Kontroly
- **Varování o plastické zóně znamená, že pravidla neplatí**: použijte `nonlinear_static`.
- Materiál bez Re a `plastic_curve`, křivka, která neroste, Et >= E: hlášeno u uzlu.
- Výsledek není statický: `CommandError`.

### Ověření
`tests/test_plasticity_assessment.py`: bilineární uzavřené tvary obou pravidel do 1e-9; přetvoření ideálně plastického
materiálu. Tabulka se rovná bilineární křivce a nahrazuje Re; příkaz běží na konzole za mezí kluzu.

### Zdroje
1. H. Neuber: Theory of stress concentration for shear-strained prismatical bodies with arbitrary nonlinear stress-strain
   law. J. Appl. Mech. 28 (1961) 544-550. (neověřeno)
2. K. Molski, G. Glinka: A method of elastic-plastic stress and strain calculation at a notch root. Mater. Sci. Eng. 50
   (1981) 93-100. (neověřeno)

## sine_assessment

### Účel
Sinusové vibrace kosmického prostředku nebo jednotky v sondě (místo uchycení jednotky, rozhraní):
- hledání rezonancí při nízké úrovni buzení;
- odezva proti kvalifikační úrovni jednotky nebo dovolené hodnotě;
- primární notching: vstup, který udrží odezvu na této mezi.

### Metoda
Odezva je veličina sondy harmonické analýzy se sinusovým buzením základny (`input_g`): `key` = acc_g (výchozí), u_mm,
von_mises_MPa nebo S_MPa. `component` vezme jednu složku; prázdné = velikost výslednice sqrt(sum |a_c|^2).
```
H(f)            = |odezva(f)| / vstup(f)
Q               = f0 / (f2 - f1)
rezerva         = 20 log10(mez / odezva)  dB
součinitel      = min(1, mez / odezva)
snížený vstup   = vstup x součinitel
```
- Rezonance f0 = lokální maxima H nad `min_amplification` (výchozí 1.5).
- f1, f2 = body polovičního výkonu H = H(f0) / sqrt 2 na obou stranách, lineárně mezi body frekvence.
- `limit` = číslo, nebo tabulka přes frekvenci, interpolovaná log-log.
- Odezva je lineární ve vstupu, takže odezva po notchingu je min(odezva, mez).
- Výsledek uvádí pásma zářezů s hloubkou a snížený vstup.

### Proč tato volba
- Průběhy sond obsahují komplexní odezvu na každé frekvenci: není potřeba nový výpočet.
- Primární notching podle meze odezvy je obvyklá praxe sinusových zkoušek (ECSS-E-HB-32-26). Snížený profil lze porovnat
  s profilem zkušebny nebo komerčního řešiče.
- Velikost výslednice je horní mez každého směru; složka dává hodnotu v ose zkoušky.

### Vnitřní postup
- Modul `feab/post/sine.py`. Jeden stav na volání, ve výchozím stavu první.
- Bez `input_g` (buzení silou) je H samotná odezva.
- Maximum na konci frekvenčního rozsahu se označí (`at_range_end`): rezonance není rozlišená.
- Maximum, které na obou stranách neklesne na poloviční výkon, nemá Q.

### Kontroly
Výsledek, který není harmonický se sondami; neznámá sonda, veličina, složka nebo stav; záporná mez: `CommandError`.

### Ověření
`tests/test_sine.py`:

| Případ | Veličina | Mez |
|---|---|---|
| uzavřený tvar soustavy s jedním stupněm volnosti | frekvence maxima | 1e-3 |
| | zesílení 1 / (2 zeta) | 2e-3 |
| | Q = 1 / (2 zeta) | 2 % |
| konzola, sinusové buzení základny 0.5 g | první ohybová rezonance | 2e-3 |
| | Q = 1 / (2 zeta) | 5 % |

- Notching: odezva po notchingu <= mez, hloubka = 20 log10(mez / maximum), vstup mimo pásmo beze změny.
- Konzola s mezí 1/4 maxima: rezerva -12.04 dB, jedno pásmo kolem rezonance, součinitel 0.25, snížený vstup 0.125 g
  v maximu. Tabulka meze napětí nedá žádný zářez.

### Zdroje
1. ECSS-E-HB-32-26A: Spacecraft mechanical loads analysis handbook. ESA-ESTEC, 2013 (sinusová zkouška, notching). (neověřeno)
2. NASA-HDBK-7004C: Force limited vibration testing. NASA, 2012. (neověřeno)
3. W. T. Thomson, M. D. Dahleh: Theory of Vibration with Applications. Prentice Hall, 1998 (šířka pásma polovičního výkonu).

## steel_check

### Účel
Posouzení prutů ocelového rámu ve tvaru EN 1993-1-1 z vyřešené analýzy [frame_static](analyses_frames.md#frame_static).
Pro každý prut a zatěžovací stav: třída průřezu, únosnost průřezu, vzpěr, klopení a jejich interakce.

### Metoda
Parametry:
- `buckling` = {prut: {ky, kz, k_LT}}: součinitele vzpěrné délky k, výchozí 1;
- `restrained`: pruty s průběžným bočním podepřením (bez klopení);
- `gamma_M0`, `gamma_M1`: dílčí součinitele, výchozí 1.0.

Návrhové hodnoty prutu a stavu:
- N_Ed = největší tlak a největší tah po délce prutu;
- M_y,Ed, M_z,Ed = největší |M|; V_y,Ed, V_z,Ed = největší |V| každého směru;
- psi = menší koncový moment ku většímu, se znaménkem; žádné, když největší moment leží v poli.

Třída průřezu (tabulka 5.2), eps = sqrt(235 / fy):

| Průřez | Meze třídy 1 / 2 / 3 |
|---|---|
| I, přečnívající pásnice | 9 / 10 / 14 eps |
| I, stojina v ohybu | 72 / 83 / 124 eps |
| I, stojina v tlaku | 33 / 38 / 42 eps |
| stěny RHS | c = b - 3 t |
| CHS, d / t | 50 / 70 / 90 eps^2 |
| ostatní tvary | předpokládá se třída 3 |

Třída 4: účinný průřez I a RHS (EN 1993-1-5, 4.4); ostatní tvary nevyhoví. Průřez I v ohybu k slabší ose: přečnívající
část s největším tlakem na volném okraji, k = 0.57 - 0.21 psi + 0.07 psi^2.

Průřez (6.2):
```
N_Rk    = A fy
M_Rk    = W_pl fy (třída 1, 2),   W_el fy (třída 3)
V_pl,Rd = A_v fy / (sqrt 3 gamma_M0)
N / N_Rd + M_y / M_y,Rd + M_z / M_z,Rd <= 1        (6.2.1(7))
V / V_pl,Rd <= 1                                   s A_v každého směru
```
- Součet se posuzuje pro tlak i pro tah (N_Rd = A fy / gamma_M0).
- Nad V_pl,Rd / 2 se momentová únosnost násobí 1 - (2 V / V_pl,Rd - 1)^2 (6.2.8). Bere se pro celý průřez: na bezpečné
  straně.

Vzpěr (6.3.1): chi křivky podle tabulky 6.2, L_cr = k L.

Klopení průřezů I (6.3.2.2), křivka podle tabulky 6.4:
```
M_cr = C1 pi^2 E I_z / (k L)^2 sqrt(I_w / I_z + (k L)^2 G I_t / (pi^2 E I_z))
C1   = 1.88 - 1.40 psi + 0.52 psi^2 <= 2.70        1.0 s největším momentem v poli
```
Uzavřené a plné průřezy a podepřené pruty mají chi_LT = 1.

Interakce (6.3.3, příloha B): rovnice 6.61 a 6.62 s
```
C_m = 0.6 + 0.4 psi >= 0.4                         1.0 s největším momentem v poli
```
k podle tabulky B.1 (pruty nenáchylné ke zkroucení) nebo B.2.

### Proč tato volba
- Výsledek rámu a průřezy (Wpl, Wel, Iw, It, rozměry) mají všechna data: není potřeba další model.
- 6.2.1(7) je konzervativní lineární součet. Plastická interakce 6.2.9 by pro třídu 1 a 2 dala více.
- C1 z koncových momentů a C_m = 1 pro momenty v poli jsou obvyklá zjednodušení, pro zatížení v poli na bezpečné straně.

### Vnitřní postup
Modul `feab/post/steel_check.py`; chi je z kalkulačky vzpěru. fy = Re materiálu průřezu, G = E / (2 (1 + nu)).

Nezahrnuto:
- zakřivené pruty (místo posouzení poznámka); třída 4 jiných tvarů než I a RHS;
- oslabený průřez u děr v tahu; snížení fy tlustých částí (t > 40 mm);
- kroucení; místní zavedení zatížení; boulení štíhlých stojin ve smyku;
- klopení jednoose symetrických průřezů (z_j).

### Kontroly
Materiál bez Re, nebo výsledek, který není rámový: `CommandError`.

### Ověření
`tests/test_steel_check.py`:

| Případ | Výsledek | Mez |
|---|---|---|
| IPE 200, L = 3 m, 100 kN | třída 1, křivky a / b; chi_z z kalkulačky vzpěru | 1e-9 |
| | 6.62 = N / N_b,Rd | 1e-6 |
| IPE 200, L = 4 m, koncové momenty 20 kNm | psi = 1, M_cr ručně | 1e-6 |
| | chi_LT křivky a | 1e-9 |
| účinný průřez třídy 4 (EN 1993-1-5) ručně | A_eff, N_Rk, M_Rk | 1e-9 |
| táhlo | využití tahem | 1e-6 |

- Podepřený nosník má chi_LT = 1 a menší 6.61.
- IPE 200 je třída 1. Štíhlý svařovaný I je třída 4 (stojina) a posuzuje se s účinným průřezem. CHS 100 x 1.6 je v S235
  třída 2; v S355 je třída 4 a nevyhoví.
- Tah 0.8 s ohybem 0.5 dá 1.3. V_z se porovná s A_v,z, V_y s A_v,y. Při V = 0.75 V_pl,Rd klesne momentová únosnost na 3/4.
- Štíhlá pásnice v ohybu k slabší ose: k ručně.

### Zdroje
1. EN 1993-1-1:2005 Eurokód 3: Navrhování ocelových konstrukcí - Obecná pravidla a pravidla pro pozemní stavby (tabulky
   5.2, 6.1, 6.2, 6.4, 6.3.1, 6.3.2.2, 6.3.3, příloha B). (neověřeno proti textu: součinitele přílohy B z literatury)
2. ECCS: Rules for Member Stability in EN 1993-1-1, Background documentation and design guidelines. ECCS No. 119, 2006.
   (neověřeno)
3. Přibližný vztah C1 = 1.88 - 1.40 psi + 0.52 psi^2: např. SN003 (Access Steel), NCCI: Elastic critical moment for LTB.
   (neověřeno)
