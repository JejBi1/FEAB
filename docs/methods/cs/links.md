# Vazby mezi analýzami

Analýza může převzít výsledky jiné analýzy. Vazbou je pole `source` zatížení nebo podpory, nebo role, kterou nastaví
příkaz `link_analysis(analysis, role, source)`. Prázdné `source` roli zruší.

| Vazba | Z analýzy | Do analýzy | Co se předává | Zdroj na jiné síti |
|---|---|---|---|---|
| zatížení `temperature_field` | `heat`, `transient_heat` | strukturální analýzy se zatěžovacími stavy | uzlové teploty stavu v daném čase | interpoluje se |
| podpora `submodel_boundary` ([výsledky](results.md#submodel_boundary)) | `static` | submodel | posuvy stavu na plochách řezu | interpoluje se |
| role `basis` | `modal`, `shell_modal` | `harmonic`, `random_vibration`, `response_spectrum` (povinná) | vlastní tvary | odmítnuto |
| role `basis` | `modal` | `model_check` (nepovinná) | efektivní hmoty, nejvyšší frekvence | odmítnuto |
| role `base_state` | `static` | `buckling` (povinná), `modal` (nepovinná) | posuvy a změna teploty stavu | interpoluje se, ne se šrouby, svary nebo otevřeným kontaktem |
| role `base_state` | `static` | `harmonic`, `random_vibration`, `response_spectrum` (nepovinná) | statický stav šroubů MKP | odmítnuto |
| role `imperfection` | `buckling`, `modal` | `nonlinear_static` (nepovinná) | tvar jednoho vlastního tvaru | odmítnuto |
| role `source` | `static`, `random_vibration` | `fatigue` (modul feab-fatigue) | uzlová napětí, spektrální momenty | odmítnuto |

Pro každou vazbu platí:
- Relace řeší zdroje jako první.
- Změna zdroje udělá navázanou analýzu neaktuální.
- Kruh vazeb se ihned odmítne.
- Typ zdroje kontroluje `link_analysis` a znovu výpočet, protože soubor projektu může obsahovat jakoukoli vazbu.
- Jak pole přejde na jinou síť: [mesh_transfer](#mesh_transfer).

## temperature_field

### Účel
Zatěžovací stav strukturální analýzy převezme uzlové teploty tepelné analýzy a dostane teplotní přetvoření alpha (T - T_ref).

### Metoda
V každém uzlu

```
dT = T_zdroj(stav, čas) - T_ref
```

Teplotní síly a napětí následují [jádro: thermal_strain](kernel.md#thermal_strain).

| Pole | Význam |
|---|---|
| `source` | tepelná analýza |
| `case` | její zatěžovací stav; prázdné = jediný |
| `time` | čas nestacionárního zdroje; prázdné = konec; mezi dvěma výstupními snímky lineárně |
| `T_ref` | teplota bez teplotního přetvoření, výchozí 20 °C |
| `curve` | změna působí jako a(t) dT |
| `follow_source_time` | teplota zdroje v každém čase konstrukce; po konci zdroje platí jeho poslední snímek |

Poslední dvě pole jsou pro `transient` a `explicit_dynamics` ([paměť a cena](analyses_dynamics.md#transient)).
`follow_source_time` vylučuje `curve` a `time`.

### Proč tato volba
Vazba, ne zkopírované pole, udrží obě analýzy v souladu. Na stejné síti přecházejí uzlové hodnoty přímo.

### Vnitřní postup
Diskrétní model strukturální analýzy nese uzlové dT, s `follow_source_time` všechny snímky zdroje.
Výpočetní proces proto tepelné výsledky nepotřebuje.

### Kontroly
- Každý materiál potřebuje alpha.
- `time` u ustáleného zdroje se nepoužije: má jediný snímek.
- Odmítnuto: neznámý stav, chybějící výsledky, čas mimo spočtený rozsah, `follow_source_time` s ustáleným zdrojem.
- `topology` a `arc_length` odmítnou změnu teploty. `nonlinear_dynamic` odmítne změnu teploty proměnnou v čase.

### Ověření

| Případ | Odchylka nebo výsledek |
|---|---|
| navázané dT proti T - 20 | shodné bit po bitu |
| rovnoměrných 120 °C: nerovnováha | pod 1e-9 |
| rovnoměrných 120 °C: u = alpha 100 x | 1e-12 |
| rovnoměrných 120 °C: napětí | pod 1e-6 MPa |
| T-spoj s otevřenými kořeny svarů, teplo na nerozdělené síti: rovnoměrných 120 °C proti `uniform_temperature` | 1e-9 |

- První čtyři řádky, teplota v daném čase, neaktuální stav a kruh vazeb: `tests/test_heat.py`.
- Kořeny svarů, také se všemi snímky `follow_source_time`: `tests/test_thermal_curves.py`. Přidaný uzel otevřeného kořene
  dostane teplotu svého původního uzlu.
- Celý řetězec s programem Gmsh a výpočetním procesem: `tests/test_session.py` (slow).

### Zdroje
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004 (postupná termomechanická analýza).

## basis

### Účel
Odezvová analýza (`harmonic`, `random_vibration`, `response_spectrum`) převezme vlastní tvary analýzy `modal` nebo
`shell_modal` jako svou bázi ([skořepiny: shell_response](shells.md#shell_response)).

### Metoda
Odezvová analýza vezme pružné tvary báze (phi, lambda, Gamma) do svého diskrétního modelu.
Tuhé tvary volného tělesa se vynechají. Statická korekce používá jeden rozklad K s podporami báze.

### Proč tato volba
Jedna modální analýza slouží více odezvovým analýzám.

### Vnitřní postup
Info výsledku zaznamená počet tvarů, nejvyšší frekvenci f_max a efektivní hmoty báze.
Kód: `feab/analyses/_response.py`.

### Kontroly
- Báze nesmí mít posuv ve stupních volnosti, které odezvová analýza drží (stejné podpory).
- Varování, když má báze pod 90 % hmoty v buzeném směru.

### Ověření
- `tests/test_response.py`: chybějící vazba („needs a link basis“), neznámá role („no input“), vazba v grafu projektu.
- `tests/test_session.py`: zdroj `static` a `twod_modal` je odmítnut.

### Zdroje
1. R. E. Cornwell, R. R. Craig, C. P. Johnson: On the application of the mode-acceleration method to structural engineering problems. Earthquake Engineering and Structural Dynamics 11 (5), 679-688, 1983.

## supports_inheritance

### Účel
Navázaná analýza bez vlastních podpor použije podpory svého zdroje, takže se zadávají jednou.

### Metoda
- `harmonic`, `random_vibration` a `response_spectrum` převezmou podpory své `basis`.
- `modal` a `buckling` převezmou podpory svého `base_state`.
- S podporami přejdou i spojení zdroje (šrouby ...), když analýza nemá vlastní.

### Proč tato volba
Vlastní tvary platí jen s podporami, se kterými byly spočteny. Kopie, kterou udělá relace, odstraní jeden zdroj chyb ve vstupu.

### Vnitřní postup
- Převzaté podpory slouží jen pro diskretizaci. Do projektu se nezapisují.
- Analýza s vlastními podporami použije své. Odezvová analýza pak kontroluje, že jsou stejné jako u báze.
- Buzení základnou pohybuje všemi vázanými stupni volnosti společně (tuhý stůl).

### Kontroly
Jiné podpory než u báze: chyba „the modal basis has other supports than this analysis“.

### Ověření
Odezvové analýzy v `tests/test_response.py` vlastní podpory nemají; `base_state` pokrývá `tests/test_buckling.py`.

### Zdroje
1. R. W. Clough, J. Penzien: Dynamics of Structures, 2. vydání. McGraw-Hill, 1993 (buzení podporami, relativní pohyb). (neověřeno)

## base_state

### Účel
Analýza `buckling`, nebo analýza `modal` se zpevněním napětím, převezme napjatost jednoho zatěžovacího stavu analýzy
`static`. Odezvová analýza z ní bere statický stav šroubů MKP ([harmonic](analyses_dynamics.md#harmonic)).

### Metoda
Analýza převezme posuvy U zvoleného stavu a jeho změnu teploty dT se součiniteli roztažnosti, když ji stav má.
Spočte z nich geometrickou tuhost K_G ([buckling](analyses_nonlinear.md#buckling)).

- `base_case`: zatěžovací stav statické analýzy; prázdné (výchozí) = jediný stav kromě předpětí šroubů.
- `include_preload`: 1 (výchozí) k němu přidá stav předpětí šroubů MKP.

### Proč tato volba
- Jedna statická analýza slouží více analýzám stability a frekvencí.
- Předávají se posuvy, ne zprůměrovaná uzlová napětí: napětí v Gaussových bodech se pak spočte znovu přesně.

### Vnitřní postup
Statický výsledek uchová dT a jeho info alpha.

### Kontroly
- Statická analýza musí mít stejné materiály a stejné šrouby MKP.
- Více stavů bez `base_case`, nebo neznámý stav: chyba se seznamem stavů.

### Ověření
- `tests/test_buckling.py`: stav zvolený názvem, lambda lineární v referenčním zatížení (1e-9); převzaté podpory,
  chybějící vazba, změněný zdroj udělá modální analýzu neaktuální.
- `tests/test_prestress.py`: předpětí zvoleného stavu.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.23, klíčová slova *STEP (parametr PERTURBATION), *BUCKLE a *FREQUENCY (lineární perturbační krok kolem statického základního stavu).

## named_meshes

### Účel
Projekt může mít více sítí. Každá analýza uvádí síť, kterou používá:
- hrubá síť pro teplo a jemná síť pro napětí téhož dílu;
- studie konvergence sítě, při které výsledky analýz na ostatních sítích zůstanou;
- síť jen některých dílů nebo s vlastní geometrií pro submodel.

### Metoda
- `add_mesh(name, copy_from, **settings)`: nová síť se změněnými nastaveními sítě `copy_from` (výchozí `default`).
- `set_mesh(mesh, **settings)`: změna nastavení sítě.
- `set_analysis_mesh(analysis, mesh)`: síť analýzy; také nastavení `mesh` příkazu `add_analysis`.
- `list_meshes`: nastavení, stav, velikost a analýzy každé sítě.
- `remove_mesh(name)`.

První síť projektu je `default`; používá ji analýza, která neuvádí jinou.
Nastavení sítě `parts` a `geometry` omezí síť na některé díly nebo jí dají vlastní geometrii.

Změna sítě udělá neaktuálními jen analýzy na ní a analýzy, které berou jejich výsledky.

### Proč tato volba
Jeden seznam pojmenovaných nastavení je jednodušší než kopie projektu pro každou síť.

### Vnitřní postup
- Relace drží jednu vytvořenou síť pro každý název.
- Klíč sítě je SHA-256 geometrie, nastavení sítě a pravidel výběrů jejích zjemnění ploch.
- Soubor projektu obsahuje pojmenované sítě jen tehdy, když je projekt používá.

### Kontroly
- `add_mesh` odmítne použitý název, také `default`.
- `remove_mesh` odmítne výchozí síť a síť, kterou používá některá analýza.
- Analýza s neznámým názvem sítě: chyba při načtení souboru.

### Ověření
`tests/test_meshes.py`:
- projekt bez pojmenovaných sítí: soubor nemá jejich klíče a soubor bez nich se načte;
- příkazy: stavy, odmítnutí, graf projektu;
- změna výchozí sítě udělá obě analýzy na ní neaktuálními; obě analýzy na druhé síti zůstanou aktuální.

### Zdroje
1. Gmsh reference manual. https://gmsh.info/doc/texinfo/gmsh.html

## mesh_transfer

### Účel
Vazba mezi dvěma analýzami na různých sítích přenese uzlové pole zdrojové sítě do uzlů cílové sítě.

### Metoda
Každý uzel cílové sítě se najde v prvku zdrojové sítě. Hodnota v něm je interpolace 10 tvarovými funkcemi tet10:

```
v = sum N_j(r, s, t) v_j
```

Místní souřadnice (r, s, t) dají Newtonovy iterace na zobrazení x(r, s, t) = sum N_j x_j [1]. Začínají v lineárním
řešení rohového čtyřstěnu.
U prvku s přímými hranami je zobrazení lineární. Lineární nebo kvadratické pole v x se pak přenese přesně.

Které vazby se interpolují, říká tabulka na začátku. U `base_state` analýz `modal` a `buckling` jsou to U a dT:
cílová analýza spočte přetvoření, napětí a K_G znovu ve svých Gaussových bodech.

Odmítnuto, použijte síť zdroje:
- `basis`: interpolované vlastní tvary nejsou vlastními vektory cílového modelu, ortogonalita k hmotě a tuhosti se ztratí;
- `base_state` se šrouby MKP, svary nebo zkopírovanými uzly otevřeného kontaktu a `base_state` odezvové analýzy: stav
  patří k jednomu diskrétnímu modelu;
- `imperfection` a `source` analýzy `fatigue`: používají uzlové hodnoty zdroje.

### Proč tato volba
- Tvarové funkce zdroje dávají právě pole, které zdrojová analýza spočetla. Kopie z nejbližšího uzlu nebo vážený průměr
  podle vzdálenosti jsou méně přesné a nejsou přesné ani pro lineární pole.
- Interpolovaná uzlová napětí se pro základní stav nepoužijí: jsou zprůměrovaná a nejsou konzistentní s cílovými prvky.

### Vnitřní postup
- `feab/mesh/transfer.py`: strom KD na těžištích prvků dá 8 kandidátů, potom 32, 128 a 512 pro nenalezené uzly.
- Uzel je uvnitř, když jeho nejmenší barycentrická souřadnice je alespoň -1e-9.
- Uzel venku dostane hodnotu v nejbližším bodě nejbližšího kandidátního prvku (jeho rohového čtyřstěnu) [2].
- Zdroj na stejné síti projde beze změny, bit po bitu.
- `info.mesh_transfer` cílového výsledku obsahuje pro každý zdroj obě sítě, počty uzlů, `outside_nodes` a
  `max_outside_distance_mm`. S a von Mises přeneseného statického výsledku jsou jen pro informaci.

### Kontroly
- Varování: uzly mimo zdrojovou síť o více než 1e-9 velikosti sítě.
- Chyba: uzel dál než 0.5násobek velikosti nejbližšího prvku (sítě nepopisují stejnou geometrii).
- Chyba: odmítnutá vazba. Zpráva vazbu uvede a řekne, ať použijete stejnou síť (`set_analysis_mesh`).
- Chyba: tepelný nebo statický výsledek s více řádky, než má jeho síť uzlů.

### Ověření
`tests/test_meshes.py`:

| Případ | Odchylka | Mez |
|---|---|---|
| lineární a kvadratické pole, dvě strukturované sítě tet10, oba směry | 2.4e-16 | 1e-12 |
| tvarové funkce ve 200 bodech zakřiveného tet10 | | 1e-12 |
| vzdálenost bodů 2e-3 mm mimo síť | přesná | |
| teplo na hrubé, statika na jemné síti proti oběma na jemné (tyč ohřívaná na dvou plochách) | U 1.1e-14, S 1.9e-14 | |
| předepjatá modální analýza tyče v tahu, základní stav z jiné sítě (předpětí mění f o 2.1e-4) | f 6.5e-16 | |

Odmítnuté vazby mezi sítěmi: `basis`, zdroj `fatigue`.

### Zdroje
1. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7. vydání. Butterworth-Heinemann, 2013 (izoparametrické prvky). (kapitola neověřena)
2. C. Ericson: Real-Time Collision Detection. Morgan Kaufmann, 2005 (nejbližší bod trojúhelníku a čtyřstěnu). (neověřeno)
