# Analýzy: vzpěr a nelineární výpočty

Analýzu vyberte podle otázky:

| Otázka | Analýza | Řešič |
|---|---|---|
| Při jakém součiniteli zatížení ztratí pružný díl stabilitu? | [buckling](#buckling) | vlastní |
| Co unese pružná konstrukce za limitním bodem (proskok)? | [arc_length](#arc_length) | vlastní |
| Co způsobí plasticita, kontakt, předepjatý spoj, velké deformace, pryž nebo tečení při pomalém zatížení? | [nonlinear_static](#nonlinear_static) | CalculiX |
| Kolik nejvíc unese plastizující nebo nepřesný díl? | [nonlinear_static](#nonlinear_static) s `limit_load` | CalculiX |
| Co udělá tentýž model při pádu, rázu nebo krátkém impulsu? | [nonlinear_dynamic](#nonlinear_dynamic) | CalculiX |

Model, který zůstává lineární, patří do [static](analyses_statics.md#static), [transient](analyses_dynamics.md#transient)
nebo [explicit_dynamics](analyses_dynamics.md#explicit_dynamics): jsou rychlejší.

CalculiX je samostatný program ([řešiče: calculix](solvers.md#calculix)). Kde běží ostatní analýzy a co znamená výchozí
hodnota „povinné“: [analýzy: statika](analyses_statics.md).

## buckling

### Účel
Lineární vzpěr těles (tet10): součinitele kritického zatížení jednoho statického zatěžovacího stavu (referenční zatížení)
a tvary vybočení. Výpočet je lineární: bez imperfekcí, bez plasticity, mrtvá zatížení (tlak nesleduje deformaci).
Výsledek posuďte také podle normy, nebo použijte [nonlinear_static](#nonlinear_static) s imperfekcí.

### Metoda
```
(K + lambda K_G) phi = 0
K_G[3i + a, 3j + b] = delta_ab integrál G_i^T S G_j dV,   G_i = grad N_i
S = C (B u - alpha dT (1, 1, 1, 0, 0, 0))
```
- K_G je geometrická tuhost statického stavu (tuhost od počáteční napjatosti, [vazby: base_state](links.md#base_state)),
  integrovaná ve 4 Gaussových bodech K [2].
- S je napětí 3 x 3, spočtené v těchto bodech z posuvů stavu.
- K_G je kladná v tahu; tlačené těleso má zápornou K_G.
- Řešič hledá největší nu rovnice B phi = nu K phi s B = -K_G; lambda = 1/nu.
- Sturmův počet: počet záporných pivotů K + sigma K_G je počet součinitelů zatížení v (0, sigma).

| Nastavení | Výchozí | Význam |
|---|---|---|
| `modes` | 4 | počet součinitelů zatížení |
| `base_case` | "" | statický zatěžovací stav, který se násobí; prázdné = jediný stav |
| `include_preload` | 1 | s předepjatými šrouby: 1 = předpětí zůstává stálé, 0 = samotný zatěžovací stav |

Šrouby ([spojení: bolt](connections.md#bolt)) vstupují do obou matic:
```
K   = T^T K T s nosníky šroubů
K_G = T^T K_G,solid T + sum N_b K_G,b
```
N_b je osová síla šroubu b v daném stavu, K_G,b geometrická tuhost nosníku šroubu pro 1 N (`feab.analytic.frame.beam_kg`).
- `include_preload` 1: (K + K_G,preload + lambda K_G,load) phi = 0; lambda násobí zatížení, předpětí zůstane F_V.
- `base_case` = stav předpětí: lambda násobí předpětí.

### Proč tato volba
- Společný řešič vlastních čísel ([řešiče: arpack](solvers.md#arpack)) dokáže, že sada nejnižších součinitelů je úplná.
  Násobné dvojice (čtvercový nebo kruhový sloup) najde společně.
- Napětí v Gaussových bodech, ne zprůměrované napětí v uzlech, dělá K_G konzistentní s K a s teplotním přetvořením.
- [frame_buckling](analyses_frames.md#frame_buckling) používá stejný postup a stejnou znaménkovou konvenci.

### Vnitřní postup
- Modul `feab/analyses/buckling.py`. Role vazby `base_state` -> analýza `static` (povinná).
- Podpory: vlastní, nebo podpory statické analýzy, když vlastní nemá.
- Do 600 volných stupňů volnosti hustý LAPACK, jinak Lanczos nad jedním rozkladem K v rslab (posun 0, K pozitivně
  definitní).
- Hlásí se jen lambda > 0: násobí referenční zatížení. lambda < 0 by zatížení obrátilo.
- Tvary se normují na největší posuv uzlu 1.
- [Teplotně závislé materiály](kernel.md#temperature_dependent_material): K a S berou E, nu a alpha při teplotě
  statického stavu.
- Tuhé dosedací plochy přenášejí síly bez geometrické tuhosti (jako prvek RBE2). Když plocha nese část hlavního tlaku,
  lambda je trochu vyšší: změřeno +1.6 % s plochou dlouhou 5 mm na sloupu 200 mm.

### Kontroly
Chyby:
- statická analýza má jiné šrouby, jiné materiály nebo jiný počet uzlů (výsledek na jiné pojmenované síti se nejdřív
  interpoluje: [vazby: mesh_transfer](links.md#mesh_transfer));
- K + K_G,preload není pozitivně definitní;
- „no compression“: žádné hlavní napětí není pod -1e-9 měřítka napětí. Měřítko je větší z největšího hlavního napětí
  a členů C eps a C alpha dT;
- žádný kladný součinitel zatížení.

Každá dvojice se kontroluje reziduem (1e-8, nebo zpětná chyba 1e-12) a celá sada Sturmovým počtem.

### Ověření
`tests/test_buckling.py`:

| Případ | Mez | Změřeno |
|---|---|---|
| u^T K_G u lineárního pole při jednoosém napětí | 1e-12 | |
| kloubový sloup 10 x 10 x 400 (polovina modelu), lambda proti Eulerovi s Engesserovou korekcí na smyk | 2 % | -0.8 % |
| tentýž sloup, dvojice x / y | 1e-3 | 1.4e-4 |
| tentýž sloup, třetí půlvlna | 2 % | -1.0 % |
| vetknutý sloup s volným koncem proti Eulerovi | 2 % | +0.5 % |
| ohřátý oboustranně vetknutý sloup, 4 pi^2 EI / L^2 | 3 % | -0.7 % |
| řídká cesta proti hustému řešení | 1e-8 | |

Testuje se i to, že volná teplotní roztažnost a tah nemají kritické zatížení, volba `base_case` a vazby v relaci.
Sešroubovaný sloup: [spojení: bolt](connections.md#bolt) (`tests/test_fe_bolt_eigen.py`).

### Zdroje
1. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2. vydání. McGraw-Hill, 1961 (kapitola 2, Eulerovy pruty; oddíl 2.17, vliv posouvající síly).
2. R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt: Concepts and Applications of Finite Element Analysis, 4. vydání. Wiley, 2002 (kapitola o zpevnění napětím a vzpěru: geometrická tuhost těles). (neověřeno)
3. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (linearizovaný výpočet vzpěru). (neověřeno)
4. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.23, klíčové slovo *BUCKLE (stejný lineární výpočet vzpěru těles).

## nonlinear_static

### Účel
Nelineární statika těles. Řeší ji CalculiX ([řešiče: calculix](solvers.md#calculix)). Použijte ji pro:
- plastické přetvoření, zbytkové přetvoření a mezní plastické zatížení, když je napětí ze `static` nad mezí kluzu;
- kontakt s třením nebo bez něj, mezery, nalisování, podpory jen v tlaku;
- předepjaté šroubové spoje, jejichž díly se mohou rozevřít;
- velké deformace (NLGEOM) a únosnost nepřesného štíhlého dílu;
- hyperelastické materiály (pryž, elastomery);
- Nortonovo tečení pod drženým zatížením;
- posloupnost kroků, například zatížení, odlehčení, nové zatížení.

Když model zůstane pružný, použijte `static`: je rychlejší a jeho stavy lze superponovat. Nelineární výsledek není
superpozice stavů.

### Metoda
Kroky: nastavení `sequence` = "Stav*součinitel, Stav*součinitel, ...". Položka bez "*" má součinitel 1; prázdné = každý
zatěžovací stav jednou se součinitelem 1.
- Krok použije součinitel x (zatížení, předepsané posuvy, změnu teploty) svého stavu.
- Tyto hodnoty nahradí hodnoty předchozího kroku. Mění se lineárně s časem kroku, který je 1 na krok.
- Stav materiálu (napětí, plastické přetvoření) přechází do dalšího kroku.
- CalculiX řeší každý přírůstek Newtonovou-Raphsonovou iterací s automatickým řízením přírůstku [1, 4].
- S předepjatými šrouby je prvním krokem stav předpětí.

| Nastavení | Výchozí | Význam |
|---|---|---|
| `sequence` | "" | kroky, viz výše |
| `output_times` | "" | celkové časy dalších snímků výsledků, například "0.25, 0.5, 1.5"; krok j běží přes (j - 1, j] |
| `plasticity` | 1 | 0 = všechny materiály pružné |
| `nlgeom` | 0 | 1 = velké deformace |
| `rigid_faces` | auto | jak se zapíšou tuhé plochy: auto, equations, rigid_body (viz Šrouby a tuhé plochy) |
| `initial_increment` | 0.1 | první přírůstek, podíl kroku |
| `min_increment` | 1e-5 | nejmenší přírůstek; pod ním výpočet skončí |
| `max_increment` | 1 | největší přírůstek |
| `max_increments` | 100 | největší počet přírůstků na krok |
| `residual_tol` | 1e-5 | kritérium reziduí R_n Newtonovy iterace (výchozí v CalculiX 0.005); kritérium oprav C_n = 100 R_n |
| `equilibrium_tol` | 1e-4 | mez kontroly rovnováhy ve FEAB |
| `threads` | 0 | 0 = polovina jader CPU |
| `limit_load` | 0 | 1 = sledovat zatížení až do mezního zatížení |
| `imperfection_mode` | 1 | tvar z připojené analýzy, který dá imperfekci |
| `imperfection_amplitude` | 0 | její amplituda, mm |
| `creep_time` | 0 | délka držení s tečením po každém kroku, s; 0 = bez tečení |
| `creep_tol` | 1e-5 | dovolená chyba přetvoření tečením v přírůstku (CETOL) |
| `creep_max_increment` | 0.01 | největší přírůstek tečení, podíl `creep_time` |

Co analýza bere:

| Prvek modelu | Poznámky |
|---|---|
| síť tet10, nebo hex20 / wedge15 | hex20: bez šroubů, svarů, kontaktů, svázaných ploch a podpor jen v tlaku |
| všechna zatížení ze `static` | uzlové síly nedeformované geometrie (mrtvá zatížení); tlak nesleduje povrch |
| [teplotně závislé materiály](kernel.md#temperature_dependent_material) | s teplotním zatížením: E, nu, alpha a Re podle teploty |
| kontakt výběry, díly, na kořeni svaru | viz Kontakt |
| [compression_only_support](loads.md#compression_only_support) | viz Kontakt |
| [svázané](connections.md#tied) plochy, [svary](connections.md#weld), [šrouby](connections.md#bolt) | |
| tuhá vzdálená zatížení a podpory, podpory v lokálních osách | |
| `remote_displacement`, `case_displacement` | předepsané hodnoty po krocích |

Plasticita: podmínka von Mises, asociované tečení, malá přetvoření, nebo s NLGEOM formulace velkých přetvoření programu
CalculiX [1, 2]. Materiál je plastický, když má `plastic_curve` nebo Re > 0 a `plasticity` je 1.
- Bilineární křivka: mez kluzu `Re` a tečný modul `plastic_Et` celkového přetvoření (0 = ideálně plastický). Modul
  zpevnění je H = E Et / (E - Et) [3], tabulka je (Re, 0), (Re + H, 1).
- Tabulka: `plastic_curve` = [(napětí, plastické přetvoření), ...] nahradí Re a `plastic_Et`. První plastické přetvoření
  je 0. Za posledním bodem zůstává napětí stálé.

Pole `plastic_hardening` určuje chování po obrácení zatížení [1, 2, 3]:

| Pravidlo | Plocha plasticity | Zpětné plastické tečení po sigma_1 > Re |
|---|---|---|
| `isotropic` (výchozí) | roste, střed zůstává | -sigma_1 |
| `kinematic` | má stálý poloměr Re, střed (zpětné napětí) se posouvá s plastickým přetvořením | sigma_1 - 2 Re (Bauschingerův jev) |
| `combined` | kinematická část b H, izotropní část (1 - b) H | sigma_1 - 2 (Re + (1 - b) H eps_p) |

b = `plastic_kinematic_share` (0 až 1, výchozí 0.5). Kinematické a kombinované zpevnění potřebují lineární zpevnění: Re
s `plastic_Et`, nebo `plastic_curve` s nejvýše dvěma body. Běží vždy s NLGEOM; FEAB ho zapne a přidá varování.

Hyperelasticita (pole `hyperelastic`) [1, 6]: hustota energie deformace W z deviatorických invariantů a objemový člen
(J - 1)^2 / D1. Vždy s NLGEOM, nikdy plastická (Re se nepoužije).

| Model | W | Konstanty, MPa |
|---|---|---|
| `neo_hooke` | C10 (I1 - 3) | `hyper_C10` |
| `mooney_rivlin` | C10 (I1 - 3) + C01 (I2 - 3) | `hyper_C10`, `hyper_C01` |
| `yeoh` | C10 (I1 - 3) + C20 (I1 - 3)^2 + C30 (I1 - 3)^3 | `hyper_C10`, `hyper_C20`, `hyper_C30` |
| `ogden` (N = 1) | 2 mu / alpha^2 (l1^alpha + l2^alpha + l3^alpha - 3) | `hyper_mu`, `hyper_alpha` (-) |

`hyper_D1` (1/MPa) potřebuje každý model. Moduly pro malá přetvoření:
```
mu0 = 2 (C10 + C01)      Yeoh: 2 C10, Ogden: mu
K0  = 2 / D1
E0  = 9 K0 mu0 / (3 K0 + mu0)
nu0 = (3 K0 - 2 mu0) / (2 (3 K0 + mu0))
```

Tečení (pole `creep_A`, `creep_n`, `creep_m`) [1, 7]: Nortonův zákon s časovým zpevněním, sigma = napětí podle von Misese
v MPa, t v s:
```
eps_cr' = A sigma^n t^m
eps_cr  = A sigma^n (t1^(m+1) - t0^(m+1)) / (m + 1)      při stálém napětí
```
- Po každém kroku zatížení (1 s, bez tečení) následuje krok držení o délce `creep_time` sekund se stejným zatížením.
- t je celkový čas úlohy včetně kroků zatížení. Držení po jednom kroku zatížení běží od t = 1 s do 1 + `creep_time`
  (změřeno).
- S izotropní plasticitou je materiál viskoplastický; bez ní je tečení čisté.

Kontakt (spojení `contact`): penaltový kontakt plocha-plocha programu CalculiX [1, 5].
```
normála:  p = K g                K = `stiffness`, nebo 10 x nejmenší E modelu na mm
tečna:    |tau| <= mu p          tuhost ulpění K / 100; mu = 0: bez tření
```
Tužší K dá menší přesah a více Newtonových iterací. Dvojici lze zadat čtyřmi způsoby:
- `slave` a `master`: dva výběry ploch. Plochy nesmí sdílet uzly sítě (společný uzel je spojený styk).
- `parts` = (A, B): dva dotýkající se díly, které síťovač spojil. FEAB zkopíruje uzly jejich styku: podřízené plochy
  (slave) jsou na B (kopie), řídicí plochy (master) na A. Síť je na obou stranách stejná, takže pořadí nemění její
  hustotu. Výběr bere jen vnější plochy, proto jím takovou dvojici zadat nejde.
- `root_contact` [svaru](connections.md#weld) (výchozí true): dvojice na otevřeném kořeni svarů MKP. Slave = připojený
  díl A, master = základní díl B.
- [compression_only_support](loads.md#compression_only_support): výběr, který tuhá podložka nebo pružné podloží jen tlačí.

`interference` > 0 je nalisování, < 0 vůle. Nahradí geometrickou mezeru dvojice, plochy tedy mohou v síti ležet na sobě
(jmenovité rozměry). Přesah se vymezí v prvním kroku.

Třetí díl C na okraji kontaktu dílů:
- C spojený s B plochou se pohybuje s B a používá zkopírované uzly;
- C spojený s A, nebo C, který se A a B dotýká jen podél čáry, zůstane spojený s A;
- C spojený plochami s A i s B je odmítnut.

Šrouby a tuhé plochy:
- Krok předpětí nastaví N = F_V. Další kroky drží prodloužení šroubu, takže síla ve šroubu sleduje spoj a sevřené díly
  se mohou rozevřít.
- `rigid_faces` = rigid_body je přesné při velkých natočeních. Potřebuje plochu, jejíž uzly sledují referenční bod ve
  všech třech směrech a nenesou konec šroubu.
- `rigid_faces` = equations platí jen pro malá natočení: bod na poloměru r má chybu r (1 - cos theta).
- auto = rigid_body s NLGEOM, jinak equations. Šrouby a plochy, které podmínku nesplní, zůstanou lineární (varování).

Předepsané hodnoty po krocích: podpory drží ve všech krocích tytéž stupně volnosti, ale hodnota se může měnit podle
zatěžovacího stavu. Obě zatížení potřebují stejný výběr (a bod) jako podpora, která stupeň volnosti drží:
- `remote_displacement`: držené složky referenčního bodu podpory [remote_support](loads.md#remote_support);
- `case_displacement`: držené složky podpory `displacement`.

Příklad, zdvih s momentem pružiny, `sequence` "Hold*1, Lift*1"; `remote_support` hlavy drží jen uz:
- stav Hold = `remote_displacement` uz 0 + `remote_force` M0;
- stav Lift = `remote_displacement` uz 5.5 + `remote_force` M1. Moment nesou volná natočení téhož referenčního bodu.

Tato dvě zatížení bere jen `nonlinear_static`; ostatní typy mají jednu hodnotu drženého stupně volnosti pro všechny stavy.

Mezní zatížení a nepřesné díly:
- `limit_load` = 1 uloží dráhu zatížení po každém přírůstku (`load_path`: celkový čas, součinitel zatížení, největší |u|).
  Když konstrukce víc neunese, výsledkem je poslední zkonvergovaný přírůstek a `limit_load_factor` je jeho součinitel.
- Vazba `imperfection` -> analýza `buckling` nebo `modal` na stejné síti: uzly se posunou o `imperfection_amplitude` x
  tvar `imperfection_mode` normovaný na největší |phi| = 1. S NLGEOM je to nelineární výpočet vzpěru (typu GMNIA).
- Dráha končí v limitním bodě: CalculiX 2.23 nemá řízení délkou oblouku (Riks). Za něj jde
  [arc_length](#arc_length), pro pružné díly jen s uzlovými zatíženími a podporami.

Když se výpočet zastaví bez `limit_load`, výsledek obsahuje snímky před zastavením, varování a `stopped`:
- chybu programu CalculiX („increment size smaller than minimum“) a poslední zkonvergovaný přírůstek;
- poslední stav každého referenčního bodu a jeho tečnou tuhost dRF/du;
- jejich výklad. Tuhost, která klesne na nulu nebo pod ni na dráze řízené posuvem, znamená limitní bod (proskok) nebo
  bifurkaci.

**Výsledek s tímto varováním neobsahuje celé zatížení.** Zastavení před prvním snímkem je chyba se stejnou diagnózou.

Co dělat, když výpočet nekonverguje:
1. Hledejte mechanismus. Díl držený jen kontaktem je volný, dokud se kontakt nezavře. Kontakt bez tření nedrží nic do
   strany: přidejte podporu nebo trochu tření.
2. Snižte `initial_increment`, pak `min_increment`; zvyšte `max_increments`, když výpočet potřebuje více přírůstků.
3. Kontakt, který se neustálí: snižte `stiffness`. Cenou je větší přesah.
4. Zatížení nad mezním zatížením: řízení zatížením přes ně nepřejde. Nastavte `limit_load` 1, nebo místo síly předepište
   posuv.
5. Nastavte `output_times`: snímky před zastavením ukážou, kde konstrukce selhává.
6. Neuvolňujte `residual_tol`, jen abyste dostali výsledek: kontrola rovnováhy ho pak může odmítnout.

### Proč tato volba
- CalculiX má materiálové modely, kontakt i formulaci velkých přetvoření. Vlastní jádro má jen pružnou geometrickou
  nelinearitu ([arc_length](#arc_length)).
- CalculiX dostane stejnou síť, podpory a konzistentní uzlové síly jako `static`. Pod mezí kluzu je výsledek roven
  lineárnímu statickému řešení FEAB (viz Ověření).
- Všechny kroky jsou v jedné úloze: není potřeba soubor pro restart a plastická historie zůstane zachovaná.
- Třetí díl: kopie po uzlech jen pro B by podél okraje otevřela spojenou plochu B-C. Když je C spojený s A i s B, žádné
  přiřazení nezachová obě spojení a zároveň neotevře A-B. FEAB nevybírá spojení za uživatele.
- Kinematické zpevnění dá při obráceném zatížení Bauschingerův jev; izotropní ho nedá. Nabízí se jen lineární tvar: jeho
  výsledek byl porovnán s řešením v uzavřeném tvaru. Význam vícebodové kinematické tabulky v programu CalculiX ověřen
  nebyl.
- Kinematické zpevnění bez NLGEOM je v CalculiX 2.23 chybné. Rovnoměrně tažená tyč na 309 MPa dala 181 MPa; dráha tah,
  odlehčení, tlak nezkonvergovala. S NLGEOM výsledek odpovídá řešení v uzavřeném tvaru.
- Hyperelasticita: tyto čtyři modely mají krátký seznam konstant a lze je proložit jednoosou zkouškou.
- D1 = 0 (nestlačitelný) je odmítnuto: CalculiX nemá hybridní (smíšený u-p) C3D10. Použijte malou stlačitelnost, D1 asi
  1e-3 / mu0 (nu0 asi 0.4995). Jednoosá zkouška níže ukazuje, že tyč z tet10 se nezamyká.
- Lineární analýzy si ponechají E a nu hyperelastického materiálu. Varování uvede E0 a nu0, když se E liší o víc než 1 %
  nebo nu o víc než 0.002.
- Samostatný krok držení pro tečení zachová postupně nabíhající krok zatížení plastických a kontaktních modelů. CalculiX
  dává zatížení kroku s tečením naráz v jeho prvním přírůstku.

### Vnitřní postup
Moduly: `feab/analyses/nonlinear_static.py`, `feab/backends/calculix/nonlinear.py` (vstupní soubor),
`feab/backends/calculix/constraints.py` (šrouby, tuhé plochy). Příkaz `export_calculix` zapíše vstupní soubor bez výpočtu.
CalculiX běží v dočasné pracovní složce (proměnná prostředí FEAB_CCX_WORKDIR, jinak dočasná složka systému), která se po
výpočtu smaže.

Karty vstupního souboru:

| Část | Karty CalculiX |
|---|---|
| prvky | C3D10; síť hex20: C3D20R, C3D20, C3D15 |
| izotropní zpevnění | `*PLASTIC, HARDENING=ISOTROPIC` s tabulkou zpevnění |
| kinematické zpevnění | `*PLASTIC, HARDENING=KINEMATIC` se stejnou tabulkou |
| kombinované zpevnění | `*PLASTIC, HARDENING=COMBINED` (Re, 0), (Re + b H e1, e1) a `*CYCLIC HARDENING` (Re, 0), (Re + (1 - b) H e1, e1); e1 = poslední plastické přetvoření |
| hyperelasticita | `*HYPERELASTIC` místo `*ELASTIC`: NEO HOOKE C10, D1; MOONEY-RIVLIN C10, C01, D1; YEOH C10, C20, C30, D1, D2, D3; OGDEN, N=1 mu1, alpha1, D1 |
| tečení | `*CREEP, LAW=NORTON` A, n, m; krok držení `*VISCO` |
| krok | `*STEP, INC=n[, NLGEOM]`, `*STATIC`, `*CONTROLS, PARAMETERS=FIELD` |
| zatížení | `*BOUNDARY`, `*CLOAD` (uzlové síly FEAB), `*TEMPERATURE`; od druhého kroku OP=NEW |
| tření | `*FRICTION`, pro mu = 0 se nepíše |
| nalisování | `*CLEARANCE, MASTER, SLAVE, VALUE = - interference` |
| tuhá plocha | `*RIGID BODY, NSET, REF NODE, ROT NODE`, nebo `*EQUATION` u = u_ref + theta x r |
| další snímky | `*TIME POINTS, NAME=TOUT, TIME=TOTAL TIME` doplněné o konce kroků |

- YEOH: D2 = D3 = 1e20, aby jejich členy vymizely.
- Význam obou tabulek kombinovaného zpevnění byl změřen proti řešení v uzavřeném tvaru.
- Krok tečení: počáteční přírůstek min(`initial_increment`, `creep_max_increment`) x `creep_time`,
  INC = max(`max_increments`, 2 / `creep_max_increment`).

Šrouby a vazbové rovnice: uzly FEAB mimo síť jsou uzly CalculiX za sítí. Každý závislý stupeň volnosti je jedna
`*EQUATION`:
```
u_d = sum a_k u_k + c_d
```
Posun c_d je člen uzlu drženého na součiniteli kroku. Matice tuhosti K 12 x 12 nosníku šroubu se rozloží na tvary, takže
vstupní soubor drží přesně 1/2 u^T K u:
- 5 tvarů (ohyb, smyk, krut): pomocný uzel q = phi . u s uzemněnou pružinou lambda (SPRING1);
- osový tvar k B B^T s k = EA/L a B = (-e, 0, e, 0): SPRING2 mezi q_a = B . u a kotevním uzlem.

Síla ve šroubu je N = k (e . (u_b - u_a) - g), g = posuv kotvy.

Krok předpětí zatíží kotvy silou -F_V. Další kroky je zamknou (`*BOUNDARY, FIXED`). V úloze bez jakékoli nelinearity
počítá CalculiX kroky nezávisle od nedeformovaného stavu. FEAB pak nejdřív spočte samotný krok předpětí, přečte g a kotvy
drží v 0 s ekvivalentním zatížením k g.

Kopie uzlů kontaktu dílů nebo kořene svaru:
- Kopie jsou za uzly sítě. `open_root` uvádí původní uzel každé kopie. Pro každou dvojici má kopírovanou stranu, plochy,
  velikost styku a díly, které kopie sdílejí.
- Původní uzel ukazuje výsledek strany A, jeho kopie výsledek strany B. Na kopie jdou i uzlové hodnoty analýzy bez
  rozdělení (například teploty).
- Kolem každého uzlu styku jsou dva prvky na jedné straně, když sdílejí plochu přes tento uzel; plochy A-B jsou
  přerušené. Každá strana B dostane jednu kopii uzlu. Když jsou všechny strany uzlu stranami B, první si nechá původní.
- Všechny kontakty dílů a kořeny svarů se otevřou najednou. Kořen svaru nikdy nekopíruje uzel třetího dílu.

Výsledky: jeden „stav“ na krok s názvem „Step j: Case xf“ a jeden na každý další snímek („... @ t = 1.5“).

| Výsledek | Obsah |
|---|---|
| U, reakce | 7 platných číslic; reakce = RF - F na stupních volnosti podpory |
| S, PEEQ, CEEQ | 6 platných číslic, uzlové hodnoty programu CalculiX (extrapolace z Gaussových bodů, průměr přes prvky) |
| `contact_pressure` | CPRESS v podřízených uzlech, jinde 0 |
| `contact_opening` | COPEN; záporné = přesah |
| `contact_slip`, `contact_shear` | velikost CSLIP a CSHEAR |
| `contact_status` | 0 otevřeno, 1 klouže nebo uzavřeno bez tření, 2 ulpívá; klouže = \|tau\| >= (1 - 1e-3) mu p |
| `contacts` | síla každé dvojice na podřízené ploše na konci každého kroku, její normálová a tečná část; `weld_root_contact` uvádí dvojice kořenů svarů |
| `reference_history` | pro každý referenční bod a přírůstek: čas, U, UR (natočení), RF, RM |
| `steps`, `increments` | stav, součinitel a čas konce; přírůstky, Newtonovy iterace, zkrácení (s tečením dva záznamy na krok: zatížení, držení) |

- Síla dvojice (`*CONTACT PRINT` CF) je přesná; integrál uzlového tlaku se nepoužívá.
- Napětí nejsou z výpočtu napětí FEAB jako u `static` a teplotní přetvoření se nepočítá.
- CEEQ je ekvivalentní přetvoření tečením na konci držení. CalculiX má jedno nepružné přetvoření: s plasticitou i tečením
  jsou PEEQ a CEEQ totéž pole.

V této verzi chybí:
- sledující zatížení; řízení délkou oblouku;
- teplotní roztažnost a setrvačnost šroubů a tuhých ploch; plošné pružiny (`elastic_support`), bodové a plošné hmoty;
- kinematické nebo kombinované zpevnění s vícebodovou křivkou nebo bez NLGEOM; zpevnění Armstrong-Frederick;
- `output_times` spolu s tečením; tečení s kinematickým nebo kombinovaným zpevněním nebo s `limit_load`.

### Kontroly
Odmítnuto před výpočtem:

| Téma | Pravidlo |
|---|---|
| přírůstky | 0 < `min_increment` <= `initial_increment` <= `max_increment` <= 1, `max_increments` >= 1, 0 < `residual_tol` < 0.1 |
| tabulka zpevnění | první plastické přetvoření 0, plastická přetvoření rostou, napětí kladná a neklesají, `plastic_Et` < E |
| hyperelasticita | konstanty modelu jsou zadané (ne 0), D1 > 0, izotropní, bez tečení, mu0 > 0, mu alpha > 0 (Ogden) |
| tečení | m > -1, `creep_time` >= 0, 0 < `creep_tol` < 1, 0 < `creep_max_increment` <= 1 |
| kontakt výběry | plochy nesdílejí uzly |
| kontakt dílů | díly sdílejí plochy sítě; jeden kontakt na dvojici dílů; žádný svar na stejné dvojici; výběry nejsou zadány také |
| kontakt dílů, sousedé | žádný třetí díl spojený s A i s B (zpráva ho uvádí); žádný díl, který se v uzlu dotýká sám sebe |
| předepsané hodnoty | složku drží podpora se stejným výběrem a bodem |

Po výpočtu:
- Nenulový návratový kód, `*ERROR` ve výstupu nebo chybějící "Job finished" je chyba s koncem protokolu. Když
  zkonvergoval aspoň jeden přírůstek, výsledek se zachová s varováním.
- Každý krok musí mít blok U, RF a S v čase konce kroku.
- Rovnováha: reziduum RF - F na volných stupních volnosti, vztažené k součtu |F| + součtu |reakcí|, musí být
  <= `equilibrium_tol`. Odlehčený krok se posuzuje na měřítku zatížení největšího kroku. Uzly karty `*RIGID BODY` se
  vynechají.
- Další snímek se kontroluje proti zatížení interpolovanému uvnitř kroku (změřeno: tak ho CalculiX zvyšuje, i při
  přechodu z jednoho zatěžovacího stavu do druhého).
- Mez není zaokrouhlení, protože Newtonova iterace končí podle svého kritéria reziduí.

Varování:
- materiál bez Re a `plastic_curve` zůstane pružný;
- zpevnění bez PEEQ, nebo kontakt bez výstupu kontaktu;
- materiál s tečením při `creep_time` 0, nebo `creep_time` > 0 bez materiálu s tečením.

### Ověření
Všechny výpočty: `ccx_spooles.exe` z FEA Studia (CalculiX 2.23), strukturované sítě tet10.

Plasticita, `tests/test_nonlinear_static.py`: tyč 10 x 10 x 100 mm v tahu, E 210 000 MPa, Re 250 MPa, Et 2100 MPa,
sigma 300 MPa a pak odlehčení.

| Veličina | Reference | Změřeno |
|---|---|---|
| přetvoření | Re/E + (sigma - Re)/Et = 0.025 | rel. chyba < 1e-6 |
| zbytkové přetvoření | (sigma - Re)/H = 0.0235714 | 0.02357143 (< 1e-6) |
| napětí | 300 MPa | 299.997 |
| PEEQ | 0.0235712 | rel. 1e-5 |
| reakce, rovnováha | 30 000 N | 2e-13 |
| s NLGEOM: Cauchyho napětí (308.614 MPa) x deformovaný průřez | 30 000 N do 1e-4 | 29 999.7 N |
| s NLGEOM: PEEQ = (sigma - Re) / H při skutečném napětí | 1e-4 | |
| relace s `plastic_curve`, "Pull*1, Pull*0": zbytkové plastické přetvoření | 0.025 do 2e-5 | |

- Ideálně plastická tyč zatížená na 260 MPa > Re nezkonverguje (mezní zatížení je mez kluzu).
- Konzola 10 x 10 x 100 mm pod mezí kluzu proti `static`: U do 1e-6 největšího posuvu, von Mises do 1e-4, reakce do
  1e-3 N.
- Tříbodový ohyb (pomalý): ideálně plastický nosník 4 x 12 mm, rozpětí 2 x 120 mm, polovina modelu. Poslední
  zkonvergované zatížení je 1.59 x zatížení na mezi kluzu (1.56 se sítí 2 x 8 x 40). Teorie nosníků dá M_p = 1.5 M_e [3],
  což je limita úzkého nosníku. Nosník 10 x 10 mm s rovinou symetrie dal 1.6 až 1.8; široký průřez se blíží
  1.5 x 2/sqrt(3) = 1.73.
- `limit_load` na tomto nosníku: kolaps při 1.50 až 1.62 x mez pružnosti, dráha zatížení k němu stoupá.
- Imperfekce: konzolový sloup při P = Pcr / 2 s e0 x prvním tvarem vybočení se prohne o e0 navíc (do 8 %).

Kontakt, tentýž soubor: dvě krychle 10 mm, posuvné podpory, sevření D = 0.01 mm,
p = D / (2 h / E + 1 / K) = 104.4776 MPa.

| Případ | Mez | Změřeno |
|---|---|---|
| síťované odděleně (2 x 2 x 2 a 3 x 3 x 2): síla dvojice / plocha | 1e-5 | 104.4777 MPa |
| uzlový CPRESS; COPEN = -p / K | 1e-3 | 104.452 MPa |
| reakce podpory; rovnováha | 1e-5; 1e-6 | |
| posunutí o 0.2 mm do strany, mu 0.3: \|F_t\| / F_n dvojice | 0.3 do 1e-4 | 0.30000 |
| jedna síť 3 x 3 x 4, kontakt `parts`: síla dvojice 10 447.76 N | 1e-6 | 10 447.77 N |
| `parts` proti odděleným sítím: síly a všechny posuvy | 1e-6 | 0 |
| `parts`, klouzání: \|F_t\| / F_n | | 0.3000004 |
| přesah D dá tlak sevření D | 1e-4 | |

- Při klouzání kloužou všechny uzavřené podřízené uzly. Poměr reakcí v globálních osách je 0.2991: podřízená plocha se
  natočí o 8e-4 rad a CalculiX počítá kontakt v deformované poloze.
- Kontakt `parts`: 49 kopírovaných uzlů, 18 podřízených a 18 řídicích ploch v z = 10, tlak je na straně B, rovnováha 1e-11.
  Spojený model téže sítě se nerozdělí.
- Vůle nechá plochy otevřené.
- Relace se dvěma kvádry, `add_connection(kind='contact')` a výpočetním procesem: kontaktní tlak do 1e-3.

Třetí díl, `tests/test_contact_third_part.py`: krychle 10 mm na jedné síti (prvky 5 mm), bez tření, kontakt A-B.

| Uspořádání | Zatížení | Síla dvojice, reakce | Rovnováha |
|---|---|---|---|
| na sobě A / B / C, C spojený s B | 5000 N na C | F do 1e-6 (změřeno 0), reakce 3e-12 | 5e-8 |
| C vedle B, A se dotýká podél okraje; sdílí 5 kopií | 4000 N na B, 1000 N na C | 5000 N (2e-8) | 4e-8 |
| C vedle A (styk tvaru T); sdílí původní uzly | 4000 N | 4000 N (3e-8) | 6e-8 |

- Díly na sobě: uzlový tlak 49.9938 MPa proti F / A = 50 MPa (1.2e-4).
- Sdílení uzlů je ověřeno prvek po prvku proti nerozdělené síti.
- Odmítnuto: C spojený s A i B (zpráva uvádí 'C'); blok 2 x 2 A, B, C, D s jedním kontaktem A-B (uvádí 'C', 'D').
  Dva kontakty A-B a C-D na tomto bloku otevřou roh.

Šrouby a tuhé plochy, `tests/test_nonlinear_static.py`; dvě desky 40 x 40 x 10, M10, F_V = 10 kN, F_A = 4 kN:

| Případ | Mez |
|---|---|
| spojené desky: N = F_V; N pod F_A = F_V + Phi F_A ze `static` | 1e-6 |
| spojené desky: U = superpozice statických stavů; prodloužení g | 2e-6; 1e-5 |
| desky s kontaktem, předpětí: N = kontaktní síla = F_V | 1e-5 |
| pod F_A: F_šroub - F_kontakt = F_A, F_V < F_šroub < F_V + 0.1 F_A | 1e-5 |
| pod 3 F_A je spoj rozevřený: kontaktní síla 0, F_šroub = 3 F_A | 1e-5 |
| tuhá vzdálená síla s momentem, tuhá vzdálená podpora s předepsaným natočením: U ze `static` | 2e-6 |

Předepsané hodnoty po krocích, `tests/test_case_values.py`: U je rovno `static` do 2e-6; snímek v polovině zdvihu má
polovinu hodnoty do 1e-6. Horní plocha natočená o 0.2 rad je jako rigid_body přesná do 1e-6, jako equations má chybu 2 %.
[Svázané plochy](connections.md#tied), `tests/test_tied.py`: U ze `static` do 2e-6.

Kinematické a kombinované zpevnění, `tests/test_nonlinear_kinematic.py`: tatáž tyč se sítí 1 x 1 x 4, E 210 000 MPa,
Et 21 000 MPa (H = 23 333 MPa). Dráha je sigma_1, 0, -0.5 sigma_1, -0.75 sigma_1, -sigma_1.

Reference: řešení lineárního zpevnění pro malá přetvoření v uzavřeném tvaru [3]. Plocha plasticity má střed a, poloměr R.
Úsek zatížení, který plochu opustí, dá:
```
dp = (|sigma - a| - R) / H,   a se posune o Hk dp,   R vzroste o Hi dp
```

| Případ | Výsledek |
|---|---|
| Re 0.025 MPa, sigma_1 0.0309 MPa, kinematické | přetvoření 1.3e-6 největšího, PEEQ 1e-5, napětí 1e-5, rovnováha 1e-8 |
| totéž, izotropní (bez NLGEOM) | přetvoření 1e-7, PEEQ 8e-6 |
| totéž, kombinované b = 0.5 | přetvoření 1.4e-6, PEEQ 8e-6 |
| zpětné plastické tečení, kinematické: sigma_1 - 2 Re = -0.0191 MPa | -0.01909999 MPa (5e-7) |
| Re 250 MPa, sigma_1 309 MPa, kinematické: přetvoření | 1.3e-2 největšího (členy velkých přetvoření NLGEOM při přetvoření 4e-3) |
| totéž: Cauchyho napětí x deformovaný průřez = 30 900 N | 30 899.7 N, 3e-5 |
| relace, "Pull*1, Pull*-1": PEEQ | 2e-5 |

- Malá napětí prvního případu dají přetvoření 4e-7, takže členy velkých přetvoření NLGEOM jsou jen asi 1e-6.
- Izotropní zpevnění: žádné nové plastické přetvoření až do -sigma_1.
- `test_small_strain_kinematic_hardening_of_calculix_is_wrong` počítá vstupní soubor bez NLGEOM: přetvoření je chybné,
  nebo výpočet nezkonverguje.

Hyperelasticita, `tests/test_hyperelastic_creep.py`: tatáž tyč a síť, nominální napětí P = 1 MPa, D1 = 0.002
(K0 = 1000 mu0), mez 1 %. Reference: nestlačitelný jednoosý tah, P = dW/dlambda; pro Mooney-Rivlina
P = 2 (lambda - lambda^-2)(C10 + C01 / lambda).

| Model | Konstanty | lambda | P(lambda), MPa |
|---|---|---|---|
| neo-Hooke | C10 0.5 | 1.46591 | 1.00055 |
| Mooney-Rivlin | C10 0.3, C01 0.2 | 1.57476 | 1.00048 |
| Yeoh | C10 0.5, C20 -0.02, C30 0.005 | 1.48852 | 1.00052 |
| Ogden | mu 1, alpha 3 | 1.39221 | 1.00067 |

Zbytek je stlačitelnost. Cauchyho napětí / (lambda P) je 0.9995, koncová plocha se protáhne rovnoměrně.

Tečení, tentýž soubor, A 1e-12, n 3, sigma 100 MPa, `creep_time` T = 1000 s:

| Případ | Reference | Změřeno |
|---|---|---|
| m 0, "Pull*1, Pull*0.5" | CEEQ = A sigma^n T = 1e-3; pak + A (sigma / 2)^n T | -1e-5; -9e-6 |
| m -0.2 | A sigma^n ((1 + T)^0.8 - 1) / 0.8 = 3.1299e-4 | 3.1016e-4 (-0.9 %) |

První případ ověřuje i přetvoření sigma / E + CEEQ, časy konců 1001 s a 2002 s a rovnováhu (8e-8). Rozdíl druhého je
časová integrace programu CalculiX: při m = -0.5 byl -2 % s `creep_max_increment` 0.01 a -0.4 % s 0.001.

Bez programu CalculiX se testují karty vstupního souboru, tabulky zpevnění, posloupnost kroků, odmítnutí, moduly pro malá
přetvoření, uložení a načtení.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (klíčová slova *PLASTIC (HARDENING=ISOTROPIC, KINEMATIC, COMBINED), *CYCLIC HARDENING, *STATIC, *STEP (INC, NLGEOM), *CONTROLS, *NODE PRINT, *EL FILE). https://www.dhondt.de/ccx_2.23.pdf
2. J. C. Simo, T. J. R. Hughes: Computational Inelasticity. Springer, New York, 1998 (kapitola 3, návrat na plochu plasticity pro J2). (neověřeno)
3. J. Chakrabarty: Theory of Plasticity, 3rd edition. Elsevier, 2006 (pružně-plastický ohyb nosníků: M_p = 1.5 M_e pro obdélník; lineární zpevnění; izotropní a kinematické zpevnění, Bauschingerův jev). (neověřeno)
4. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, Chichester, 2004 (kapitola o nelineárním postupu řešení). (neověřeno)
5. P. Wriggers: Computational Contact Mechanics, 2nd edition. Springer, Berlin, 2006 (penaltová metoda, Coulombovo tření se strmostí ulpění). (neověřeno)
6. R. W. Ogden: Non-Linear Elastic Deformations. Dover, 1997 (funkce hustoty energie deformace, jednoosý tah nestlačitelných materiálů). (neověřeno)
7. F. K. G. Odqvist, J. Hult: Kriechfestigkeit metallischer Werkstoffe. Springer, 1962; Nortonův zákon tečení, viz také manuál CalculiX 2.23 (*CREEP, *VISCO, *HYPERELASTIC). (neověřeno)

## nonlinear_dynamic

### Účel
Nelineární dynamika těles: pád, ráz, krátký přetěžovací impuls nebo průběh zatížení. Použijte ji, když díl zplastizuje,
otevře nebo zavře kontakt nebo se hodně natočí. Řeší ji CalculiX implicitní přímou integrací v čase
([řešiče: calculix](solvers.md#calculix)). Když model zůstává lineární, použijte vlastní
[transient](analyses_dynamics.md#transient): je rychlejší a uchovává každý časový krok.

Bere model analýzy [nonlinear_static](#nonlinear_static):
- sítě tet10 nebo hex20 / wedge15, velké deformace (NLGEOM);
- plastické (i s teplotními tabulkami) a hyperelastické materiály;
- kontakt s třením, podpory jen v tlaku, šrouby MKP.

Rozdíly:
- `initial_velocity` funguje jen zde;
- bez tečení (poznámka), bez `remote_displacement` a `case_displacement`, bez `limit_load`, bez imperfekce;
- šrouby a tuhé plochy zůstávají s NLGEOM lineární: jen malá natočení (varování).

### Metoda
| Nastavení | Výchozí | Význam |
|---|---|---|
| `end_time` | povinné | s |
| `time_step` | povinné | první přírůstek, nebo pevný přírůstek, s |
| `output_interval` | 0 | čas mezi dvěma snímky výsledků; 0 = každý přírůstek |
| `fixed_increments` | 0 | 1 = každý přírůstek je `time_step`, bez zkracování; pro hladkou úlohu bez kontaktu |
| `min_increment`, `max_increment` | 0 | meze automatického přírůstku; 0 = `time_step` / 1000 a `time_step` |
| `max_increments` | 100000 | největší počet přírůstků |
| `alpha` | -0.05 | numerické tlumení, od -1/3 do 0 |
| `rayleigh_a`, `rayleigh_b` | 0 | Rayleighovo tlumení C = a M + b K |
| `nlgeom`, `plasticity`, `residual_tol`, `threads` | 0, 1, 1e-5, 0 | jako v [nonlinear_static](#nonlinear_static) |

Integrace v čase: alfa metoda Hilbera, Hughese a Taylora (HHT) [1, 2], což je Newmarkova metoda s
```
beta = (1 - alpha)^2 / 4,   gamma = 1/2 - alpha
```
- alpha = 0 je lichoběžníkové pravidlo: žádné numerické tlumení, lineární netlumený model si zachová energii.
- alpha < 0 tlumí nejvyšší frekvence (šum sítě při kontaktu).
- Metoda je implicitní: u lineární úlohy je stabilní pro libovolný krok. Krok volte podle přesnosti, jako zlomek periody,
  o kterou jde, nebo doby kontaktu.
- Automatické přírůstky: CalculiX přírůstek zkrátí, když Newtonovy iterace nekonvergují.

Hmotnost a tlumení:
- Konzistentní matice hmotnosti z hustot materiálů; hustotu potřebuje každý materiál. Nosníky šroubů jsou pružiny bez
  hmotnosti.
- Rayleighovo tlumení [3]: tvar s kruhovou frekvencí w má poměrný útlum zeta = a / (2 w) + b w / 2. Tlumí i plastická
  disipace.

Zatížení:
- Zatížení bez křivky působí plnou hodnotou od t = 0 (skok). Stejně působí předepsané posuvy a změna teploty stavu.
- Zatížení s `curve` (table, ramp, sine, half_sine jako v `transient`) působí jako a(t) x svoje hodnota. CalculiX
  interpoluje lineárně: tabulka a rampa jsou přesné. Sinus se vzorkuje 64 body na periodu, půlsinus 64 body na impuls;
  největší chyba je 1 - cos(pi / 64) = 0.12 %.
- Tíže = zatížení `acceleration`.
- `initial_velocity`: rychlost v uzlů dílů `parts` nebo výběru; prázdné = všechny uzly. Pozdější zatížení přepíše v témže
  uzlu dřívější. Bez něj těleso začíná v klidu a nedeformované.
- Předepjaté šrouby: nejdřív proběhne statický krok jen s předpětím; jeho konec je stav v t = 0. Prodloužení šroubu pak
  zůstává zamčené.

### Proč tato volba
- CalculiX má materiálové modely a kontakt, ověřené v `nonlinear_static`. Společný zápis vstupního souboru drží obě
  analýzy stejné; dynamický krok přidává jen setrvačnost a integraci v čase.
- Implicitní, ne explicitní: časový krok se řídí přesností odezvy, ne mezí stability nejmenšího prvku. Ráz trvající
  několik mikrosekund i průběh zatížení v sekundách řeší tatáž analýza.
- HHT s malým záporným alpha má přesnost druhého řádu a u lineárních úloh je bezpodmínečně stabilní. Tlumí šum
  zavírajícího se kontaktu, který lichoběžníkové pravidlo ponechá.
- Energie a reakce pocházejí z CalculiX, práce zatížení a hybnost z FEAB. Jejich bilance je nezávislá kontrola každého
  výpočtu.

### Vnitřní postup
Moduly `feab/analyses/nonlinear_dynamic.py`, `feab/backends/calculix/dynamic.py`. Každý zatěžovací stav je jedna úloha
CalculiX.

| Část | Karty CalculiX |
|---|---|
| dynamický krok | `*STEP, INC=max_increments[, NLGEOM]`, `*DYNAMIC, ALPHA=alpha[, DIRECT]`, `*CONTROLS` |
| tlumení | `*DAMPING, ALPHA, BETA` v každém materiálu |
| počáteční rychlost | `*INITIAL CONDITIONS, TYPE=VELOCITY` |
| časové křivky zatížení | tabulky `*AMPLITUDE` v čase kroku |
| předpětí | krok `*STATIC` před dynamickým krokem |
| výstupní časy | automatické přírůstky: `*TIME POINTS`, přírůstek končí v každém bodě; pevné přírůstky: `FREQUENCY` = interval / `time_step` (CalculiX odmítá TIME POINTS s DIRECT) |
| výstup | U, V, S, PEEQ, kontaktní pole; RF podepřených uzlů; energie ELSE a ELKE všech prvků; síly dvojic CF |

- CalculiX drží jeden `*CLOAD` na uzel a směr. Stupeň volnosti zatížený několika křivkami dostane vlastní amplitudu:
  součet jejich tabulek na sjednocení jejich časů (přesně).
- Síly ve šroubech v každém snímku (`bolts`) se počítají z posuvů koncových uzlů nosníků.
- Reakce podpory = RF - zatížení, které působí přímo na držené uzly.

Výsledky: snímky v t = 0 a v každém výstupním čase, zobrazené jako časový výsledek (animace, sondy, průběh v bodě).

| Výsledek | Obsah |
|---|---|
| U, V, S, von Mises, PEEQ, kontaktní pole | v každém snímku |
| křivky sond | přes snímky; zrychlení je centrální diference rychlosti sondy |
| `energy` | pro každý stav: kinetická, vnitřní, práce zatížení (lichoběžníkové pravidlo přes snímky), bilance |
| `momentum_Ns` | konzistentní matice hmotnosti krát V; pro hybnost přesné |
| `reactions_N`, `contacts` | reakce každé podpory; síla, normálová síla a impuls každé dvojice |
| `increments` | přírůstky, Newtonovy iterace, zkrácení |

Výpočet, který se zastaví, si ponechá snímky do zastavení s varováním. Všechny stavy se pak zkrátí na společné snímky.

### Kontroly
Pravidla nastavení:
- 0 < `min_increment` <= `time_step` <= `max_increment` <= `end_time`;
- alpha v [-1/3, 0]; Rayleighovy koeficienty >= 0;
- pevné přírůstky: celý počet kroků a výstupní interval jako celý počet kroků;
- hustota každého materiálu; podpora, podpora jen v tlaku nebo počáteční rychlost.

Odmítnuto:
- průběh zrychlení základny; změny teploty v čase (křivka nebo průběh z přechodové tepelné analýzy);
- počáteční rychlost s předepjatými šrouby; setrvačnost hmot šroubů při zrychlení;
- plošné pružiny (`elastic_support`), bodové a plošné hmoty;
- zatěžovací stavy, jejichž automatické přírůstky dají různé výstupní časy: nastavte `output_interval` nebo pevné přírůstky.

Energetická bilance každého stavu:
```
balance_error = max |kinetická + vnitřní - kinetická(0) - práce| / max(práce, kinetická(0), vnitřní)
```
- Vnitřní energie (ELSE) obsahuje pružnou energii i plastickou disipaci: bilance platí i pro plasticitu.
- Neobsahuje penaltovou energii kontaktu, pružiny šroubů, Rayleighovo tlumení a numerické tlumení alpha < 0. Tlumený
  výpočet nebo výpočet s kontaktem je ukáže jako chybu bilance.
- Práce je přesná jen při jemném výstupním intervalu.

Změna hybnosti dílu se rovná impulsu sil, které na něj působí; porovnejte ji s impulsem kontaktu v `contacts`.

### Ověření
`tests/test_nonlinear_dynamic.py`:

| Případ | Veličina | Mez | Změřeno |
|---|---|---|---|
| pružná tyč 10 x 10 x 100 mm, skoková síla, proti `transient` (alpha 0, krok 5e-7 s) | vrchol posuvu konce | 1 % | 0.3 % |
| | vrchol proti dvojnásobku statické hodnoty | 3 % | |
| | perioda 4 L / c | 2 % | 1.3 % |
| | celý průběh, z vrcholu | 5 % | 3.3 % (čelo vlny) |
| | energetická bilance | 1e-3 | 2e-4 |
| blok 10 x 10 x 20 na lehkém sloupku (k = E A / L), skoková síla | vrchol 2 F / k; v T / 2 | 1 %; 1.5 % | 0.2 %; 0 % |
| | průběh F / k (1 - cos w t), z F / k | 2 % | 0.5 % |
| | se zeta = 5 %: první vrchol F / k (1 + exp(-pi zeta / sqrt(1 - zeta^2))) | 1 % | 0.2 % |
| plastická tyč (Re 250 MPa, Et = E / 100), půlsinus 1.6 x síla na mezi kluzu | kinetická + vnitřní energie = práce | 1 % | 1e-6 |
| | plastická disipace z konečného PEEQ, z vnitřní energie | 50 až 120 % | |
| krychle dopadající rychlostí 1 m/s na pevnou krychli | impuls kontaktu = změna hybnosti | 5 % | 0.1 % |
| předepjatý šroub | N začíná na F_V a končí na statické síle ve šroubu | 1e-4 | |

Dopadající krychle se odrazí se součinitelem restituce 0.91; vrchol kontaktní síly je řádu rho c v A [4].
V relaci se testuje i časový výsledek, jeho pole, křivka sondy, průběh v bodě, uložení a načtení.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (klíčová slova *DYNAMIC (ALPHA, DIRECT), *AMPLITUDE, *INITIAL CONDITIONS (TYPE=VELOCITY), *DAMPING, *TIME POINTS, *EL PRINT (TOTALS), *CONTACT PRINT). https://www.dhondt.de/ccx_2.23.pdf
2. H. M. Hilber, T. J. R. Hughes, R. L. Taylor: Improved numerical dissipation for time integration algorithms in structural dynamics. Earthquake Engineering and Structural Dynamics 5 (3), 283-292, 1977. (neověřeno)
3. A. K. Chopra: Dynamics of Structures, 4th edition. Prentice Hall, 2012 (Rayleighovo tlumení, odezva soustavy s jedním stupněm volnosti na skokovou sílu, tlumené volné kmitání). (neověřeno)
4. W. Goldsmith: Impact: The Theory and Physical Behaviour of Colliding Solids. Edward Arnold, London, 1960 (ráz pružných tyčí, kontaktní síla rho c v A). (neověřeno)

## arc_length

### Účel
Geometricky nelineární statika za limitními body: rovnovážná dráha pod úměrným zatížením lambda F. Použijte ji pro:
- proskok plochých oblouků a skořepin (modelovaných tělesy);
- změkčení;
- únosnost štíhlého dílu.

Řízení zatížením (`nonlinear_static`) v limitním bodě skončí.

Bere tělesa tet10, podpory s nulovým posuvem a jeden zatěžovací stav s uzlovým, plošným nebo objemovým zatížením. Materiál
je vždy lineárně pružný (bez plasticity). Nejsou zde kontakt, šrouby, tuhé plochy, pružiny, bodové hmoty ani změna teploty.

### Metoda
| Nastavení | Výchozí | Význam |
|---|---|---|
| `load_factor_max` | 1 | analýza skončí na tomto lambda |
| `max_displacement` | 0 | analýza skončí při tomto největším posuvu, mm; 0 = vypnuto |
| `max_steps` | 200 | analýza skončí po tomto počtu kroků |
| `initial_increment` | 0.05 | první oblouk, část lineárního řešení pro F |
| `desired_iterations` | 6 | oblouk se přizpůsobuje tomuto počtu iterací |
| `max_iterations` | 25 | více iterací = krok se opakuje s polovičním obloukem |
| `tolerance` | 1e-8 | konvergence: \|\|R\|\| <= `tolerance` \|\|F\|\| |
| `saved_states` | 50 | největší počet uložených stavů; limitní body se ukládají navíc |

Prvek: totální Lagrangeova formulace, lineární vztah mezi 2. Piolovým-Kirchhoffovým napětím S a Greenovým-Lagrangeovým
přetvořením E (St. Venant-Kirchhoff, zákon karty CalculiX `*ELASTIC` s NLGEOM) [1]. B je nelineární B z F = I + grad u:
```
f_int = int B^T S dV
K_T   = int B^T C B dV + K_sigma
```
Integruje se ve 4 Gaussových bodech tuhosti.

Zatížení: zatěžovací stav je referenční zatížení F, mrtvé zatížení na nedeformované geometrii (síla na ploše je nominální
trakce).

Délka oblouku: Crisfieldova válcová podmínka ||du||^2 = dl^2 [2].
- Prediktor: K du_t = F, dlambda = +- dl / ||du_t||. Znaménko drží směr předchozího kroku (du_prev . du_t > 0).
- Korektor: úplná Newtonova metoda se dvěma pravými stranami [R, F]. Podmínka dá pro dlambda kvadratickou rovnici. Bere se
  kořen, jehož přírůstek je nejblíž předchozímu.
- První oblouk je `initial_increment` x ||K^-1 F||. Další se násobí sqrt(`desired_iterations` / použité iterace),
  v mezích 0.25 ... 2 na krok a nejvýše 10 x první oblouk.
- Na `load_factor_max` dorovná Newtonova metoda při pevném součiniteli zatížení konečný stav přesně na tuto hodnotu.

### Proč tato volba
- Metoda délky oblouku je standardní cesta přes limitní body (Riks, Crisfield). Válcová podoba nepotřebuje měřítko mezi
  silami a posuvy.
- St. Venant-Kirchhoff je i pružný zákon CalculiX s NLGEOM. Oba programy lze porovnat na stejném modelu před limitním
  bodem.
- Za limitním bodem je tečná matice indefinitní. Rozklad přijme záporné pivoty (`Factorization(indefinite=True)`,
  float64). Změna jejich počtu značí limitní bod nebo bod bifurkace.

### Vnitřní postup
- Moduly `feab/analyses/arc_length.py`, `feab/kernel/nonlinear.py`. Vzor matice se vytvoří jednou; každá iterace doplní
  hodnoty tečné matice.
- Uložené stavy jsou „stavy“ výsledku, vždy s prvním, posledním a s limitními body.

| Výsledek | Obsah |
|---|---|
| U, reakce, rovnováha | pro každý uložený stav |
| S, von Mises | uzlový průměr středního 2. Piolova-Kirchhoffova napětí prvků, referenční osy |
| `path` | v každém kroku: součinitel zatížení, posuv sledovaného uzlu, počet záporných pivotů, největší posuv |
| `limit_points` | místní maxima a minima součinitele zatížení |

Sledovaný uzel má největší posuv v prvním tečném řešení. Napětí není Cauchyho napětí: při velkých přetvořeních se liší od
napětí z `nonlinear_static`.

### Kontroly
`ArcLengthError`:
- ne právě jeden zatěžovací stav se zatížením, změna teploty, předepsaný posuv, šrouby, tuhé plochy, pružiny nebo bodové
  hmoty;
- oblouk pod 1e-6 prvního (nekonverguje); zpráva uvede dosažený součinitel zatížení.

### Ověření
`tests/test_arc_length.py`:

| Případ | Mez | Změřeno |
|---|---|---|
| tečná matice při U = 0 proti lineární tuhosti | bitově stejná | |
| tečná matice při náhodném velkém posuvu proti centrální diferenci f_int | 1e-8 | |
| tyč v tlaku, nu = 0, protažení l: lambda = -E A l (l^2 - 1) / (2 P) v každém kroku | 1e-10 | |
| tatáž tyč: limitní bod l = 1 / sqrt 3, P = E A / (3 sqrt 3) | 1 % | |
| konzola 200 x 10 x 4, síla na konci, proti `nonlinear_static` s NLGEOM | 1e-5 | 3e-7 |

Dráha tyče pokračuje po klesající větvi se zápornými pivoty. Konec konzoly se prohne o 14 mm a posune se zpět o 0.6 mm.

### Zdroje
1. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (total Lagrangian formulation).
2. M. A. Crisfield: A fast incremental/iterative solution procedure that handles snap-through. Computers & Structures 13
   (1981) 55-62.
