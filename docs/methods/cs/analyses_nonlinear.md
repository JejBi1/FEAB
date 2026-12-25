# Analýzy: vzpěr a nelineární výpočty

Kde analýza běží a co znamená výchozí hodnota „povinné“: [analýzy: statika](analyses_statics.md).

## buckling

### Účel
Lineární vzpěr těles (tet10): součinitele kritického zatížení jednoho statického zatěžovacího stavu (referenční zatížení) a tvary vybočení.

### Metoda
(K + lambda K_G) phi = 0. K_G je geometrická (počáteční napjatostí daná) tuhost statického stavu
([vazby: base_state](links.md#base_state)):
K_G[3i + a, 3j + b] = delta_ab integrál G_i^T S G_j dV, kde G_i = grad N_i a S je napětí 3 x 3, ve 4 Gaussových bodech K [2].
S se v bodech znovu spočte z posuvů stavu: S = C (B u - alpha dT (1, 1, 1, 0, 0, 0)),
vzorec výpočtu napětí. K_G je kladná v tahu. Tlačené těleso má zápornou K_G, takže ovladač řeší
K phi = lambda B phi s B = -K_G jako B phi = nu K phi, lambda = 1/nu, největší nu první.
Sturmův počet čte inerci K + sigma K_G: počet jejích záporných pivotů je počet součinitelů zatížení v (0, sigma).

### Proč tato volba
- Společný ovladač vlastních čísel ([řešiče: arpack](solvers.md#arpack)) dokáže, že sada nejnižších součinitelů je úplná.
  Násobné dvojice (čtvercový nebo kruhový sloup) se najdou společně.
- Napětí v Gaussových bodech (ne zprůměrované napětí v uzlech) dělá K_G konzistentní s K a s teplotním přetvořením.
- Stejný postup jako `frame_buckling`, takže oba typy používají jednu znaménkovou konvenci.

### Vnitřní postup
- Nastavení: `modes` 4, `base_case` "" (název statického zatěžovacího stavu; prázdné = jediný stav).
- Role vazby `base_state` -> analýza `static` (povinná). Podpory: vlastní, nebo podpory statické analýzy, když vlastní nemá.
- Hustý LAPACK do 600 volných stupňů volnosti, jinak Lanczos nad jedním rozkladem K v rslab (posun 0, K pozitivně definitní).
- Hlásí se jen lambda > 0: násobí referenční zatížení. lambda < 0 by obrátilo zatížení.
- Tvary se normují na největší posuv uzlu 1.
- Meze: lineární (bez imperfekcí, bez plasticity), mrtvá zatížení (tlak nesleduje deformaci), předpětí je lineární statické napětí.
  Výsledek posuďte také podle normy.
- Šrouby ([spoje: bolt](connections.md#bolt)): K = T^T K T s nosníky šroubů. K_G = T^T K_G,solid T + sum N_b K_G,b,
  kde N_b je osová síla šroubu b v případu a K_G,b geometrická tuhost nosníku šroubu pro 1 N
  (`feab.analytic.frame.beam_kg`). Nastavení `include_preload` 1 (výchozí): předpětí je konstantní část stavu,
  (K + K_G,preload + lambda K_G,load) phi = 0, takže lambda násobí zatížení a předpětí zůstane F_V.
  0: samotný zatěžovací případ. `base_case` = případ předpětí: lambda násobí předpětí.
- Tuhé dosedací plochy přenášejí síly bez geometrické tuhosti (jako prvek RBE2). Když plocha nese část
  hlavního tlaku, lambda je trochu vyšší (změřeno +1,6 % s plochou dlouhou 5 mm na sloupu 200 mm).

### Kontroly
- Se šrouby: výchozí stav a analýza vzpěru musí mít stejné šrouby. K + K_G,preload není pozitivně definitní: chyba.
- Žádné hlavní napětí pod -1e-9 měřítka napětí (většího z největšího hlavního napětí a členů C eps a C alpha dT): chyba „no compression“.
- Žádný kladný součinitel: chyba. Reziduum každé dvojice (1e-8, nebo zpětná chyba 1e-12), úplnost podle Sturma.
- Základní stav musí patřit ke stejné síti a ke stejným materiálům.

### Ověření
- `tests/test_buckling.py::test_geometric_stiffness_energy_of_a_uniform_stress`: u^T K_G u lineárního pole při jednoosém napětí, rtol 1e-12.
- `tests/test_buckling.py::test_pinned_column_against_euler_and_the_repeated_pair`: kloubový sloup 10 x 10 x 400 (polovina modelu), lambda na 2 % od
  Eulera s Engesserovou korekcí na smyk (změřeno -0,8 %), dvojice x / y s 1e-3 (změřeno 1,4e-4), třetí půlvlna na 2 % (změřeno -1,0 %).
- `tests/test_buckling.py::test_fixed_free_column_against_euler`: 2 % (změřeno +0,5 %).
- `tests/test_buckling.py::test_thermal_prestress_of_a_fixed_fixed_column`: ohřátý oboustranně vetknutý sloup, 4 pi^2 EI / L^2 na 3 % (změřeno -0,7 %).
- `tests/test_buckling.py::test_sparse_path_equals_the_dense_solution`: rtol 1e-8.
- `tests/test_buckling.py::test_free_thermal_expansion_and_tension_have_no_critical_load`, `test_base_case_is_chosen_by_name`,
  `test_session_links_static_to_buckling_and_prestressed_modal`.
- `tests/test_fe_bolt_eigen.py::test_bolted_column_buckles_like_the_bonded_one_and_the_dense_reference`: viz [spoje: bolt](connections.md#bolt).

### Zdroje
1. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2. vydání. McGraw-Hill, 1961 (kapitola 2, Eulerovy pruty; oddíl 2.17, vliv posouvající síly).
2. R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt: Concepts and Applications of Finite Element Analysis, 4. vydání. Wiley, 2002 (kapitola o zpevnění napětím a vzpěru: geometrická tuhost těles). (neověřeno)
3. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (linearizovaný výpočet vzpěru). (neověřeno)
4. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.23, klíčové slovo *BUCKLE (stejný lineární výpočet vzpěru těles).

## nonlinear_static

### Účel
Nelineární statika těles (tet10): pružně-plastické materiály s izotropním, lineárním kinematickým nebo lineárním
kombinovaným zpevněním, volitelně velké deformace (NLGEOM), posloupnost kroků řízených zatížením (například zatížení, odlehčení, nové zatížení) a penaltový kontakt
mezi dvěma výběry ploch nebo na styku dvou dílů síťovaných spolu (bez tření nebo s Coulombovým třením). Řeší ji
CalculiX
([řešiče: calculix](solvers.md#calculix)). Použijte ji, když je lineární výsledek `static` nad mezí kluzu
a je potřeba plastické přetvoření, zbytkové přetvoření nebo mezní plastické zatížení.
Patří sem i hyperelastické materiály (pryž, elastomery) a Nortonovo tečení pod drženým zatížením.

### Metoda
- Materiálový zákon: podmínka plasticity von Mises, asociované tečení, izotropní, kinematické nebo kombinované zpevnění
  (níže), malé přetvoření (bez NLGEOM) nebo
  formulace velkých přetvoření v programu CalculiX (NLGEOM) [1, 2]. Křivka zpevnění je tabulka (mez kluzu, ekvivalentní
  plastické přetvoření). První plastické přetvoření je 0. Za posledním bodem napětí zůstává stálé (CalculiX `*PLASTIC` [1]).
- Bilineární křivka z polí materiálu: mez kluzu `Re`, tečný modul `plastic_Et` celkového přetvoření
  (0 = ideálně plastický). Plastický modul zpevnění je H = E Et / (E - Et) [3], tabulka je (Re, 0), (Re + H, 1).
- Tabulka z pole materiálu `plastic_curve` = [(napětí, plastické přetvoření), ...]: nahrazuje Re a plastic_Et.
- Pravidlo zpevnění (pole materiálu `plastic_hardening`) [1, 2, 3]:
  - `isotropic` (výchozí): plocha plasticity roste, její střed zůstává. Po zatížení na sigma_1 > Re začne zpětné
    plastické tečení při -sigma_1.
  - `kinematic`: lineární kinematické zpevnění. Plocha plasticity má stálý poloměr Re a její střed (zpětné napětí) se
    posouvá s plastickým přetvořením. Zpětné plastické tečení začne při sigma_1 - 2 Re (Bauschingerův jev).
  - `combined`: lineární zpevnění H rozdělené na kinematickou část b H a izotropní část (1 - b) H,
    b = `plastic_kinematic_share` (výchozí 0.5). Zpětné plastické tečení začne při sigma_1 - 2 (Re + (1 - b) H eps_p).
  - Kinematické a kombinované zpevnění potřebují lineární zpevnění: Re s plastic_Et, nebo `plastic_curve` s nejvýše dvěma body.
- Rovnovážná dráha: Newtonova-Raphsonova iterace programu CalculiX v každém přírůstku, automatické řízení přírůstku
  (počáteční, nejmenší, největší přírůstek, největší počet přírůstků) [1, 4].
- Kroky: nastavení `sequence` = "Stav*součinitel, Stav*součinitel, ..." (položka bez "*" má součinitel 1; prázdné = každý
  zatěžovací stav jednou, součinitel 1). Krok použije součinitel x (zatížení stavu, předepsané posuvy, změnu teploty stavu).
  Zatížení kroku nahradí zatížení předchozího kroku a roste lineárně s časem kroku (řízení zatížením).
  Stav (napětí, plastické přetvoření) přechází do dalšího kroku. Všechny kroky jsou v JEDNÉ úloze CalculiX.
- Předepsané hodnoty po krocích: podpory drží ve všech krocích tytéž stupně volnosti, hodnota se může měnit podle
  zatěžovacího stavu. Zatížení `remote_displacement` (výběr a bod podpory `remote_support`) nastaví hodnotu držených složek
  jejího referenčního bodu, `case_displacement` hodnotu držených složek podpory `displacement`, a to v krocích svého stavu;
  krok jde lineárně od hodnoty na konci předchozího kroku. Příklad (zdvih s momentem pružiny): remote_support hlavy drží jen
  uz; stav Hold = remote_displacement uz 0 + remote_force M0, stav Lift = remote_displacement uz 5,5 + remote_force M1,
  `sequence` "Hold*1, Lift*1". remote_force na stejném výběru a bodě působí na tentýž referenční uzel (moment nesou volná
  natočení). Tato zatížení bere jen nonlinear_static; ostatní typy je odmítnou (jedna hodnota drženého stupně volnosti pro
  všechny stavy).
- Kontakt (spojení `contact`: výběry ploch `slave`, `master`, `mu`, `stiffness`): penaltový kontakt plocha-plocha
  programu CalculiX [1, 5]. Normálový směr: lineární závislost tlak-přesah p = K g, K = `stiffness` nebo 10 x nejmenší E
  modelu na mm. Tečný směr: Coulombovo tření |tau| <= mu p se strmostí ulpění lambda = K / 100 (`*FRICTION`); mu = 0 =
  bez tření (bez karty `*FRICTION`). K a lambda jsou hodnoty z FEA Studia: tužší K dá menší přesah, ale více
  Newtonových iterací.
- Kontakt na konformní síti (spojení `contact` s `parts` = (A, B) místo `slave` a `master`): síťovač spojí dotýkající se
  díly, takže A a B sdílejí uzly svého styku. Před ostatními prvky modelu dá `feab.discrete.build` prvkům dílu B kopii
  každého uzlu styku (`feab/mesh/split.py`, stejná kopie uzlů jako u otevřeného kořene svaru). Podřízená plocha (slave) =
  plochy dílu B (kopie), řídicí plocha (master) = plochy dílu A (původní uzly). Obě strany mají na styku stejnou síť, takže
  volba podřízené strany nemění hustotu sítě.
- Třetí díl C na okraji styku (C používá také uzel styku): kopie se dělá po stranách, ne po uzlech. Kolem každého uzlu
  styku tvoří prvky strany: dva prvky jsou na jedné straně, když sdílejí plochu přes tento uzel; plochy A-B jsou
  přerušené. Strana dílu B dostane jednu kopii uzlu. Používají ji všechny díly na této straně, takže díl spojený s B
  plochou se pohybuje s B. Ostatní strany si ponechají původní uzel, takže díl spojený s A, nebo díl, který se A a B
  dotýká jen podél čáry, zůstane spojený s A. Všechny kontakty dílů se otevřou najednou; když jsou všechny strany uzlu
  stranami B, ponechá si původní uzel první strana.
- Otevřený kořen svaru (spojení `weld`, `root_contact`, výchozí true): pár stejného druhu na otevřeném kořeni každé
  dvojice dílů se svary MKP; slave = stěny připojeného dílu A na kopiích uzlů kořene, master = stěny základního dílu B
  ([spojení: weld](connections.md#weld)). Informace výsledku `weld_root_contact` tyto páry jmenuje.
- Šrouby a vazbové rovnice (FE šrouby, tuhé plochy vzdálených zatížení a podpor, držené referenční body, podpory
  v lokálních osách; `feab/backends/calculix/constraints.py`): uzly mimo síť FEAB jsou uzly ccx za sítí (rozšířené
  číslování stupňů volnosti FEAB); každý závislý stupeň volnosti u_d = součet a_k u_k + c_d je jedna `*EQUATION`
  (posun c_d = člen uzlu Z drženého na součiniteli kroku). Matice K 12 x 12 nosníku šroubu se rozloží na osový tvar
  k B B^T (k = EA/L, B = (-e, 0, e, 0)) a vlastní tvary lambda phi phi^T zbytku (5: ohyb, smyk, krut); každý tvar má
  pomocný uzel q = phi . u (`*EQUATION`) s uzemněnou pružinou lambda (SPRING1), deck tedy drží přesně 1/2 u^T K u.
  Osový tvar: SPRING2 k mezi q_a = B . u a kotevním uzlem, N = k (e . (u_b - u_a) - g), g = posuv kotvy.
- Předpětí šroubů: první krok je stav předpětí (kotvy zatížené -F_V, žádné jiné zatížení: N = F_V); každý další krok
  kotvy zamkne v dosažené poloze (`*BOUNDARY, FIXED`), síla ve šroubu pak sleduje spoj a kontaktní dvojice mezi
  sevřenými díly se může rozevřít. Úloha bez nelinearity (bez kontaktu, plasticity a NLGEOM) běží v ccx jako nezávislé
  lineární kroky od nedeformovaného stavu, proto FEAB nejprve spočte samotný krok předpětí, přečte g a kotvy drží v 0
  s ekvivalentním zatížením k g na osovém uzlu (1/2 k (q - g)^2).
- Nalisování (pole kontaktu `interference` > 0; < 0 = vůle): karta CalculiX `*CLEARANCE, MASTER, SLAVE,
  VALUE = - interference` nahradí geometrickou mezeru dvojice, plochy tedy mohou v síti ležet na sobě (jmenovité
  rozměry); přesah se vymezí v prvním kroku (náběh s časem kroku).
- Mezní zatížení (nastavení `limit_load` = 1): výstup po každém přírůstku (`FREQUENCY=1`) dá dráhu zatížení
  (info["load_path"]: celkový čas, součinitel zatížení, největší |u|); když ccx skončí, protože přírůstky už
  nekonvergují (konstrukce víc neunese), výsledkem je poslední zkonvergovaný přírůstek a info["limit_load_factor"] jeho
  součinitel zatížení (zatížení kroku nabíhá z kroku předchozího). Geometrická imperfekce (vazba `imperfection` na
  analýzu `buckling` nebo `modal` na stejné síti): uzly decku se posunou o `imperfection_amplitude` x tvar
  `imperfection_mode` normovaný na největší |phi| = 1; s NLGEOM je to nelineární vzpěr (typu GMNIA). CalculiX 2.23 nemá
  řízení délkou oblouku (Riks; klíčové slovo ve zdrojích není): dráha končí v limitním bodě.
- Zastavení bez `limit_load`: když ccx přestane konvergovat po aspoň jednom zkonvergovaném přírůstku, výsledek obsahuje
  snímky zapsané před zastavením (hotové kroky nebo časy výstupu), varování a info["stopped"]: chybu ccx, poslední
  zkonvergovaný přírůstek (krok, přírůstek, celkový čas ze souboru .sta), poslední stav každého referenčního bodu a jeho
  tečnou tuhost dRF/du v posledních přírůstcích (z historie referenčních uzlů) a výklad: tuhost, která klesne k nule nebo
  pod ni na dráze řízené posuvem, znamená limitní bod (proskok) nebo bifurkaci. Zastavení před prvním snímkem je chyba
  CcxError se stejnou diagnózou. Vlastní analýza `arc_length` sleduje dráhu přes limitní bod (jen podpory a uzlová
  zatížení, bez tuhých ploch).
- Hyperelastický materiál (pole materiálu `hyperelastic`) [1, 6]: CalculiX `*HYPERELASTIC` místo `*ELASTIC`,
  hustota energie deformace z deviatorických invariantů a objemový člen (J - 1)^2 / D1:
  `neo_hooke` W = C10 (I1 - 3); `mooney_rivlin` W = C10 (I1 - 3) + C01 (I2 - 3); `yeoh` W = C10 (I1 - 3) + C20 (I1 - 3)^2
  + C30 (I1 - 3)^3; `ogden` (N = 1) W = 2 mu / alpha^2 (l1^alpha + l2^alpha + l3^alpha - 3). Konstanty `hyper_C10`,
  `hyper_C01`, `hyper_C20`, `hyper_C30`, `hyper_mu`, `hyper_alpha`, `hyper_D1` [MPa, 1/MPa]. Moduly pro malá přetvoření:
  mu0 = 2 (C10 + C01) (Yeoh 2 C10, Ogden mu), K0 = 2 / D1, E0 = 9 K0 mu0 / (3 K0 + mu0), nu0 = (3 K0 - 2 mu0) / (2 (3 K0 + mu0))
  (`feab.model.project.hyper_initial`). Velká přetvoření: vždy NLGEOM.
- Tečení (pole materiálu `creep_A`, `creep_n`, `creep_m`; nastavení `creep_time` [s]) [1, 7]: Nortonův zákon s časovým
  zpevněním, eps_cr' = A sigma^n t^m (sigma = napětí podle von Misese v MPa, t v s), `*CREEP, LAW=NORTON`. Po každém kroku
  zatížení (*STATIC, čas kroku 1 s, bez tečení) následuje krok držení `*VISCO` o délce `creep_time` s se stejným zatížením.
  t je celkový čas úlohy (změřeno: držení po jednom kroku zatížení běží od t = 1 s do 1 + creep_time). Při stálém napětí
  eps_cr = A sigma^n (t1^(m+1) - t0^(m+1)) / (m + 1). Bez karty `*PLASTIC` bere CalculiX nulovou plochu plasticity (čisté
  tečení); s izotropní `*PLASTIC` je materiál viskoplastický.

### Proč tato volba
- Vlastník rozhodl, že CalculiX je řešič pro nelineární úlohy. FEAB nemá vlastní nelineární řešič.
- Do vstupního souboru jde diskrétní model FEAB: stejná síť, podpory a konzistentní uzlové síly jako u `static`.
  Pod mezí kluzu je výsledek roven lineárnímu statickému řešení FEAB (viz Ověření).
- Kroky řízené zatížením v jedné úloze nepotřebují soubor pro restart a zachovají plastickou historii mezi kroky.
- Třetí díl na okraji styku: kopie se řídí plochami, ne uzlem. Spojená plocha B-C musí zůstat spojená, proto C vezme
  kopii dílu B; spojená plocha A-C musí zůstat spojená, proto si C ponechá uzel dílu A. Kopie po uzlech jen pro B by
  podél okraje otevřela spojenou plochu B-C. Když je C spojený plochami s A i s B, žádné přiřazení nezachová obě spojení
  a zároveň neotevře A-B, proto FEAB model odmítne a nevybírá spojení za uživatele.
- Kinematické zpevnění dá Bauschingerův jev při obráceném nebo cyklickém zatížení (zatížení, odlehčení, opačné
  zatížení); izotropní zpevnění ho nedá. Je nabídnut jen lineární tvar: jeho výsledek z programu CalculiX byl porovnán
  s řešením v uzavřeném tvaru (viz Ověření); význam vícebodové kinematické tabulky v programu CalculiX ověřen nebyl.
- Kinematické a kombinované zpevnění běží vždy s NLGEOM. Změřeno s programem CalculiX 2.23: bez NLGEOM je výsledek
  chybný (rovnoměrně tažená tyč na 309 MPa dala 181 MPa místo bilineárních 309 MPa; dráha tah, odlehčení, tlak
  nezkonvergovala). S NLGEOM výsledek odpovídá řešení v uzavřeném tvaru. FEAB zapne NLGEOM a přidá varování; výsledek
  malých přetvoření pro tato pravidla nedá.
- Nelineární výpočet je pomalejší než `static` a jeho výsledek není superpozice stavů: když model zůstane pružný,
  použijte `static`.
- Hyperelasticita: čtyři modely, které CalculiX 2.23 má s krátkým seznamem konstant a které se fitují z jednoosé zkoušky
  (Ogden s jedním členem). D1 = 0 (nestlačitelný) je odmítnuto: CalculiX nemá hybridní (smíšený u-p) C3D10, proto se
  použije malá stlačitelnost (D1 asi 1e-3 / mu0, nu0 asi 0.4995); jednoosá zkouška níže ukazuje, že tato tyč z tet10
  nezamyká. Lineární analýzy si ponechají E a nu materiálu (rozhoduje uživatel); varování uvede E0, nu0 z konstant,
  když se E nebo nu liší o víc než 1 % nebo 0.002.
- Tečení: samostatný krok držení zachová postupně nabíhající krok zatížení pro plastické a kontaktní modely (CalculiX
  dává zatížení kroku *VISCO naráz v jeho prvním přírůstku). 1 s kroku zatížení je krátká proti obvyklým časům tečení a
  je v celkovém čase zákona; dokumentace to uvádí, aby uživatel četl t jako celkový čas.

### Vnitřní postup
- Nastavení: `sequence` "" (text), `plasticity` 1 (0 = všechny materiály pružné: jen NLGEOM), `nlgeom` 0,
  `initial_increment` 0.1, `min_increment` 1e-5, `max_increment` 1 (podíly času kroku 1),
  `max_increments` 100 na krok, `residual_tol` 1e-5 (kritérium reziduí R_n programu CalculiX; kritérium oprav je
  C_n = 100 R_n; výchozí R_n programu CalculiX je 0.005), `equilibrium_tol` 1e-4, `threads` 0 (= polovina jader CPU).
- `output_times` "" (celkové časy dalších snímků výsledků, např. "0.25, 0.5, 1.5"; krok j běží přes (j - 1, j]): zapíše se
  `*TIME POINTS, NAME=TOUT, TIME=TOTAL TIME` doplněné o konce kroků, `*NODE PRINT` a `*EL FILE` v těchto bodech. Každý snímek
  je „stav“ výsledku ('Step j: Case xf @ t = 1.5'; konce kroků mají jméno kroku); jeho zatížení pro kontrolu rovnováhy jde
  lineárně od konce předchozího kroku (tak je CalculiX rampuje, změřeno i při změně zatěžovacího stavu).
- Historie referenčních bodů: uzly REF / ROT každé tuhé plochy (vzdálené podpory a zatížení, bodové hmoty) se tisknou po
  každém přírůstku (`*NODE PRINT, NSET=NREF, FREQUENCY=1`); `info["reference_history"]` = pro každý referenční bod
  [{time, U, UR (natočení), RF, RM}].
- `rigid_faces` "auto" | "rigid_body" | "equations": tuhá plocha jako `*RIGID BODY, NSET, REF NODE, ROT NODE` (přesná při
  velkých natočeních; každý uzel plochy závisí na své dvojici ve všech třech složkách, žádný konec šroubu) nebo jako lineární
  `*EQUATION` u = u_ref + theta x r (malá natočení: chyba r (1 - cos theta)); auto = rigid_body s NLGEOM. Kontrola
  rovnováhy vynechá stupně volnosti *RIGID BODY a jejích referenčních uzlů.
- Materiál je pružně-plastický, když je `plasticity` 1 a má `plastic_curve` nebo Re > 0. Ostatní materiály zůstanou pružné.
- Pole materiálu pro pravidlo zpevnění: `plastic_hardening` "isotropic" | "kinematic" | "combined" (výchozí
  "isotropic"), `plastic_kinematic_share` 0.5 (0 až 1, jen pro "combined").
- Modul `feab/backends/calculix/nonlinear.py` zapíše vstupní soubor: uzly, prvky C3D10 a materiály lineárního vstupu,
  `*PLASTIC, HARDENING=ISOTROPIC` s tabulkou zpevnění, `*PLASTIC, HARDENING=KINEMATIC` se stejnou tabulkou, nebo
  `*PLASTIC, HARDENING=COMBINED` s kinematickou částí (Re, 0), (Re + b H e1, e1) a za ní `*CYCLIC HARDENING`
  s izotropní částí (Re, 0), (Re + (1 - b) H e1, e1) (e1 = poslední plastické přetvoření tabulky; tento význam obou
  tabulek v programu CalculiX byl změřen proti řešení v uzavřeném tvaru). Funkce `hardening_cards` vytvoří tyto tabulky,
  funkce `needs_nlgeom` řekne, kdy je NLGEOM vynucen (`info["nlgeom_forced"]` a varování). Pak pro každý krok `*STEP, INC=n[, NLGEOM]`, `*STATIC` (počáteční přírůstek, 1, nejmenší,
  největší), `*CONTROLS, PARAMETERS=FIELD`, `*BOUNDARY` (předepsané hodnoty x součinitel), `*CLOAD` (uzlové síly FEAB
  x součinitel), `*TEMPERATURE` (x součinitel), od druhého kroku OP=NEW. Výstup jen na konci každého kroku (FREQUENCY=99999):
  `*NODE PRINT` U, RF a `*EL FILE` S, PEEQ.
- CalculiX běží v dočasné pracovní složce (proměnná prostředí FEAB_CCX_WORKDIR, jinak dočasná složka systému).
  Složka se po výpočtu smaže.
- Výsledky (`NonlinearResults` = `StaticResults` + `peeq`): jeden výsledný "stav" na krok, název "Step j: Case xf".
  U a RF ze souboru .dat (7 platných číslic), uzlová S a PEEQ ze souboru .frd (6 platných číslic, extrapolace z Gaussových
  bodů a průměr přes prvky programu CalculiX). Reakce = RF - F na stupních volnosti podpory.
  `info`: kroky (stav, součinitel), přírůstky, Newtonovy iterace a zkrácení přírůstku v každém kroku (ze souboru .sta),
  tabulky zpevnění (`plastic_materials`) a pravidla zpevnění s tabulkami karet (`hardening`), verze a čas programu
  CalculiX, varování programu CalculiX.
- Rozdíly proti `static`: napětí jsou uzlové hodnoty programu CalculiX (ne výpočet napětí FEAB), výsledek kroku je stav
  na konci kroku, není zde výpočet teplotního přetvoření vlastním řešičem.
- Výstup kontaktu (`NonlinearResults.contact`, uzlová pole podřízených uzlů v každém kroku, jinde 0): `contact_pressure`
  (CPRESS), `contact_opening` (COPEN programu CalculiX: záporné = přesah), `contact_slip` (|CSLIP|), `contact_shear`
  (|CSHEAR|), `contact_status` (0 otevřeno, 1 klouže nebo uzavřeno bez tření, 2 ulpívá; klouže = |tau| >= (1 - 1e-3) mu p, mu dvojice, ke které uzel patří).
  Síla každé dvojice na konci každého kroku je `info["contacts"][i]["forces"]` z `*CONTACT PRINT` CF (síla na
  podřízené ploše, její normálová a tečná část vůči střední normále podřízené plochy). Síla CF je přesná; integrál
  uzlového tlaku se nepoužívá.
- Kontakt výběry: dvě plochy nesmí sdílet uzly sítě (společný uzel je spojený styk). Kontakt dílů (`parts`): rozdělení
  styku (níže). Plochy styku konformní sítě nejdou vybrat (výběr bere jen vnější plochy), proto tuto dvojici výběry dát
  nelze. V jiném typu analýzy je kontakt odmítnut.
- Rozdělená síť: kopie jsou uzly n + i (n = uzly sítě; původní uzel dají `info["open_root"]["original_of_extra"]` a
  `node_alias`). Výsledky jsou na rozdělené síti: původní uzel styku ukazuje stranu A, jeho kopie stranu B. Uzlové hodnoty
  analýzy bez rozdělení (například teploty) jdou na kopie přes `on_mesh` (kopie dostane hodnotu svého původního uzlu).
  `info["open_root"]["pairs"]` má jeden záznam na kontakt (díly, kopírovaná strana, plochy, plocha styku, kopírované uzly).
- Kořeny svarů a kontakty se skládají: jedno volání `split.duplicate` vezme kopie uzlů všech otevřených kořenů a všech
  kontaktů dílů. Svar a kontakt na stejné dvojici dílů jsou odmítnuty (otevřely by stejný styk). Otevřený kořen svaru
  nikdy nekopíruje uzel třetího dílu, proto jsou kopie různých dvojic dílů disjunktní.
- Třetí díly (`feab_plugins/contact.py`, funkce `node_sides`): strany jsou souvislé komponenty grafu, jehož vrcholy jsou
  dvojice (prvek, uzel styku) a jehož hrany spojují dva prvky každé nepřerušené plochy v každém uzlu styku této plochy.
  Kopie, kterou používá více dílů, je jeden řádek `split_alias` / `split_part` a jeden řádek (kopie, díl) na každý další
  díl v `split_share`. Plocha mezi dvěma díly, které na ní používají stejné uzly (spojená plocha B-C), dostane kopie.
  `info["open_root"]["pairs"][i]["copy_shared_with"]` uvádí díly, které používají kopie dílu B.
- Zatím ne: teplotní roztažnost a setrvačnost šroubů a tuhých ploch (odmítnuto), plošné pružiny a bodové hmoty (odmítnuto),
  kinematické nebo kombinované zpevnění s vícebodovou křivkou (odmítnuto), kinematické nebo kombinované zpevnění bez
  NLGEOM (NLGEOM se zapne), nelineární kinematické zpevnění (Armstrong-Frederick), sledující zatížení,
  řízení délkou oblouku (CalculiX 2.23 nemá metodu Riks). Zatížení nad mezním zatížením se zastaví chybou programu
  CalculiX "increment size smaller than minimum": výsledkem jsou snímky před ní a diagnóza info["stopped"].
- Nastavení tečení: `creep_time` 0 (s; 0 = bez kroků držení), `creep_tol` 1e-5 (CETOL karty `*VISCO`: dovolená chyba
  přetvoření tečením v přírůstku), `creep_max_increment` 0.01 (největší přírůstek jako podíl creep_time; počáteční přírůstek
  je min(initial_increment, creep_max_increment) x creep_time, INC = max(max_increments, 2 / creep_max_increment)).
- Karty hyperelasticity a tečení: `nonlinear.material_cards` (pořadí datového řádku podle manuálu: NEO HOOKE C10, D1;
  MOONEY-RIVLIN C10, C01, D1; YEOH C10, C20, C30, D1, D2, D3 s D2 = D3 = 0; OGDEN, N=1 mu1, alpha1, D1; NORTON A, n, m).
  `deck.material_card` pro hyperelastický materiál nepíše `*ELASTIC`. Hyperelastický materiál není nikdy plastický (Re
  se v této analýze nepoužije).
- Výsledky tečení: `NonlinearResults.ceeq` (n, kroky) = blok `PE` souboru .frd na konci kroku držení, pole "CEEQ [-]" v
  prohlížeči (`results_api.describe`). CalculiX má jedno ekvivalentní nepružné přetvoření (jeho výstup CEEQ je PEEQ):
  model s tečením bez plasticity má `peeq` None; s obojím jsou PEEQ a CEEQ totéž pole (info["inelastic_note"]).
  info["steps"][j]["time_s"] = celkový čas na konci kroku j; info["hyperelastic"], info["creep"] uvádějí modely;
  seznam přírůstků má dva záznamy na krok (zatížení, držení).

### Kontroly
- Výpočet CalculiX skončí chybou s koncem svého protokolu, když návratový kód není 0, když výstup obsahuje `*ERROR`
  nebo když chybí "Job finished". Výpočet
  bez jediného zkonvergovaného přírůstku dá chybu. Po aspoň jednom obsahuje výsledek zkonvergované stavy a varování (viz Metoda).
- Každý krok musí mít blok U, RF a S v čase konce kroku.
- Rovnováha: reziduum RF - F na volných stupních volnosti, vztažené k součtu |F| + součtu |reakcí|, musí být <= `equilibrium_tol`.
  Každý krok se posuzuje nejméně na měřítku zatížení největšího kroku (odlehčený krok má jen reziduum Newtonovy iterace
  a zaokrouhlení). Mez není zaokrouhlení: Newtonova iterace končí podle svého kritéria reziduí.
- Tabulka zpevnění: první plastické přetvoření 0, plastická přetvoření rostou, napětí kladná a neklesají; `plastic_Et` < E.
- `plastic_hardening` je jedno ze tří pravidel (schéma a zápis vstupu); kinematické a kombinované zpevnění s tabulkou
  o více než dvou bodech: chyba před výpočtem; `plastic_kinematic_share` mezi 0 a 1. Zápis vstupu odmítne
  kinematické nebo kombinované zpevnění bez NLGEOM.
- Přírůstky: 0 < min_increment <= initial_increment <= max_increment <= 1, max_increments >= 1, 0 < residual_tol < 0.1.
- Materiál se zpevněním bez bloku PEEQ ve výstupu dá varování. Kontakt bez bloku CONTACT dá varování.
- Kontaktní plochy se společnými uzly nebo kontakt v jiném typu analýzy: chyba před výpočtem.
- Kontakt dílů: díly musí sdílet plochy sítě; jeden kontakt na dvojici dílů; žádný svar na stejné dvojici; třetí díl
  spojený plochami s A i s B podél okraje styku je odmítnut (A a B jsou pak v těchto uzlech jedna strana, takže žádná
  kopie styk neotevře; zpráva uvádí třetí díly); díl se dvěma oddělenými stranami v jednom uzlu (díl, který se dotýká
  sám sebe) je odmítnut; `parts` a výběry nejsou zadány spolu. Chyba před výpočtem.
- Hyperelasticita (schéma): konstanty modelu jsou zadané (ne 0), D1 > 0, izotropní model, bez tečení, mu0 > 0 a mu alpha > 0
  (Ogden). Zápis decku odmítne hyperelastický materiál bez NLGEOM (analýza ho zapne).
- Tečení: m > -1 (schéma); tečení s kinematickým nebo kombinovaným zpevněním a tečení s režimem mezního zatížení jsou
  odmítnuty; creep_time >= 0, 0 < creep_tol < 1, 0 < creep_max_increment <= 1. Materiál s tečením při creep_time 0 nebo
  creep_time > 0 bez materiálu s tečením dá varování.

### Ověření
`tests/test_nonlinear_static.py` s programem `ccx_spooles.exe` z FEA Studia (CalculiX 2.23), strukturované sítě tet10:
- tyč 10 x 10 x 100 mm v jednoosém tahu, E 210 000 MPa, Re 250 MPa, Et 2100 MPa, sigma 300 MPa a pak odlehčení:
  přetvoření 0.025 = Re/E + (sigma - Re)/Et (změřeno 0.025, rel. chyba < 1e-6), zbytkové přetvoření (sigma - Re)/H = 0.0235714
  (změřeno 0.02357143, < 1e-6), napětí 300 MPa (změřeno 299.997: 6 číslic souboru .frd), PEEQ 0.0235712 (rel. 1e-5),
  žádné zbytkové napětí, reakce 30 000 N, rovnováha 2e-13; 0.65 s;
- ideálně plastická tyč zatížená na 260 MPa > Re: CalculiX nezkonverguje (mezní zatížení je mez kluzu);
- konzola 10 x 10 x 100 mm pod mezí kluzu: U rovné lineárnímu statickému řešení FEAB do 1e-6 (vztaženo k největšímu
  posuvu), von Mises do 1e-4, reakce do 1e-3 N (7 číslic RF v souboru .dat);
- cesta přes relaci (materiál `plastic_curve`, výpočet `nonlinear_static`, posloupnost "Pull*1, Pull*0"): zbytkové plastické
  přetvoření 0.025 do 2e-5;
- stejná tyč s NLGEOM: Cauchyho napětí (308.614 MPa) krát deformovaný průřez je síla 30 000 N do 1e-4
  (změřeno 29 999.7: 6 číslic souboru .frd), PEEQ = (sigma - Re) / H při skutečném napětí do 1e-4;
- cesta přes relaci se dvěma kvádry, `add_connection(kind='contact')` a výpočetním procesem: kontaktní tlak do 1e-3;
- (pomalý) tříbodový ohyb, poloviční model úzkého nosníku 4 x 12 mm, rozpětí 2 x 120 mm, ideálně plastický: poslední
  zkonvergovaný součinitel zatížení je 1.59 x zatížení na mezi kluzu (1.56 se sítí 2 x 8 x 40). Nosníková teorie M_p = 1.5 M_e [3]
  je limita úzkého nosníku; 3D model má u zatížení příčná napětí. Nosník 10 x 10 mm s rovinou symetrie dal 1.6 až 1.8
  (široký průřez se blíží hodnotě rovinné deformace 1.5 x 2/sqrt(3) = 1.73); 5.4 s.
- dvě krychle 10 mm síťované odděleně (2 x 2 x 2 a 3 x 3 x 2), bez tření, posuvné podpory, sevření 0.01 mm:
  p = D / (2 h / E + 1 / K) = 104.4776 MPa; síla dvojice / plocha do 1e-5 (změřeno 104.4777), reakce podpory do 1e-5,
  uzlový CPRESS do 1e-3 (změřeno 104.452), COPEN = -p / K do 1e-3, rovnováha < 1e-6; 1.1 s;
- stejné krychle, horní plocha posunutá o 0.2 mm do strany a o 0.01 mm dolů, mu 0.3: síla dvojice má |F_t| / F_n = 0.3
  do 1e-4 (změřeno 0.30000: plató tření mu N), všechny uzavřené podřízené uzly kloužou, poměr reakcí v globálních osách
  je 0.2991 (podřízená plocha se natočí o 8e-4 rad: CalculiX počítá kontakt v deformované poloze); 1.7 s;
- tytéž krychle jako JEDNA konformní síť 3 x 3 x 4 (společné uzly v z = 10), kontakt dílů (Lower, Upper): 49
  kopírovaných uzlů, 18 podřízených a 18 řídicích ploch v z = 10. Stlačení jako výše: síla dvojice 10 447.77 N proti
  p A = 10 447.76 N (rel. 1e-6), shodné s týmiž krychlemi síťovanými odděleně (každá 3 x 3 x 2) na zaokrouhlení (síla
  dvojice, reakce a posuvy všech uzlů přiřazených podle polohy a dílu, rel. rozdíl < 1e-6, změřeno 0), tlak je na kopiích
  (strana B), rovnováha 1e-11; 3.2 s. Klouzání jako výše: |F_t| / F_n = 0.3000004, shodné s odděleně síťovanými
  krychlemi; 4.0 s. Spojený model (static, bez kontaktu) téže sítě se nerozdělí (stejné pole uzlů);
- `tests/test_contact_third_part.py`: krychle 10 mm na jedné konformní síti tet10 (prvky 5 mm), posuvné podpory bez
  tření, kontakt dílů (A, B). Na sobě A / B / C (C spojený s B), 5000 N na C: síla dvojice = F do 1e-6 (změřeno 0),
  reakce = F (3e-12), uzlový tlak 49.9938 MPa proti p = F / A = 50 MPa (1.2e-4), rovnováha 5e-8.
  C vedle B (spojený s B, A se dotýká jen podél okraje styku), 4000 N na B a 1000 N na C: C a B používají stejných 5 kopií
  na čáře okraje, A si ponechá původní uzly; síla dvojice a reakce = 5000 N (2e-8), rovnováha 4e-8.
  Styk tvaru T, C vedle A (spojený s A, B se dotýká podél okraje): C a A sdílejí původní uzly, B má kopie; síla dvojice
  a reakce = 4000 N (3e-8), rovnováha 6e-8. Sdílení uzlů je ověřeno prvek po prvku (`node_alias` vrátí každý prvek
  rozdělené sítě na nerozdělenou síť). Odmítnuto: C spojený s A i B (zpráva uvádí 'C'), blok 2 x 2 A, B, C, D s jedním
  kontaktem A-B (uvádí 'C', 'D'); dva kontakty A-B a C-D na tomto bloku otevřou roh.
- Zápis vstupu (i karty kontaktu a čísla ploch C3D10), tabulky zpevnění, posloupnost kroků, čtení souboru .sta
  a soubor výsledků bez programu ccx.

`tests/test_nonlinear_kinematic.py` (kinematické a kombinované zpevnění), stejná tyč 10 x 10 x 100 mm (síť 1 x 1 x 4),
E 210 000 MPa, Et 21 000 MPa (H = 23 333 MPa), dráha řízená silou sigma_1, 0, -0.5 sigma_1, -0.75 sigma_1, -sigma_1.
Reference: řešení lineárního zpevnění pro malá přetvoření v uzavřeném tvaru [3] (střed plochy plasticity a, poloměr R:
úsek zatížení, který opustí plochu, dá dp = (|sigma - a| - R) / H, a se posune o Hk dp, R vzroste o Hi dp):
- zmenšený materiál Re 0.025 MPa, sigma_1 0.0309 MPa (přetvoření 4e-7, proto jsou členy velkých přetvoření
  vynuceného NLGEOM asi 1e-6): kinematické přetvoření na konci každého kroku do 1.3e-6 největšího přetvoření, PEEQ do
  1e-5, napětí do 1e-5 (6 číslic souboru .frd), rovnováha 1e-8; izotropní (bez NLGEOM) přetvoření do 1e-7, PEEQ do
  8e-6; kombinované b = 0.5 přetvoření do 1.4e-6, PEEQ do 8e-6; každý asi 4 až 7 s;
- Bauschingerův jev, kinematické: krok na -0.5 sigma_1 je pružný, začátek zpětného plastického tečení z naměřeného
  plastického přetvoření kroku na -0.75 sigma_1 je -0.01909999 MPa proti sigma_1 - 2 Re = -0.0191 MPa (rel. 5e-7).
  Izotropní: žádné nové plastické přetvoření až do -sigma_1;
- inženýrské měřítko Re 250 MPa, sigma_1 309 MPa, kinematické: řešení malých přetvoření v uzavřeném tvaru platí do
  1.3e-2 největšího přetvoření (přetvoření 4e-3: členy velkých přetvoření NLGEOM), Cauchyho napětí krát deformovaný
  průřez je síla na konci každého kroku do 3e-5 (změřeno 30 899.7 N proti 30 900 N);
- stejný vstup bez NLGEOM (test `test_small_strain_kinematic_hardening_of_calculix_is_wrong`): přetvoření není
  bilineární hodnota (nebo výpočet nezkonverguje): to je důvod vynuceného NLGEOM;
- cesta přes relaci (`add_material(plastic_hardening='kinematic')`, posloupnost "Pull*1, Pull*-1"): PEEQ do 2e-5;
- karty zpevnění tří pravidel, odmítnutí a karty vstupu bez programu ccx.
- `tests/test_nonlinear_static.py::test_interference_fit_of_two_blocks_carries_the_same_pressure_as_the_closure`:
  přesah D dá tlak sevření D, p = D / (2 h / E + 1 / K), na 1e-4; vůle ponechá plochy otevřené.
- `test_rigid_remote_force_and_remote_support_in_calculix_equal_the_own_static`: tuhá vzdálená síla s momentem nahoře,
  tuhá vzdálená podpora s předepsaným pootočením dole: U shodné s vlastní statikou FEAB na 2e-6.
- `test_preloaded_bolt_in_calculix_equals_the_own_static_of_a_bonded_joint`: dvě spojené desky 40 x 40 x 10, M10,
  F_V = 10 kN, F_A = 4 kN (lineární cesta: úloha předpětí, zatížení k g): N = F_V na 1e-6, N pod F_A = F_V + Phi F_A
  ze `static` na 1e-6, U = superpozice stavů statiky na 2e-6, prodloužení g na 1e-5.
- `test_preloaded_bolted_joint_with_contact_separates`: desky sítěné zvlášť s kontaktem: předpětí N = kontaktní síla =
  F_V (1e-5); pod F_A F_šroub - F_kontakt = F_A (1e-5) a F_V < F_šroub < F_V + 0,1 F_A; pod 3 F_A je spoj rozevřený,
  kontaktní síla 0 a F_šroub = 3 F_A (1e-5); rovnováha 1e-5.
- `test_limit_load_mode_returns_the_collapse_load_factor_and_the_load_path`: kolaps nosníku ve tříbodovém ohybu při
  1,50 ... 1,62 x mez pružnosti (teorie nosníků 1,5), dráha zatížení k němu stoupá.
- `test_imperfection_from_the_buckling_mode_is_amplified_by_one_over_one_minus_p_over_pcr`: konzolový sloup při
  P = Pcr / 2 s imperfekcí e0 x první tvar vzpěru se prohne o e0 navíc (na 8 %).
`tests/test_hyperelastic_creep.py` (tyč 10 x 10 x 100 mm, 1 x 1 x 4 tet10, posuvné podpory na třech plochách, síla na
koncové ploše; reference: nestlačitelný jednoosý tah, P = dW/dlambda):
- nominální napětí P = 1 MPa, D1 = 0.002 (K0 = 1000 mu0): neo-Hooke C10 0.5: lambda 1.46591, P(lambda) = 1.00055;
  Mooney-Rivlin C10 0.3, C01 0.2 (P = 2 (lambda - lambda^-2)(C10 + C01 / lambda)): lambda 1.57476, P 1.00048; Yeoh C10 0.5,
  C20 -0.02, C30 0.005: lambda 1.48852, P 1.00052; Ogden mu 1, alpha 3: lambda 1.39221, P 1.00067 (tolerance 1 %; zbytek
  je stlačitelnost); Cauchyho napětí / (lambda P) 0.9995; rovnoměrné protažení koncové plochy; 0.4 až 0.5 s každý;
- Nortonovo tečení, A 1e-12, n 3, m 0, sigma 100 MPa, dva kroky "Pull*1, Pull*0.5" s creep_time 1000 s: CEEQ = A sigma^n T
  = 1e-3 a 1e-3 + A (sigma / 2)^n T, změřeno rel. -1e-5 a -9e-6 (6 číslic .frd), přetvoření sigma / E + CEEQ, časy konců
  1001 s a 2002 s, rovnováha 8e-8; 1.1 s;
- časové zpevnění m = -0.2, T = 1000 s: A sigma^n ((1 + T)^0.8 - 1) / 0.8 = 3.1299e-4, změřeno 3.1016e-4 (-0.9 %, časová
  integrace programu CalculiX s výchozími přírůstky; m = -0.5 dalo -2 % při největším přírůstku 0.01 T a -0.4 % při 0.001 T);
  2.2 s;
- karty a kroky decku, časy konců kroků, odmítnutí schématem, odmítnutí analýzou, CEEQ přes uložení / načtení a
  `describe`, moduly pro malá přetvoření.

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
Nelineární dynamika těles (tet10 nebo hex20 / wedge15): pád, ráz, krátký přetěžovací impuls nebo průběh zatížení, při
kterém díl zplastizuje, otevře nebo zavře kontakt nebo se velmi natočí. Řeší ji CalculiX implicitní přímou integrací
v čase ([řešiče: calculix](solvers.md#calculix)) se vším, co umí `nonlinear_static`: pružně-plastické materiály (i
s teplotními tabulkami), hyperelastické materiály, velké deformace (NLGEOM), penaltové kontaktní dvojice s třením,
podpory jen v tlaku, MKP šrouby. Když model zůstává lineární, použijte vlastní analýzu `transient`: je rychlejší a
uchovává každý časový krok.

### Metoda
- Integrace v čase: alfa metoda Hilbera, Hughese a Taylora (HHT) v CalculiX `*DYNAMIC` [1, 2]: Newmark s
  beta = (1 - alfa)^2 / 4, gama = 1/2 - alfa, alfa v [-1/3, 0] (nastavení `alpha`, výchozí -0,05 = výchozí hodnota
  CalculiX). alfa = 0 je lichoběžníkové pravidlo (bez numerického tlumení, energie lineárního netlumeného modelu se
  zachová); alfa < 0 tlumí nejvyšší frekvence (šum sítě při kontaktu). Implicitní: stabilní pro libovolný krok, krok
  se volí podle přesnosti.
- Přírůstky: automatické (výchozí; CalculiX přírůstek zkrátí, když Newtonovy iterace nekonvergují, mezi
  `min_increment` a `max_increment`, výchozí time_step / 1000 a time_step) nebo pevné (`fixed_increments` = 1,
  `*DYNAMIC, DIRECT`: každý přírůstek = `time_step`, bez zkracování; pro hladkou úlohu bez kontaktu).
- V každém přírůstku Newtonova iterace CalculiX na nelineárních pohybových rovnicích; reziduální kritérium
  `residual_tol` (`*CONTROLS`) jako v `nonlinear_static`.
- Materiály, kontakt, šrouby: modelová část vstupního souboru `nonlinear_static` (tentýž zapisovač,
  `nonlinear.model_part`): viz [nonlinear_static](#nonlinear_static). Tečení se vynechá (poznámka).
- Hmota: konzistentní matice hmotnosti CalculiX z hustot materiálů (každý materiál ji potřebuje).
- Tlumení: Rayleighovo C = `rayleigh_a` M + `rayleigh_b` K (`*DAMPING, ALPHA, BETA` v každém materiálu) [3]; pro tvar
  s kruhovou frekvencí w je poměrný útlum zeta = a / (2 w) + b w / 2. Při plasticitě tlumí i plastická disipace.
- Zatížení v čase: zatížení bez křivky působí plnou hodnotou od t = 0 (skok). Zatížení s `curve` (časové křivky
  zatížení analýzy `transient`: table, ramp, sine, half_sine) působí jako a(t) krát svoje hodnota: křivka jde do
  vstupního souboru jako tabulka `*AMPLITUDE` v čase kroku, lineárně mezi body (přesně pro tabulku a rampu; sinus a
  půlsinus se vzorkují 64 body na periodu nebo impuls, největší chyba 1 - cos(pi / 64) = 0,12 %). CalculiX drží v kroku
  JEDEN `*CLOAD` na uzel a směr, takže stupeň volnosti zatížený několika vektory s různými křivkami dostane vlastní
  amplitudu: součet jejich tabulek na sjednocení jejich časů (přesně, tabulky jsou mezi body lineární). Tíže = zatížení
  `acceleration` (s křivkou nebo bez ní).
- Počáteční rychlost: zatížení `initial_velocity` zatěžovacího stavu (rychlost v uzlů dílů nebo výběru; přijímá ji jen
  tento typ analýzy) -> `*INITIAL CONDITIONS, TYPE=VELOCITY`. Jinak těleso začíná nedeformované v klidu. Předepsané
  posuvy a změna teploty stavu působí od t = 0.
- Předepjaté MKP šrouby: nejdřív krok `*STATIC` jen s předpětím; jeho konec je stav v t = 0; v dynamickém kroku zůstává
  prodloužení šroubu zamčené (jako v `nonlinear_static`). Nosníky šroubů jsou pružiny bez hmoty. Síly ve šroubech
  v každém snímku (info["bolts"]) se počítají z posuvů koncových uzlů nosníků. Ty ccx zapisuje jen do .dat
  (`*NODE PRINT` přidaných uzlů), protože .frd vynechává uzly, které nepatří žádnému prvku.

### Proč tato volba
- CalculiX už obsahuje materiálové modely a kontakt `nonlinear_static`, změřené a ověřené tam; dynamický krok přidává
  jen setrvačnost a integraci v čase. Jeden zapisovač pro obě analýzy je drží stejné.
- Implicitní, ne explicitní: časový krok se řídí přesností odezvy (zlomek periody, o kterou jde, doba kontaktu), ne
  mezí stability nejmenšího prvku; ráz trvající několik mikrosekund i pomalý průběh zatížení v sekundách řeší tatáž
  analýza.
- HHT s malým záporným alfa: přesnost druhého řádu, bezpodmínečná stabilita pro lineární úlohy a útlum
  vysokofrekvenčního šumu zavírajícího se kontaktu, který lichoběžníkové pravidlo ponechá.
- Reakce podpory = RF - zatížení, které působí přímo na držené uzly.
- Energie a reakce pocházejí z CalculiX (`ELSE`, `ELKE`, `RF`), práce zatížení a hybnost z FEAB: jejich bilance je
  nezávislá kontrola každého výpočtu.

### Vnitřní postup
1. `feab.discrete.build` vytvoří tentýž DiscreteModel jako pro `transient`: konzistentní uzlová zatížení, jejich časové
   křivky (`F_step`, `curve_F`), podpory, kontaktní dvojice, šrouby; `initial_velocity` jde do info["excitation"].
2. `feab/analyses/nonlinear_dynamic.py`: kontrola nastavení (celý počet kroků při pevných přírůstcích, výstupní
   interval jako celý počet kroků), materiálové modely z `nonlinear_static.material_models`, křivky převedené na
   tabulky amplitud (`amplitude_table`).
3. `feab/backends/calculix/dynamic.py` zapíše JEDNU úlohu ccx na zatěžovací stav: modelovou část z `nonlinear.model_part`
   (s `*DAMPING`), `*ELSET EALL` (všechny objemové prvky), `*NSET NSUP` (podepřené uzly), `*INITIAL CONDITIONS,
   TYPE=VELOCITY`, tabulky `*AMPLITUDE`, krok předpětí, když jsou šrouby předepjaté, a dynamický krok: `*STEP,
   INC=max_increments[, NLGEOM]`, `*DYNAMIC, ALPHA=alpha[, DIRECT]`, `*CONTROLS`, `*BOUNDARY`, `*CLOAD` (jeden řádek na
   stupeň volnosti, viz Metoda), `*TEMPERATURE`, karty šroubů.
4. Výstup: ve výstupních časech (`output_interval`; automatické přírůstky: `*TIME POINTS`, CalculiX pak ukončí přírůstek
   v každém bodě; pevné přírůstky: `FREQUENCY` = interval / time_step, CalculiX odmítá TIME POINTS s DIRECT; 0 = každý
   přírůstek). Frekvence nebo časové body CalculiX platí pro všechny výstupní požadavky kroku: `*NODE FILE` U, V,
   `*EL FILE` S [, PEEQ], `*CONTACT FILE` CDIS, CSTR (.frd), `*NODE PRINT` RF uzlů NSUP, `*EL PRINT, TOTALS=ONLY` ELSE,
   ELKE množiny EALL, `*CONTACT PRINT` CF (.dat).
5. Čtení: snímky = t = 0 (klid s počáteční rychlostí, nebo konec kroku předpětí) + každý výstupní čas; U, V, S, PEEQ,
   kontaktní pole v každém snímku, energie, reakce každé podpory a síly dvojic v každém snímku. Výpočet, který se
   zastaví (nekonverguje), ponechá snímky do zastavení s varováním; stavy se zkrátí na společné snímky.
6. Výsledky `NonlinearDynamicResults` = výsledky `transient` (U, von Mises, největší |u| ve snímku) + S, V, PEEQ a
   kontaktní pole; okno je ukazuje jako časový výsledek (animace přes snímky, sondy, průběh v bodě). Křivky sond
   pocházejí ze snímků (zrychlení = centrální diference rychlosti sondy).
7. info: `energy` pro každý stav (kinetická, vnitřní, práce zatížení lichoběžníkovým pravidlem přes snímky, bilance),
   `momentum_Ns` (řádkové součty konzistentní matice hmotnosti x V: pro hybnost přesné), `reactions_N`, `contacts` (síla,
   normálová síla a impuls každé dvojice), `increments` (přírůstky, Newtonovy iterace, zkrácení).

### Kontroly
- Nastavení: end_time, time_step > 0, time_step <= end_time; pevné přírůstky potřebují celý počet kroků a výstupní
  interval jako celý počet kroků; alfa v [-1/3, 0]; Rayleighovy koeficienty >= 0; hustota každého materiálu; podpora,
  podpora jen v tlaku nebo počáteční rychlost.
- Odmítnuto: průběh zrychlení základny, změny teploty v čase (křivka nebo průběh přechodové tepelné analýzy),
  počáteční rychlost s předepjatými šrouby, setrvačnost hmot šroubů při zrychlení.
- Energetická bilance každého stavu: balance_error = max |kinetická + vnitřní - kinetická(0) - práce| / max(práce,
  kinetická(0), vnitřní). Vnitřní energie CalculiX (ELSE) obsahuje pružnou energii i plastickou disipaci, takže bilance
  platí i pro plasticitu; neobsahuje penaltovou energii kontaktu, pružiny šroubů, Rayleighovo tlumení a numerické
  tlumení alfa < 0 (tlumený výpočet nebo výpočet s kontaktem je ukáže jako chybu bilance). Práce je přesná jen při
  jemném výstupním intervalu.
- Změna hybnosti dílu se rovná impulsu sil, které na něj působí (impuls kontaktu v info["contacts"]).
- Varování CalculiX a zastavení před koncovým časem jsou ve varováních výsledku.

### Ověření
`tests/test_nonlinear_dynamic.py`:
- Pružná tyč 10 x 10 x 100 mm (posuvné podpory) se skokovou silou na volném konci proti vlastní analýze `transient`
  (obě alfa 0, týž krok 5e-7 s): vrchol posuvu konce do 1 % od `transient` a do 3 % od dvojnásobku statické hodnoty,
  perioda 4 L / c do 2 % (změřeno 0,3 % a 1,3 %), celý průběh do 5 % vrcholu (změřeno 3,3 %: čelo vlny skokového
  zatížení), energetická bilance pod 1e-3 (změřeno 2e-4).
- Hmota na pružině: těžký tuhý blok 10 x 10 x 20 na lehkém ocelovém sloupku (nu = 0, k = E A / L); skoková síla: vrchol
  2 F / k v T / 2 do 1 % / 1,5 % (změřeno 0,2 % / 0 %), průběh F / k (1 - cos w t) do 2 % F / k (změřeno 0,5 %); s
  Rayleighovým C = a M, zeta = 5 %: první vrchol F / k (1 + exp(-pi zeta / sqrt(1 - zeta^2))) do 1 % (změřeno 0,2 %).
- Pružně-plastická tyč (Re 250 MPa, Et = E / 100) s půlsinusovým impulsem 1,6 x síla na mezi kluzu: PEEQ po impulsu
  zůstává, kinetická + vnitřní energie = práce síly do 1 % (změřeno 1e-6), plastická disipace odhadnutá z konečného
  PEEQ je 50 až 120 % vnitřní energie.
- Krychle dopadající rychlostí 1 m/s na vetknutou krychli přes kontaktní dvojici bez tření: impuls kontaktní síly na
  horní krychli = změna její hybnosti do 5 % (změřeno 0,1 %), odrazí se (součinitel restituce 0,91), vrchol kontaktní
  síly je řádu rho c v A.
- Přes relaci: časový výsledek (ResultView "transient", animace "time"), pole snímků (S, V, hlavní napětí), křivka
  sondy přes výstupní časy, průběh v bodě, uložení a načtení.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (klíčová slova *DYNAMIC (ALPHA, DIRECT), *AMPLITUDE, *INITIAL CONDITIONS (TYPE=VELOCITY), *DAMPING, *TIME POINTS, *EL PRINT (TOTALS), *CONTACT PRINT). https://www.dhondt.de/ccx_2.23.pdf
2. H. M. Hilber, T. J. R. Hughes, R. L. Taylor: Improved numerical dissipation for time integration algorithms in structural dynamics. Earthquake Engineering and Structural Dynamics 5 (3), 283-292, 1977. (neověřeno)
3. A. K. Chopra: Dynamics of Structures, 4th edition. Prentice Hall, 2012 (Rayleighovo tlumení, odezva soustavy s jedním stupněm volnosti na skokovou sílu, tlumené volné kmitání). (neověřeno)
4. W. Goldsmith: Impact: The Theory and Physical Behaviour of Colliding Solids. Edward Arnold, London, 1960 (ráz pružných tyčí, kontaktní síla rho c v A). (neověřeno)

## arc_length

### Účel
Geometricky nelineární statika za mezními body: rovnovážná dráha konstrukce pod úměrným zatížením lambda F (přeskok
mělkých skořepin a oblouků, změkčení, únosnost štíhlého dílu) na vlastním jádře tam, kde řízení zatížením (CalculiX
`nonlinear_static`) v mezním bodě skončí.

### Metoda
- Prvek: tet10, totální Lagrangeova formulace, lineárně pružný vztah mezi 2. Piolovým-Kirchhoffovým napětím S a
  Greenovou-Lagrangeovou deformací E (St. Venant-Kirchhoff, zákon CalculiX *ELASTIC s NLGEOM): f_int = int B^T S dV,
  K_T = int B^T C B dV + K_sigma s nelineární B z F = I + grad u (`feab/kernel/nonlinear.py`, 4 Gaussovy body tuhosti)
  [1].
- Zatížení: jediný zatěžovací stav analýzy je referenční zatížení F (mrtvé zatížení na referenční konfiguraci: síla na
  ploše je nominální trakce); podpory drží nulu.
- Délka oblouku (Crisfield, válcová podmínka ||du||^2 = dl^2) [2]: prediktor K du_t = F, dlambda = +- dl / ||du_t|| se
  znaménkem předchozího přírůstku (du_prev . du_t > 0); úplný Newtonův korektor se dvěma pravými stranami [R, F],
  dlambda z kvadratické rovnice podmínky (kořen, jehož přírůstek je nejblíž předchozímu); konvergence ||R|| <=
  `tolerance` ||F||. První oblouk = `initial_increment` x ||K^-1 F||; oblouk se přizpůsobuje počtu iterací
  (sqrt(`desired_iterations` / použité), 0,25 ... 2, nejvýše 10x první); nezdařený krok se opakuje s polovičním obloukem.
- Konec: `load_factor_max` (poslední krok se dorovná Newtonem při pevném součiniteli zatížení: konečný stav je přesně
  na něm), `max_steps` nebo `max_displacement`.

### Proč tato volba
- Metoda délky oblouku je standardní způsob, jak sledovat dráhu přes mezní body (Riks, Crisfield); válcová podoba
  nepotřebuje měřítko mezi silami a posuvy.
- St. Venant-Kirchhoff je zákon CalculiX s NLGEOM a pružným materiálem, oba programy lze tedy porovnat na stejném
  modelu před mezním bodem.
- Za mezním bodem je tečná matice indefinitní: rozklad přijme záporné pivoty (`Factorization(indefinite=True)`, float64)
  a jejich počet se zaznamená v každém kroku: změna značí mezní bod nebo bod bifurkace.

### Vnitřní postup
- `feab/analyses/arc_length.py`: vzor volných stupňů volnosti se vytvoří jednou, každá iterace doplní hodnoty tečné
  matice (`Factorization.refactor`); stavy konvergovaných kroků se uchovají (nejvýše `saved_states`, vždy první,
  poslední a mezní body) a jsou 'stavy' výsledků.
- Výsledky `ArcLengthResults`: pro každý uchovaný stav U, uzlový průměr středního napětí PK2 prvků (S, von Mises z S;
  referenční osy), reakce a rovnováha; `path` = součinitel zatížení, posuv sledovaného uzlu (největší posuv prvního
  tečného řešení), počet záporných pivotů a největší posuv každého kroku; `info["arc_length"]["limit_points"]` = místní
  maxima a minima součinitele zatížení.

### Kontroly
- Více nebo méně než jeden zatěžovací stav, změna teploty, předepsaný posuv, šrouby, tuhé plochy, pružiny nebo bodové
  hmoty: `ArcLengthError`. Oblouk pod 1e-6 prvního (bez konvergence): `ArcLengthError` s dosaženým součinitelem.

### Ověření
- `tests/test_arc_length.py::test_tangent_is_the_derivative_of_the_internal_forces`: při U = 0 je tečná matice bitově
  rovna lineární tuhosti; při náhodném velkém posuvu je rovna centrální diferenci f_int na 1e-8.
- `test_bar_in_compression_passes_its_limit_point`: tyč s nu = 0 v tlaku, rovnoměrné protažení l: dráha
  lambda = -E A l (l^2 - 1) / (2 P) na 1e-10 v každém kroku; mezní bod (l = 1 / sqrt 3, P = E A / (3 sqrt 3)) do 1 %,
  klesající větev za ním se zápornými pivoty.
- `test_cantilever_large_deflection_against_calculix`: konzola 200 x 10 x 4 se silou na konci (průhyb 14 mm, konec se
  posune zpět o 0,6 mm): posuvy konce se shodují s CalculiX `nonlinear_static` NLGEOM na 1e-5 (změřeno 3e-7).

### Zdroje
1. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (total Lagrangian formulation).
2. M. A. Crisfield: A fast incremental/iterative solution procedure that handles snap-through. Computers & Structures 13
   (1981) 55-62.
