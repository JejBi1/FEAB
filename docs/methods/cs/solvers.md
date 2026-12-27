# Řešiče a síťovač

| Úloha | Program | Kde běží |
|---|---|---|
| Lineární soustavy: statika, teplo, implicitní časové kroky, přímá harmonická odezva | [rslab](#rslab) (bez něj [SuperLU](#superlu)) | výpočetní proces FEABu |
| Vlastní frekvence, vzpěr | [ARPACK](#arpack); malé úlohy [LAPACK](#lapack) | výpočetní proces FEABu |
| Nelineární analýzy, sítě hex20, křížová kontrola lineárních výsledků | [CalculiX](#calculix) | samostatný program |
| Síť | [Gmsh](#gmsh), [local_refinement](#local_refinement) | podřízený proces |

- Všechny jsou otevřené a smějí se šířit s licencí GPL-3.0-or-later. FEAB nepoužívá Intel MKL.
- FEAB nemá vlastní řešič soustav rovnic ani vlastních čísel. Vlastní kód tvoří sestavení, časová integrace, analytické vzorce
  a propojení s těmito programy.

## rslab

### Účel
rslab řeší řídké lineární soustavy všech lineárních analýz:
- statiku, teplo, implicitní časové kroky, statickou korekci odezvových analýz;
- operátor posunuté inverze řešiče vlastních čísel;
- frekvenční průchod přímé harmonické metody.

Dává také inerci rozkladu (počty kladných, záporných a nulových pivotů) pro Sturmův počet.

### Metoda
rslab rozkládá symetrickou matici jako P A P^T = L D L^T s pivotací Bunche a Kaufmanové (bloky 1 x 1 a 2 x 2) [2]. Stejná cesta
funguje pro komplexní symetrické matice (A = A^T, ne hermitovské). Řešení jsou dvě trojúhelníková řešení a jedno
blokově diagonální pro každou pravou stranu.

### Proč tato volba

| Jiná možnost | Proč ji FEAB nepoužívá |
|---|---|
| MUMPS | Licence CeCILL-C, kterou FSF uvádí jako neslučitelnou s GNU GPL [3]. |
| HSL MA57 / MA97, Pardiso, Intel MKL | Nelze je šířit s FEABem. |
| CHOLMOD | Jen pozitivně definitní matice: žádná inerce, tedy ani Sturmův počet. |
| hypre BoomerAMG (iterační) | Na tenkých dílech 13- až 14krát pomalejší než přímý řešič, 200-330 iterací PCG, potřebuje MS-MPI [4]. |
| Rozklad s nízkou hodností bloků (BLR) | Ve stejných měřeních neušetřil paměť [4]. |

rslab má licenci MIT, balíček pro Windows, inerci a plán paměti před rozkladem [1].

### Vnitřní postup
1. Symbolická analýza proběhne jednou. Dá plán paměti pro float64 a float32.
2. FEAB zvolí přesnost, viz [memory_plan_precision](kernel.md#memory_plan_precision).
3. Jeden rozklad slouží všem zatěžovacím stavům.
4. Zkontroluje se inerce. Rozklad float64 se zápornými, nulovými nebo porušenými pivoty zastaví výpočet: „the stiffness matrix is not
   positive definite ... a free body or a mechanism?“.
5. Každé řešení se zpřesní ve float64 na zpětnou chybu nejvýše 1e-12.

Když float32 nestačí (chybná inerce, nebo zpřesnění nedojde k odhadu relativní chyby 1e-8), FEAB udělá rozklad znovu ve float64. Když se
float64 nevejde do rozpočtu, chyba uvede obě čísla paměti.

Více rozkladů se stejnou strukturou použije symbolickou analýzu znovu:
- Newtonovy iterace sálání v `heat` a `transient_heat`;
- Sturmův počet řešiče vlastních čísel;
- frekvenční průchod: jeden rozklad complex128 pro každou frekvenci, nejvýše 20 kroků zpřesnění.

Opakované použití mezi analýzami:
- Výpočetní proces si ponechá tuhost, konzistentní hmotnost a symbolickou analýzu. Klíčem je otisk SHA-256 všech vstupů.
- Statická a modální analýza se stejnými podporami na stejné síti tak sestaví a analyzují K jen jednou. Výsledek uvádí, co
  se použilo znovu (`reused`); je stejný bit po bitu.
- Od každého druhu je jen jedna hodnota, nejvýše v polovině volné paměti. Změněný model nikdy nedrží dvě matice.

Co uživatel nevidí:
- Rozpočet paměti je 80 % volné RAM, pokud ho nenastaví `set_memory_budget`.
- rslab ukončí svůj proces, když selže alokace. Proto analýzy se sítí běží ve výpočetním procesu: relace to přežije a pro
  další řešení spustí nový proces.

### Kontroly

| Kontrola | Výsledek |
|---|---|
| Do rozpočtu paměti se nevejde ani float32 | chyba před rozkladem (`MemoryPlanError`) |
| Jiná inerce než (n, 0, 0) nebo porušený pivot | float32: opakování ve float64; float64: chyba |
| Zpětná chyba po zpřesnění mezi 1e-12 a 1e-8 | varování |
| Zpětná chyba nad 1e-8 | chyba „the system is nearly singular“ |

Varování jsou ve výsledcích analýzy (`info["warnings"]`) a v kontrolách její karty projektu.

### Ověření

| Úloha | Odchylka nebo výsledek | Test |
|---|---|---|
| Rovnoměrný tah | posuvy 1e-9, reakce 1e-10 | `tests/test_static.py` |
| Těleso bez podpor, indefinitní matice | odmítnuto | `tests/test_static.py`, `tests/test_solver.py` |
| Nové hodnoty se stejnou strukturou | 1e-12 | `tests/test_solver.py` |
| Matice, která je ve float32 singulární | opakování ve float64 | `tests/test_solver.py` |
| Posunutá inverze proti hustému LAPACK | 1e-8 | `tests/test_modal.py` |
| Komplexní průchod proti modální superpozici | 1e-7 | `tests/test_response.py` |
| Opakované použití mezi analýzami, ukončený výpočetní proces | bit po bitu; spustí se znovu | `tests/test_kernel_cache.py`, `tests/test_session.py` |

Účinek opakovaného použití, konzola 200 x 20 x 10 mm, statika se 2 zatěžovacími stavy a modální analýza s 10 tvary v jedné relaci: 22 137 uzlů
18.0 -> 12.1 s, 84 007 uzlů 58.4 -> 52.0 s, špička paměti beze změny (0.75 a 2.76 GB).

### Zdroje
1. rslab, vazby pro Python na přímý řídký řešič psaný čistě v Rustu, licence MIT, verze 1.14.0. https://github.com/milanofthe/rslab a https://pypi.org/project/rslab/
2. J. R. Bunch, L. Kaufman: Some stable methods for calculating inertia and solving symmetric linear systems. Mathematics of Computation 31 (137), 163-179, 1977.
3. Free Software Foundation: Various licenses and comments about them (heslo CeCILL-C). https://www.gnu.org/licenses/license-list.en.html (neověřeno)
4. Poznámky projektu FEA Studio (`CLAUDE.md`, F13 a měření hypre); vlastní měření, ne publikace.

## superlu

### Účel
SciPy SuperLU řeší lineární soustavy, když rslab není nainstalován. Je to jen záloha.

### Metoda
Řídký rozklad LU s částečnou pivotací celé symetrické matice [1].

### Proč tato volba
SuperLU je součástí každého balíčku SciPy, takže FEAB má vždy funkční řešič. Je pomalejší, potřebuje více paměti než rslab a nedává
plán paměti ani inerci.

### Vnitřní postup
- FEAB ho použije, když selže `import rslab`. Pracuje ve float64 bez plánu paměti.
- Bez inerce není Sturmův počet: modální analýza nebo vzpěr nad mezí husté cesty (viz [lapack](#lapack)) selže.

### Kontroly
Singulární matice zastaví rozklad: „is the body held against every rigid motion?“.

### Ověření
Žádný test FEABu neběží bez rslab. Záloha není testovaná.

### Zdroje
1. Dokumentace SciPy, `scipy.sparse.linalg.splu`. https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.splu.html (neověřeno)

## arpack

### Účel
ARPACK počítá nejnižší vlastní dvojice velkých úloh: vlastní frekvence a součinitele kritického zatížení těles, skořepin, 2D
řezů a rámů. Z něj pochází báze odezvových analýz.

### Metoda
Úloha K phi = lambda B phi se převede tak, aby nejnižší lambda byla největší nu [2]:

```
B phi = nu A phi      A = K + s B (pozitivně definitní)      lambda = 1 / nu - s
```

- ARPACK provádí implicitně restartovanou Lanczosovu metodu [1]. A^-1 aplikuje jeden rozklad A v rslab.
- Vlastní frekvence (B = M, pozitivně definitní): režim posunuté inverze se skalárním součinem B.
- Vzpěr (B = -K_G, indefinitní): operátor A^-1 B se skalárním součinem A.
- Že žádný tvar nechybí, dokazuje Sturmův počet [3, 4]: počet záporných pivotů matice K - sigma B se rovná počtu vlastních čísel
  pod sigma.

### Proč tato volba
- ARPACK je v každém balíčku SciPy a má licenci typu BSD (licenční text ARPACK-ng neověřen).
- Ve FEA Studiu byla tato cesta 1.4- až 10krát rychlejší než ARPACK v CalculiX a přesnější: odchylka frekvence 7e-10 proti 1.6e-4
  vůči hustému řešení [6].
- PRIMME potřebuje na Windows sestavení s MKL, SLEPc pro Windows není, FEAST potřebuje vlastní konturový ovladač.

### Vnitřní postup
- Posun: s = 1e-9 min(K_ii / M_ii); volné nebo předepjaté těleso 1e-6 min(K_ii / M_ii); vzpěr s = 0.
- ARPACK počítá na strojovou přesnost (tol = 0) [5] z pevného startovního vektoru, pro k tvarů s min(n - 1, max(2k + 1, k + 20)) Lanczosovými vektory.
- Vzpěr ponechá jen kladné součinitele zatížení (nu > 1e-14 max |nu|).
- Mez Sturmova počtu:

```
sigma = max(lambda_k (1 + 1e-7), lambda_k + floor)      floor = 64 eps max(K_ii / B_ii)
```

- Když počet najde víc vlastních čísel než ARPACK (chybí násobné), ARPACK běží znovu s počtem + 2 vektory, nejvýše 4 pokusy.
- Když je sigma pro rozklad příliš blízko vlastnímu číslu, posune se nahoru o max(1e-6 |sigma|, floor), nejvýše 8krát.
- V paměti nikdy nejsou dva rozklady současně.
- Součiny s maticemi od 20 000 řádků běží paralelně. Výsledek nezávisí na počtu vláken.

### Kontroly
- Sturmův počet je menší než počet nalezených: chyba „spurious eigenvalues“. Neúplnost po 4 pokusech: chyba.
- Každá dvojice musí splnit jednu z těchto mezí:

```
||K phi - lambda B phi|| / max(||K phi||, |lambda| ||B phi||) <= 1e-8
||K phi - lambda B phi|| / ((||K||_1 + |lambda| ||B||_1) ||phi||) <= 1e-12
```

- Téměř nulový tvar (lambda < 1e-8 max(K_ii / M_ii), tuhý pohyb, který podpory nechaly volný) posuzuje jen druhá mez: jeho relativní
  reziduum nemá smysl. Řešení se pak zopakuje s větším posunem 1e-6 (`info["zero_modes_shift"]`), protože s malým posunem je
  rozklad téměř singulární.

### Ověření

| Úloha | Odchylka | Test |
|---|---|---|
| Asi 2 300 volných stupňů volnosti proti hustému LAPACK | 1e-8 (změřeno 6e-10), součty efektivních hmotností 1e-7 | `tests/test_modal.py` |
| Násobná dvojice konzoly, teorie nosníku | nalezeny oba tvary, 2e-3 | `tests/test_modal.py` |
| Rámy: všechny násobné dvojice, kmitání i vzpěr | 1e-8 proti hustému, dvojice 1e-10 | `tests/test_frame_session.py` |
| Dvojice rozdělená požadovaným počtem tvarů | doplní ji Sturmův počet | `tests/test_frame_session.py` |
| Paralelní součin, 1 a 4 vlákna | bit po bitu jako SciPy | `tests/test_spmv.py` |

Čas 10 tvarů při 84 007 uzlech (250 512 volných stupňů volnosti): 36.6 s, špička paměti 2.75 GB. Dva rozklady trvají každý 9 s. Frekvence se od
FEA Studia na stejné síti liší o 7.8e-11.

### Zdroje
1. R. B. Lehoucq, D. C. Sorensen, C. Yang: ARPACK Users' Guide: Solution of Large-Scale Eigenvalue Problems with Implicitly Restarted Arnoldi Methods. SIAM, Philadelphia, 1998. ISBN 978-0-89871-407-4.
2. T. Ericsson, A. Ruhe: The spectral transformation Lanczos method for the numerical solution of large sparse generalized symmetric eigenvalue problems. Mathematics of Computation 35 (152), 1251-1268, 1980.
3. R. G. Grimes, J. G. Lewis, H. D. Simon: A shifted block Lanczos algorithm for solving sparse symmetric generalized eigenproblems. SIAM Journal on Matrix Analysis and Applications 15 (1), 228-272, 1994.
4. K. J. Bathe: Finite Element Procedures, 2. vydání. K. J. Bathe, Watertown MA, 2014 (kontrola Sturmovou posloupností). (vydání neověřeno)
5. Dokumentace SciPy, `scipy.sparse.linalg.eigsh`. https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html
6. Poznámky projektu FEA Studio (`CLAUDE.md`, F14 S0); vlastní měření, ne publikace.

## lapack

### Účel
Hustý LAPACK řeší malé úlohy vlastních čísel úplně: do 600 volných stupňů volnosti u tělesa, do 900 u rámu.

### Metoda
`scipy.linalg.eigh` řeší symetrickou definitní úlohu K phi = lambda B phi [1, 2]. U vzpěru řeší převedenou úlohu z [arpack](#arpack)
a ponechá nu > 0.

### Proč tato volba
Husté řešení dává z podstaty všechna vlastní čísla, takže nepotřebuje Sturmův počet. U malých úloh je rychlejší než rozklad
a Lanczosovy iterace.

### Vnitřní postup
Výsledek uvádí „dense LAPACK (complete)“ a „sturm“: „not needed“.

### Kontroly
Reziduum každé dvojice jako u [arpack](#arpack).

### Ověření
- `tests/test_modal.py` používá hustou cestu jako referenci řídké.
- `tests/test_frame.py` spouští hustou cestu rámových typů proti teorii nosníku.

### Zdroje
1. Dokumentace SciPy, `scipy.linalg.eigh`. https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.eigh.html (neověřeno)
2. E. Anderson a kol.: LAPACK Users' Guide, 3. vydání. SIAM, 1999. (neověřeno)

## calculix

### Účel
- CalculiX řeší nelineární analýzy [nonlinear_static](analyses_nonlinear.md#nonlinear_static)
  a [nonlinear_dynamic](analyses_nonlinear.md#nonlinear_dynamic) a všechny analýzy na sítích hex20.
- Skořepiny a 2D řezy ho používají s nastavením `solver` calculix.
- Nezávisle kontroluje lineární statické a modální výsledky FEABu: příkaz `cross_check(analysis)` vyřeší tentýž model v CalculiX a vypíše
  rozdíly.

### Metoda
CalculiX je program metody konečných prvků se vstupním formátem blízkým Abaqusu [1, 2]. Jeho prvek C3D10 má stejné 4 integrační body jako
tet10 ve FEABu. Napětí v uzlech vznikají stejnou extrapolací a stejným průměrem [2]. Výsledky se proto dají porovnat uzel po uzlu.

FEAB zapisuje ze svého modelu:
- uzly a prvky (pořadí uzlů tet10 je pořadí C3D10);
- jeden *MATERIAL na materiál a hustotu: *ELASTIC (izotropní, podle teploty, nebo `TYPE=ANISO`), *DENSITY, *EXPANSION;
- vázané stupně volnosti jako *BOUNDARY s hodnotami;
- zatížení jako *CLOAD z konzistentních uzlových sil FEABu: oba řešiče mají stejný vektor zatížení;
- změnu teploty každého zatěžovacího stavu jako *TEMPERATURE;
- jeden nezávislý krok *STATIC na zatěžovací stav, nebo jeden krok *FREQUENCY. Řešič rovnic je SPOOLES.

FEAB čte U a RF ze souboru .dat (7 platných číslic), napětí v uzlech a vlastní tvary ze souboru .frd (6 číslic). Reakce podpory = RF - F
na jejích stupních volnosti.

### Proč tato volba
- Nezávislý program najde chyby, které vlastní kontrola nenajde, například chybný vzorec prvku, který je stále v rovnováze.
- CalculiX má licenci GPL-2.0-only a FEAB GPL-3.0-or-later, proto FEAB nesmí kód CalculiX linkovat [3]. FEAB zapíše textový soubor, spustí
  ccx jako samostatný proces a přečte jeho výstup. Žádný zdrojový soubor CalculiX nemá (`test_no_calculix_source_in_feab`).
- code_aster je jediná otevřená náhrada se stejným rozsahem, je ale primárně pro Linux a těžký.
- Nic lineárního se do CalculiX nepřesouvá: jeho řešič SPOOLES se ve FEA Studiu zastavil nad asi 584 000 rovnicemi.

### Vnitřní postup
Kde FEAB hledá ccx, v tomto pořadí:
1. proměnná prostředí `FEAB_CCX`;
2. `tools/calculix` ve složce FEAB nebo v nainstalovaném FEA Studiu (`ccx_spooles`);
3. `ccx_2.23` nebo `ccx` v PATH: jen položky s plnou cestou, nikdy pracovní složka.

- Názvy z projektu jdou jen do komentářů a titulku, jako jeden řádek ASCII, který nemůže začít kartu. Množiny a materiály mají číslovaná
  jména. Čísla mají 13 platných číslic.
- ccx běží bez okna, s časovým limitem a kontrolou zrušení. SPOOLES dostane více vláken jen v sestavení FEA Studia, které vypíše, že jeho
  vícevláknový rozklad byl zkontrolován.
- Pracovní složka se po výpočtu smaže (`keep_files` ji ponechá).

### Kontroly
- Výpočet skončí chybou, když návratový kód není 0, výstup obsahuje `*ERROR` nebo chybí „Job finished“. Zpráva obsahuje konec logu.
- Počet bloků výsledků musí odpovídat zatěžovacím stavům nebo tvarům.
- Lineární vstup odmítne vazbové rovnice mezi uzly (MKP šrouby, tuhé plochy, podpory v místních osách), plošné pružiny, bodové
  a plošné hmoty a tepelné modely. `cross_check` odmítne i modální analýzu s předpětím.

Výchozí meze `cross_check` podle počtu číslic ve výstupních souborech:

| Veličina | Mez | Vůči |
|---|---|---|
| Posuv | 1e-5 | největší vlastní hodnotě |
| Napětí von Mises | 1e-4 | největší vlastní hodnotě |
| Reakce | 1e-5 | největší výslednici podpory nebo celkovému zatížení; stav v rovnováze sám o sobě: 1 % součtu reakcí |
| Frekvence | 1e-4 | vlastní frekvenci FEABu |
| MAC tvarů | 0.999 | |

Pružné tvary se párují podle pořadí, bez tuhých tvarů. Skupina stejných frekvencí se porovná jako podprostor.

### Ověření
`tests/test_calculix.py` s CalculiX 2.23 na strukturovaných sítích tet10, největší relativní rozdíly:

| Úloha | U | Von Mises | Reakce |
|---|---|---|---|
| Konzola 10 x 10 x 100 mm, síla na konci, tlak, tíha | 3e-7 | 8e-6 | 1.7e-6 |
| Předepsaný posuv a 120 °C | 3e-7 | 5e-6 | 5e-8 |
| Teplotní pole tepelné analýzy, 20 / 220 °C | 5e-8 | 4e-6 | |

- Rovnováha CalculiX na konzole: 1e-9 až 6e-9.
- Vlastní frekvence konzoly, 6 tvarů: ohybová dvojice 7e-7, vyšší tvary 4e-5 (přesnost CalculiX), MAC > 0.99999.
- Názvy s novým řádkem nebo '*' a sloupce .frd, které se dotýkají: testováno bez ccx.

### Zdroje
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, Chichester, 2004. ISBN 978-0-470-85752-6.
2. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.23 (oddíly „Ten-node tetrahedral element (C3D10)“, „*NODE PRINT“, „*FREQUENCY“, „Results format“). https://www.dhondt.de/ccx_2.23.pdf
3. Soubor copyright balíku calculix-ccx v Debianu (GPL-2.0 bez „or later“). https://metadata.ftp-master.debian.org/changelogs/main/c/calculix-ccx/stable_copyright (neověřeno)

## gmsh

### Účel
Gmsh vytváří síť geometrie (souboru STEP nebo kvádrů):
- tet10, kvadratické čtyřstěny s tri6 na plochách (výchozí);
- hex20, strukturované šestistěny a klíny, nastavení `element` ([jádro: hex20](kernel.md#hex20));
- plošné sítě tri6 skořepin a 2D řezů.

Také otiskuje křivky do ploch a dělá šev trhliny.

### Metoda
- Geometrie vstupuje do jádra OpenCASCADE v Gmsh [1]. Více objemů se společně fragmentuje, takže dotýkající se díly sdílejí uzly.
- Matice na šroubu stejného průměru: OpenCASCADE může jednomu z nich přidat druhé, falešné těleso s plochou nulové velikosti. FEAB ho
  vynechá, když ostatní kusy dají celý objem dílu (poměrný rozdíl nejvýš 1e-6).
- Prostorový algoritmus je HXT [2]. Když selže, následuje Delaunay. Když se povrchová síť kříží, dostanou označené plochy prvky poloviční
  velikosti, nejmíň 1/32 `size`, i pod `min_size`. Na ostatních plochách `min_size` platí.
- Prolínající se tělesa: společný objem se stane dílem. Když po spojení zůstane plocha s nulovou velikostí, chyba uvede plochu a díl.
- Uzly uprostřed hran leží na zakřivené geometrii.

### Proč tato volba
- Gmsh je otevřený (GPL), má rozhraní pro Python a vlastní OpenCASCADE.
- HXT je rychlý. FEAB ho spouští v jednom vlákně, takže stejný vstup dá stejnou síť. Jen hrany se dělí až na 8 jádrech: každá hrana se
  dělí samostatně, takže síť na počtu jader nezávisí (`tests/test_loading.py`).
- Netgen (LGPL) je alternativa; FEAB ho nepoužívá.

### Vnitřní postup
Gmsh běží v podřízeném procesu, nikdy v relaci. Klíč sítě je otisk SHA-256 geometrie, nastavení a souboru STEP.

Čísla ploch sestavy závisejí na tom, jak se její tělesa spojí (`numbering` geometrie, nastavuje FEAB). 1 je způsob starších projektů: čas
roste s druhou mocninou počtu ploch. 2 je způsob nové geometrie: 7 500 ploch se spojí za několik sekund. Plochy i díly jsou stejné, liší
se jen čísla, proto si projekt, jehož výběry čísla ploch používají, nechá 1.

| Nastavení sítě | Výchozí | Význam |
|---|---|---|
| `size`, `min_size` | 5 mm, 0 | největší a nejmenší velikost prvku |
| `part_sizes` | žádné | velikost pro díl |
| `algorithm` | 10 | prostorový algoritmus: 1 Delaunay, 4 Frontal, 10 HXT |
| `algorithm_2d` | 6 | plošný algoritmus: 1 MeshAdapt, 5 Delaunay, 6 Frontal, 8 Frontal-Quads |
| `threads` | 1 | více vláken je rychlejších, ale síť není opakovatelná |
| `curvature_elements` | 0 (vypnuto) | počet prvků na celou kružnici |
| `second_order_linear` | false | true = rovné hrany |
| `high_order_optimize` | 0 (vypnuto) | optimalizace zakřivených prvků |
| `spheres`, `face_sizes` | žádné | viz [local_refinement](#local_refinement) |
| `parts` | všechny | síť jen těchto dílů |
| `imprints`, `cracks` | žádné | viz níže |

Otisky: kruh (`face`, `center`, `radius`), nebo obdélník (`face`, `lo`, `hi`) na ploše kolmé ke globální ose. Síť křivku sleduje a plocha si
ponechá číslo. Výběr s pravidlem `sphere` nebo `box` pak vezme otisknutou oblast, takže oblast zatížení nevyžaduje změnu CAD
modelu.

Trhliny (`start`, `end`, `direction`, `length`, `midside`): rovinný pás délky `length` za přímým čelem se změní na šev.
- Geometrie tam musí mít plochy: rozdělte těleso rovinou trhliny.
- Uzly pásu se zdvojí, kromě uzlů na čele. Šev se změní na dvě vnější plochy se stejným číslem.
- `midside` 0.25 posune uzly uprostřed hran u čela do čtvrtiny (přetvoření jako 1 / sqrt(r) [4, 5]); 0.5 = bez posunu.
- Kontrola kvality sítě připouští det J = 0 v rozích na čele jen u těchto sítí.

Jiná geometrie (`replace_geometry`): plochy starého a nového modelu se spárují a čísla ploch ve výběrech a otiscích se upraví.
- Pár potřebuje nejbližší těžiště do 5 % velikosti modelu, normálu do asi 25 stupňů a poměr ploch nejvýše 2.
- Plochy bez páru se odeberou a ohlásí. Výběr, kterému nezbyla žádná plocha, nevybírá nic.
- Čísla křivek a bodů se neupravují.
- Soubor změněný na místě: kontrola nastavení hlásí `geometry_changed`, dokud neproběhne `replace_geometry` se stejným souborem. Porovnání
  potřebuje náhled původního obsahu v pracovní složce nebo v [úložišti okna](../../guide/cs/09_window.md#opakované-otevření). Bez něj
  odpověď říká, že čísla nelze ověřit.

### Kontroly
- Jiný typ prvku než požadovaný, žádné těleso, nebo povrchový trojúhelník bez čtyřstěnu: chyba.
- Síť se 2 miliony uzlů a více se odmítne.
- Souřadnice musí být konečné, indexy a čísla dílů platné.
- Sestavení se zastaví na převráceném nebo degenerovaném prvku, viz [jádro: tet10](kernel.md#tet10).

### Ověření
- `tests/test_session.py` (pomalý): konzola se sítí z Gmsh, průhyb konce na 2 %. Rychlé testy používají strukturovanou síť bez Gmsh.
- `tests/test_imprint.py`: oblast kruhu r = 5 mm má plochu pi r^2 na 1e-3 (bez otisku odchylka přes 5 %), obdélník na 1e-9; číslo plochy
  se nezmění.
- `tests/test_crack_mesh.py`: zdvojené uzly, čelo, normály, čtvrtinové uzly, odmítnutí. Přesnost K:
  [feab-fracture](../../../modules/feab-fracture/docs/cs.md).
- `tests/test_replace_geometry.py`: plochy, které se posunou, zmizí, otočí nebo zvětší 5krát; soubor přepsaný s jiným pořadím
  těles.

### Zdroje
1. C. Geuzaine, J.-F. Remacle: Gmsh: A 3-D finite element mesh generator with built-in pre- and post-processing facilities. International Journal for Numerical Methods in Engineering 79 (11), 1309-1331, 2009.
2. C. Marot, J. Pellerin, J.-F. Remacle: One machine, one minute, three billion tetrahedra. International Journal for Numerical Methods in Engineering, 2019, doi:10.1002/nme.5987. (ročník a strany neověřeny)
3. Referenční příručka Gmsh. https://gmsh.info/doc/texinfo/gmsh.html
4. R. D. Henshell, K. G. Shaw: Crack tip finite elements are unnecessary. International Journal for Numerical Methods in Engineering 9, 495-507, 1975.
5. R. S. Barsoum: On the use of isoparametric finite elements in linear fracture mechanics. International Journal for Numerical Methods in Engineering 10, 25-37, 1976.

## local_refinement

### Účel
Menší prvky ve zvolených oblastech sítě: v koulích, na plochách výběrů a ve špičkách napětí statického výsledku.

### Metoda
Velikost prvků dávají pole velikosti Gmsh [1]. Platí nejmenší hodnota; globální `size` zůstává horní mezí.

| Nastavení | Pole | Velikost |
|---|---|---|
| `spheres` | `center`, `radius`, `size`, `transition` | uvnitř `size`, pak růst ke globální velikosti na délce `transition` |
| `face_sizes` | `selection`, `size`, `transition` | na plochách `size`, pak růst ke globální velikosti ve vzdálenosti `transition` |

### Proč tato volba
- Pole zjemní síť bez změny geometrie.
- Plynulý růst udrží kvalitu; skok z jemné sítě na hrubou dělá ploché čtyřstěny.
- Hrana nemá vlastní velikost: zjemněte sousední plochy, nebo použijte kouli.

### Vnitřní postup
- Výchozí `transition` = (globální velikost - místní velikost) / 0.4: velikost roste o 0.4 mm na 1 mm.
- Plocha patří do výběru, když pravidlům výběru vyhoví každý uzel její první, hrubé sítě.
- Příkaz `refine_hot_spots` dá koule na `count` (3) uzlů s nejvyšším napětím von Mises statického výsledku, alespoň `radius` od sebe
  (výchozí 2 x globální velikost), s velikostí `size` (výchozí čtvrtina globální velikosti).

**`refine_hot_spots` nevynechává singularity**: špičky na hranách podpor, u bodových sil a u vnitřních hran rostou s každým
zjemněním. Zkontrolujte je pomocí [mesh_convergence](kernel.md#mesh_convergence).

### Kontroly
- Výběr velikosti na plochách nemá žádnou plochu geometrie: chyba síťování.
- Neznámý výběr: síť má stav `input_missing`.

### Ověření
`tests/test_meshes.py`:
- Kvádr 40 x 20 x 20 mm, globální velikost 5 mm, koule poloměru 4 mm s velikostí 1 mm, velikost 1.5 mm na ploše x = 40. Medián délky hrany
  1.40 mm v kouli, 1.84 mm u plochy, 4.13 mm daleko, 5.28 mm bez zjemnění. Druhé síťování dá stejné uzly.
- `refine_hot_spots` na konzole: koule leží u vetknutého konce, nová síť má více než 1.5násobek prvků.

### Zdroje
1. Gmsh reference manual, oddíl „Specifying mesh element sizes“ a seznam polí (Ball, Distance, Threshold, Min). https://gmsh.info/doc/texinfo/gmsh.html
