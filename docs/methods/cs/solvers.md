# Řešiče a síťovač

FEAB používá jen otevřené řešiče, které lze šířit s licencí GPL-3.0-or-later.
FEAB nepoužívá Intel MKL.
FEAB nemá vlastní řešič soustav rovnic ani vlastní řešič vlastních čísel.
Vlastní kód tvoří sestavení, časová integrace, analytické vzorce a propojení s řešiči.

Sada řešičů má tři části:
- rslab pro lineární soustavy (reálné i komplexní, LDL^T a LU),
- ARPACK přes SciPy pro vlastní čísla (a LAPACK přes SciPy pro malé husté úlohy),
- CalculiX jako samostatný program: nelineární analýzy, sítě hex20 a křížová kontrola lineárních statických a modálních
  řešení.

Gmsh vytváří síť v podřízeném procesu.

## rslab

### Účel
rslab řeší řídké lineární soustavy všech lineárních analýz: statiku, teplo, implicitní časové kroky, statickou korekci
odezvových analýz, operátor posunuté inverze v řešiči vlastních čísel a frekvenční průchod přímé harmonické metody.
Dává také inerci rozkladu (počty kladných, záporných a nulových pivotů) pro Sturmův počet.

### Metoda
rslab rozkládá symetrickou matici A jako P A P^T = L D L^T s pivotací Bunche a Kaufmanové (pivotní bloky 1 x 1 a 2 x 2) [2].
Stejná cesta funguje pro komplexní symetrické matice (A = A^T, ne hermitovské).
Řešení je dvojice trojúhelníkových řešení a jedno blokově diagonální řešení pro každou pravou stranu.

### Proč tato volba
- rslab má licenci MIT, kolo (wheel) pro Windows a dává inerci a plán paměti před rozkladem [1].
- MUMPS má licenci CeCILL-C, kterou FSF uvádí jako neslučitelnou s GNU GPL. FEAB ho nesmí dodávat.
- HSL MA57 / MA97 a Pardiso nelze šířit. Intel MKL vyloučil vlastník.
- CHOLMOD je jen pro pozitivně definitní matice: nedává inerci, a tedy ani Sturmův počet.
- hypre BoomerAMG (iterační) byl změřen v sesterském projektu FEA Studio: na tenkých dílech byl 13- až 14krát pomalejší
  než přímý řešič a potřeboval 200-330 iterací PCG a MS-MPI. Specifikace FEAB iterační cestu vylučuje.
- Rozklad s nízkou hodností bloků (BLR) při stejných měřeních neušetřil paměť.
- SciPy SuperLU zůstává jen jako záloha (viz `superlu`).

### Vnitřní postup
`feab.kernel.solver.Factorization` dělá tyto kroky:
1. Dostane horní trojúhelník volných stupňů volnosti v CSR. To je dolní trojúhelník v CSC, takže ho rslab čte bez kopie.
2. Jednou provede symbolickou analýzu (`rslab.analyze(..., path="ldlt")`).
3. Přečte plán paměti pro float64 a float32 (`memory_plan(...)["peak_bytes"]`) pro daný počet pravých stran.
4. Zvolí přesnost (viz [jádro: memory_plan_precision](kernel.md#memory_plan_precision)).
5. Jednou rozloží matici. Všechny zatěžovací stavy používají tento jeden rozklad.
6. Přečte inerci. Rozklad float64 se zápornými, nulovými nebo porušenými (perturbed) pivoty zastaví výpočet zprávou
   „the stiffness matrix is not positive definite ... a free body or a mechanism?“.
   Rozklad float32, který řešič odmítne (špatná inerce, porušené pivoty nebo „rank-deficient“), ještě není chyba:
   když se plán float64 vejde do rozpočtu, rozklad se udělá znovu ve float64 (pravidlo FEA Studia).
   `plan.retried_float64` je pak true a `Factorization.warnings` má poznámku. Když se float64 nevejde,
   `SolverError` uvede obě čísla paměti.
7. Každé řešení zpřesňuje výsledek ve float64, dokud zpětná chyba neklesne na 1e-12 (viz `memory_plan_precision`).
   Když zpřesňování skončí na limitu kroků mezi 1e-12 a 1e-8, řešení se přijme a jeho info má `warning`
   (také v `Factorization.warnings`). Nad 1e-8 je řešení chyba.
   Rozklad float32 musí navíc zajistit konvergenci zpřesňování (odhad relativní chyby X nejvýše 1e-8); jinak se rozklad
   zopakuje ve float64 (když se vejde do rozpočtu, jinak `SolverError`) a řešení začne znovu.

`Factorization.refactor(data)` rozloží nové hodnoty se stejnou strukturou. Ponechá symbolickou analýzu, plán paměti
a přesnost a použije stejnou kontrolu inerce a stejné opakování float32.
Starý rozklad se uvolní dříve, než vznikne nový.
Newtonovy iterace sálání v `heat` a `transient_heat` ho používají (`feab.analyses.heat.TangentSolver`):
první tečná matice se analyzuje a rozloží, každá další se jen znovu rozloží.

`Factorization.inertia_of` rozloží jinou matici se stejnou strukturou a znovu použije symbolickou analýzu.
Řešič vlastních čísel ji používá pro Sturmův počet. Funguje jen s rslab.

`SymmetricSweep` dělá jednu symbolickou analýzu pro celý frekvenční průchod a jeden numerický rozklad complex128 pro každou frekvenci.
Plán paměti kontroluje jednou, před prvním rozkladem.
Jeho zpřesňování používá přibližnou normu (dvojnásobek největšího řádkového součtu horního trojúhelníku) a nejvýše 20 kroků.

Opakované použití mezi analýzami (`feab.kernel.cache`):
1. Relace má jeden výpočetní proces pro všechna svá řešení. Spustí ho při první síti, takže importy výpočetního procesu
   (asi 2 s) běží během síťování.
2. Výpočetní proces si ponechá tuhost z `assemble`, konzistentní hmotnost a symbolickou analýzu z `Factorization`.
   Klíčem je otisk SHA-256 vstupů: uzlů, prvků, materiálů, vázaných stupňů volnosti a předepsaných hodnot (pro
   symbolickou analýzu: struktury matice a počtu vláken).
3. Analýza se stejným klíčem použije ponechanou hodnotu. Statická a modální analýza se stejnými podporami na stejné síti
   tak sestaví K a analyzují jeho strukturu jen jednou.
4. Pro každý druh je jedna hodnota. Nový klíč odstraní starou hodnotu dříve, než vznikne nová: změněný model nikdy
   nedrží dvě matice.
5. Na konci úlohy se odstraní druhy, které úloha nepoužila.
6. Každé opakované použití nejdříve zkontroluje otisk ponechané hodnoty. Volající, který zapsal do sdílených polí,
   způsobí nové sestavení, ne chybný výsledek.
7. Info výsledku uvádí znovu použité druhy (`reused`). Výsledky jsou stejné bit po bitu.

Co uživatel nevidí:
- Rozpočet paměti je 80 % volné RAM (`default_budget_gb`), pokud ho relace nenastaví (`set_memory_budget`).
- rslab ukončí proces, když selže alokace. Proto analýzy se sítí běží ve výpočetním procesu (`feab.analyses.worker`).
  Relace takové selhání přežije a pro další řešení spustí nový výpočetní proces.
- Matice zůstávají mezi řešeními ve výpočetním procesu. Hlavní proces nemá žádnou matici ani numba.
- Rozklad podle plánu float32 se přijme jen se správnou inercí. Odmítnutý rozklad float32 se zopakuje ve float64,
  když se plán float64 vejde; jen selhání float64 dává zprávu „a free body or a mechanism“.

### Kontroly
- Plán paměti před rozkladem: `MemoryPlanError`, když se do rozpočtu nevejde ani float32.
- Inerce každého rozkladu (také po `refactor`): (n, 0, 0) a žádný porušený pivot, jinak `SolverError`
  (float32: nejdříve opakování ve float64).
- Zpětná chyba po zpřesnění: nad 1e-8 je chyba („the system is nearly singular“);
  mezi tolerancí a 1e-8 varování v info řešení. float32: zpřesňování musí konvergovat, jinak float64.
- Varování každého rozkladu a průchodu (float32 zopakovaný ve float64, přijatá zpětná chyba) se dostanou do
  výsledků každé analýzy: `info["warnings"]` s předponou rozkladu („stiffness factor: ...“) a do kontrol
  její karty projektu (`tests/test_solver_warnings.py`).

### Ověření
- `tests/test_static.py::test_uniform_tension_is_exact`: posuvy s rtol 1e-9, reakce s 1e-10.
- `tests/test_static.py::test_free_body_is_refused`: těleso bez podpor se odmítne.
- `tests/test_solver.py`: `refactor` ponechá symbolickou analýzu a vyřeší nové hodnoty s 1e-12, indefinitní `refactor`
  se odmítne, rozklad float32 matice, která je ve float32 singulární, se zopakuje ve float64 (také přes `refactor`
  a přesnost „auto“ s rozpočtem mezi oběma plány), zpětná chyba nad tolerancí dá varování.
- `tests/test_kernel_cache.py`: opakované použití podle obsahu, jedna hodnota pro každý druh, zapsaná hodnota se udělá znovu, mimo výpočetní proces žádné opakované použití.
- `tests/test_session.py::test_one_worker_shares_the_stiffness_between_analyses` (pomalý): modální úloha znovu použije K a
  symbolickou analýzu statické úlohy, její frekvence se bit po bitu rovnají výpočtu v hlavním procesu, zabitý výpočetní
  proces se spustí znovu.
- Změřeno 29. 11. 2026 (konzola 200 x 20 x 10 mm, statika se 2 zatěžovacími stavy + modální analýza s 10 tvary v jedné
  relaci, čas a špička paměti stromu procesů, sdílený počítač): 22 137 uzlů 18,0 / 18,7 -> 12,1 / 13,4 s; 84 007 uzlů 58,4 / 59,1 -> 52,0 / 53,5 s (modální úloha: K a
  symbolická analýza znovu použity, 3,7 + 2,2 s; první řešení: importy výpočetního procesu během síťování, asi 2 s);
  špička paměti beze změny (0,73-0,75 GB, 2,74-2,76 GB); posuvy a frekvence stejné bit po bitu.
- `tests/test_radiation.py`: Newtonovy iterace sálání přes `refactor` (1D bilance s 1e-6, energetická bilance).
- `tests/test_modal.py::test_sparse_path_equals_the_dense_solution`: cesta posunuté inverze přes rslab se rovná hustému LAPACK s rtol 1e-8.
- `tests/test_response.py::test_modal_superposition_equals_the_direct_solution`: komplexní průchod se rovná modální superpozici s rtol 1e-7.

### Zdroje
1. rslab, vazby pro Python na přímý řídký řešič psaný čistě v Rustu, licence MIT, verze 1.14.0. https://github.com/milanofthe/rslab a https://pypi.org/project/rslab/
2. J. R. Bunch, L. Kaufman: Some stable methods for calculating inertia and solving symmetric linear systems. Mathematics of Computation 31 (137), 163-179, 1977.
3. Free Software Foundation: Various licenses and comments about them (heslo CeCILL-C). https://www.gnu.org/licenses/license-list.en.html (neověřeno)
4. Poznámky projektu FEA Studio (`CLAUDE.md`, F13 a měření hypre); vlastní měření, ne publikace.

## superlu

### Účel
SciPy SuperLU řeší lineární soustavy, když rslab není nainstalován. Je to jen záloha.

### Metoda
Řídký rozklad LU s částečnou pivotací celé symetrické matice sestavené z horního trojúhelníku [1].

### Proč tato volba
SuperLU je součástí každého kola SciPy, takže FEAB má vždy funkční řešič.
Je pomalejší a potřebuje více paměti než rslab a nedává plán paměti ani inerci.

### Vnitřní postup
- `Factorization` zvolí engine `scipy-splu`, když selže `import rslab`.
- Plán paměti ani zpřesňování neexistují; plán zaznamená přesnost float64.
- `inertia_of` s tímto enginem vyvolá `SolverError`. Sturmův počet tedy není možný:
  modální analýza nebo vzpěr nad hranicí husté cesty (600 volných stupňů volnosti u těles, 900 u rámů) bez rslab selže.
- `SymmetricSweep` vytváří pro každou frekvenci nový rozklad SuperLU.

### Kontroly
Singulární matice zastaví rozklad zprávou „is the body held against every rigid motion?“.

### Ověření
Žádný test FEAB neběží bez rslab. Záloha není testovaná.

### Zdroje
1. Dokumentace SciPy, `scipy.sparse.linalg.splu`. https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.splu.html (neověřeno)

## arpack

### Účel
ARPACK počítá nejnižší vlastní dvojice velkých úloh: vlastní frekvence (`modal`, `frame_modal`) a
součinitele kritického zatížení (`frame_buckling`). Z něj pochází báze odezvových analýz.

### Metoda
Svazek K phi = lambda B phi se převede na B phi = nu A phi s A = K + s B pozitivně definitní a lambda = 1/nu - s.
Největší nu odpovídají nejnižším lambda. To je spektrální transformace Ericssona a Ruheho [2].
ARPACK provádí implicitně restartovanou Lanczosovu metodu [1]. Když je B pozitivně definitní (vlastní frekvence),
použije režim posunuté inverze: operátor (K - sigma B)^-1 B se sigma = -s a skalárním součinem B, který potřebuje jen
součiny s B. Když je B indefinitní (vzpěr, B = -K_G), použije operátor A^-1 B se skalárním součinem A.
Jeden rozklad A v rslab aplikuje A^-1.

Úplnost dokazuje Sturmův počet [3, 4]: počet záporných pivotů rozkladu LDL^T matice K - sigma B
se rovná počtu vlastních čísel pod sigma (Sylvestrův zákon setrvačnosti).

### Proč tato volba
- ARPACK je v každém kole SciPy pro Windows a má licenci typu BSD (licenční text ARPACK-ng neověřen).
- Ve FEA Studiu byla stejná cesta 1,4- až 10krát rychlejší než ARPACK v CalculiX a přesnější
  (odchylka frekvence 7e-10 proti 1,6e-4 vůči hustému řešení).
- PRIMME potřebuje na Windows sestavení s MKL; SLEPc nemá sestavení pro Windows; FEAST potřebuje vlastní konturový ovladač.
- Samotný řešič vlastních čísel nedokazuje, že žádný tvar nechybí. Dokazuje to Sturmův počet.

### Vnitřní postup
`feab.analyses._eigen.lowest` a `_sparse`:
1. Posun s: vlastní frekvence s = 1e-9 min(K_ii / M_ii); volné těleso 1e-6 min(K_ii / M_ii) (`SHIFT_REL`, `SHIFT_REL_FREE`).
   Vzpěr používá s = 0, protože K je pozitivně definitní.
2. Jeden rozklad A = K + s B v rslab ve float64.
3. B pozitivně definitní: `scipy.sparse.linalg.eigsh(K, k, M=B, sigma=-s, OPinv=A^-1, which="LM", v0, ncv, tol=0)`;
   B indefinitní: `eigsh(B, k, M=A, Minv=A^-1, which="LA", v0, ncv, tol=0)`. Každé A^-1 je jedno řešení s rozkladem
   bez zpřesňování: rozklad ve float64 je přesný a každou vrácenou dvojici kontroluje její reziduum (viz Kontroly).
   Startovní vektor pochází z pevného semínka (1). `ncv = min(n - 1, max(2k + 1, k + 20))`. tol = 0 znamená strojovou přesnost [5].
4. Zůstanou jen nu > 1e-14 max|nu| (u vzpěru kladné součinitele zatížení).
5. Sturmova mez sigma = max(lambda_k (1 + 1e-7), lambda_k + floor), floor = 64 eps scale, scale = max(K_ii / B_ii).
6. Před počtem se uvolní numerický rozklad A (symbolická analýza zůstane), takže v paměti nikdy nejsou dva rozklady
   současně; opakovaný běh ARPACK rozloží A znovu.
   Počet záporných pivotů K - sigma B se musí rovnat počtu nalezených vlastních čísel pod sigma.
   Je-li počet větší (chybí násobné nebo shlukované vlastní číslo), ARPACK běží znovu s k = počet + 2 vektory.
   Nejvýše 4 pokusy.
7. Když rslab odmítne K - sigma B nebo poruší pivot (sigma u vlastního čísla), sigma se posune nahoru o max(1e-6 |sigma|, floor),
   nejvýše 8krát.

8. Součiny s K, M a B od 20 000 řádků používají paralelní jádro numba (`feab.kernel.spmv`): paralelně po řádcích
   horního trojúhelníku U a jeho transpozice (vytvořené jednou), každý řádek sečtený v pevném pořadí, takže výsledek
   nezávisí na počtu vláken a bit po bitu se rovná součinu SciPy.

Info výsledku zaznamená metodu, posun, počet řešení, Sturmovu mez a pokusy.

### Kontroly
- Sturmův počet menší než počet nalezených: chyba „spurious eigenvalues“.
- Neúplnost po 4 pokusech: `EigenError`.
- Každá dvojice: relativní reziduum ||K phi - lambda B phi|| / max(||K phi||, |lambda| ||B phi||) <= 1e-8 (`RES_TOL`),
  nebo zpětná chyba ||r|| / ((||K||_1 + |lambda| ||B||_1) ||phi||) <= 1e-12 (`BACKWARD_TOL`).
- Téměř nulový tvar (lambda < 1e-6 měřítka, tuhý pohyb, který podpory nechaly volný) nemá smysluplné relativní
  reziduum, proto se posuzuje jen zpětnou chybou. Když má podepřené těleso takové tvary, řešení se zopakuje s posunem
  volného tělesa (1e-6 místo 1e-9 z min(Kii / Mii), `info["zero_modes_shift"]`): s malým posunem je rozklad téměř
  singulární a rezidua pružných dvojic rostou asi na eps lambda / posun. Chybná dvojice dál neprojde.

### Ověření
- `tests/test_modal.py::test_sparse_path_equals_the_dense_solution`: asi 2 300 volných stupňů volnosti, vlastní čísla jako LAPACK s rtol 1e-8 (změřeno 6e-10), součty efektivních hmot s rtol 1e-7.
- `tests/test_modal.py::test_cantilever_against_beam_theory_and_the_repeated_pair`: oba tvary násobné dvojice se najdou (rel 2e-3).
- `tests/test_frame_session.py::test_sparse_modal_finds_both_modes_of_every_repeated_pair`, `test_sparse_buckling_finds_both_loads_of_every_repeated_pair`: shoda s hustým řešením s rtol 1e-8, dvojice s 1e-10.
- `tests/test_frame_session.py::test_a_pair_cut_by_the_mode_count_is_found_by_the_sturm_count`: dvojici rozdělenou požadovaným počtem doplní.
- `tests/test_spmv.py`: paralelní součin se bit po bitu rovná součinu SciPy, pro 1 a 4 vlákna a pro 1 a 3 sloupce.
- Změřeno 29. 11. 2026 (konzola 200 x 20 x 10 mm, 84 007 uzlů, 250 512 volných stupňů volnosti, 10 tvarů, výchozí počet vláken, sdílený počítač):
  vlastní frekvence 44,5 -> 36,6 s, špička paměti stromu procesů 4,29 -> 2,75 GB; frekvence beze změny (FEA Studio na stejné
  síti: 7,8e-11). Většinu zbytku tvoří dva rozklady rslab (každý 9 s).

### Zdroje
1. R. B. Lehoucq, D. C. Sorensen, C. Yang: ARPACK Users' Guide: Solution of Large-Scale Eigenvalue Problems with Implicitly Restarted Arnoldi Methods. SIAM, Philadelphia, 1998. ISBN 978-0-89871-407-4.
2. T. Ericsson, A. Ruhe: The spectral transformation Lanczos method for the numerical solution of large sparse generalized symmetric eigenvalue problems. Mathematics of Computation 35 (152), 1251-1268, 1980.
3. R. G. Grimes, J. G. Lewis, H. D. Simon: A shifted block Lanczos algorithm for solving sparse symmetric generalized eigenproblems. SIAM Journal on Matrix Analysis and Applications 15 (1), 228-272, 1994.
4. K. J. Bathe: Finite Element Procedures, 2. vydání. K. J. Bathe, Watertown MA, 2014 (kontrola Sturmovou posloupností). (vydání neověřeno)
5. Dokumentace SciPy, `scipy.sparse.linalg.eigsh`. https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html
6. Poznámky projektu FEA Studio (`CLAUDE.md`, F14 S0); vlastní měření, ne publikace.

## lapack

### Účel
Hustý LAPACK řeší malé úlohy vlastních čísel úplně: do 600 volných stupňů volnosti u těles (`modal.DENSE_LIMIT`)
a do 900 u rámů (`frame_modal`, `frame_buckling`).

### Metoda
`scipy.linalg.eigh(K, B, subset_by_index=[0, k - 1])` řeší symetricko-definitní zobecněnou úlohu [1].
U vzpěru (B = -K_G indefinitní) FEAB řeší B phi = nu (K + s B) phi pomocí `eigh` a ponechá nu > 0, lambda = 1/nu - s.

### Proč tato volba
Husté řešení dává z podstaty všechna vlastní čísla, takže nepotřebuje Sturmův počet.
U malých úloh je rychlejší než rozklad a Lanczosovy iterace.

### Vnitřní postup
- Řídké matice se převedou na husté pole (K @ I).
- Info výsledku uvádí „dense LAPACK (complete)“, „sturm“: „not needed“.
- Následuje stejná kontrola rezidua jako u ARPACK.

### Kontroly
Reziduum každé dvojice (viz `arpack`).

### Ověření
`tests/test_modal.py::test_sparse_path_equals_the_dense_solution` používá hustou cestu jako referenci.
`tests/test_frame.py::test_modal_simply_supported_timoshenko_and_buckling_euler` spouští hustou cestu rámových typů.

### Zdroje
1. Dokumentace SciPy, `scipy.linalg.eigh`. https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.eigh.html (neověřeno)
2. E. Anderson a kol.: LAPACK Users' Guide, 3. vydání. SIAM, 1999. (neověřeno)

## calculix

### Účel
CalculiX je řešič nelineárních analýz: `nonlinear_static` ([analýzy: nonlinear_static](analyses_nonlinear.md#nonlinear_static):
plasticita, NLGEOM, kroky zatížení, kontakt) a `nonlinear_dynamic` a pro sítě hex20. Skořepiny a 2D řezy ho používají
s nastavením `solver` calculix.
Je také nezávislou křížovou kontrolou vlastních lineárních statických a modálních řešení:
příkaz relace `cross_check(analysis)` vyřeší stejný diskrétní model v CalculiX a vypíše rozdíly.

### Metoda
CalculiX je program metody konečných prvků se vstupním formátem blízkým Abaqusu [1, 2].
Jeho prvek C3D10 používá stejné 4 integrační body jako prvek tet10 ve FEAB.
Jeho napětí v uzlech vznikají stejnou extrapolací napětí z Gaussových bodů do rohů a stejným průměrem přes prvky [2].
Výsledky proto lze porovnat uzel po uzlu.

Co FEAB posílá (modul `feab/backends/calculix/deck.py`), vše z jednoho DiscreteModel:
- uzly a prvky C3D10 (pořadí uzlů tet10 ve FEAB je pořadí C3D10; čísla začínají od 1),
- jeden *MATERIAL na materiál a hustotu: izotropní *ELASTIC (E a nu zpětně z matice 6 x 6), *DENSITY, *EXPANSION,
- vázané stupně volnosti jako *BOUNDARY s předepsanými hodnotami,
- zatížení jako *CLOAD z konzistentních uzlových sil FEAB, takže oba řešiče mají stejný vektor zatížení,
- změnu teploty T - T_ref každého zatěžovacího stavu jako *TEMPERATURE (počáteční teplota 0, *EXPANSION ZERO=0),
- jeden krok *STATIC na zatěžovací stav (OP=NEW: kroky jsou nezávislé), nebo jeden krok *FREQUENCY. Řešič rovnic je SPOOLES.

Co FEAB čte (modul `frd.py`): U a RF z *NODE PRINT v souboru .dat (7 platných číslic),
napětí v uzlech ze souboru .frd (6 platných číslic), tabulku vlastních čísel ze souboru .dat
a tvary kmitů normované hmotností ze souboru .frd.
Reakce podpory = RF - F na jejích stupních volnosti. RF je K u ve všech uzlech.

### Proč tato volba
- Vlastník rozhodl ponechat CalculiX pro nelineární úlohy a nepřidávat jiný program metody konečných prvků.
- Nezávislý program najde chyby, které vlastní kontrola nenajde (například chybný vzorec prvku, který je stále v rovnováze).
- CalculiX má licenci GPL-2.0-only. FEAB má GPL-3.0-or-later, a proto nesmí kód CalculiX linkovat [3].
  FEAB neimportuje ani nelinkuje žádný kód CalculiX a nemá žádný zdrojový soubor CalculiX (test `test_no_calculix_source_in_feab`).
  FEAB zapíše textový vstupní soubor, spustí program ccx jako samostatný proces a čte jeho výstupní soubory.
- code_aster je jediná otevřená náhrada se stejným rozsahem, je ale primárně pro Linux a těžký.
- Nic lineárního se do CalculiX nepřesouvá: jeho řešič rovnic SPOOLES ve FEA Studiu skončil nad asi 584 000 rovnicemi.

### Vnitřní postup
1. `run.find_ccx`: proměnná prostředí FEAB_CCX, jinak sestavení FEA Studia `tools/calculix/**/ccx_spooles[.exe]`
   ve složce FEAB nebo v nainstalovaném FEA Studiu, jinak `ccx_2.23` nebo `ccx` v PATH (`feab.backends.which`: jen
   položky PATH s plnou cestou, nikdy pracovní složka; na Windows jen `.exe` a `.com`).
2. `deck.write_deck` zapíše vstup do pracovní složky. Text uživatele (názvy) jde jen do řádků komentáře a do
   řádku titulku `*HEADING`; množiny a materiály mají číslovaná jména. Text je ASCII, jeden řádek, bez '*' na začátku, ani za mezerami (` *INCLUDE` by byla karta). Čísla mají 13 platných číslic v nejvýše 20 znacích (ccx čte 20 znaků).
3. `run.run_ccx` spustí `ccx -i feab` bez okna, s časovým limitem a kontrolou zrušení, a výstup zapíše do `feab.log`.
   OMP_NUM_THREADS, CCX_NPROC_STIFFNESS a CCX_NPROC_RESULTS dostanou počet vláken.
   SPOOLES dostane více než jedno vlákno jen tehdy, když `ccx -v` vypíše obě značky kontrolované vícevláknové faktorizace sestavení FEA Studia.
4. Čtečky dělí hodnoty .frd podle pevných sloupců 12 znaků (čísla se mohou dotýkat). Šířka čísla uzlu plyne z délky řádku.
5. `check.compare_static` / `compare_modal` vrátí největší relativní rozdíly. Pracovní složka se smaže (`keep_files` ji ponechá).

### Kontroly
- Běh CalculiX skončí chybou s koncem svého logu, když návratový kód není 0, když výstup obsahuje `*ERROR` nebo když chybí „Job finished“.
- Počet bloků výsledků musí být počet zatěžovacích stavů (nebo vlastních čísel).
- Rovnováha CalculiX se vypíše stejnou mírou jako vlastní kontrola (RF - F na volných stupních volnosti).
- Vstup odmítne, co zatím neumí zapsat: anizotropní materiály, vazbové rovnice mezi uzly (šrouby), tepelné modely, modální analýzu s předpětím.
- Meze přesnosti: U a RF mají 7 platných číslic, napětí 6. Proto výchozí meze verdiktu jsou
  U 1e-5, von Mises 1e-4 (obě vůči největší vlastní hodnotě), reakce 1e-5 (vůči největší výslednici podpory nebo celkovému zatížení;
  stav v rovnováze sám o sobě se posuzuje na 1 % součtu |reakce| přes vázané stupně volnosti), frekvence 1e-4, MAC 0,999.
- Modální analýza: pružné tvary se párují podle pořadí; tvary tuhého pohybu volného tělesa se vynechají na obou stranách
  (CalculiX vynechá záporná vlastní čísla ze své tabulky). Skupina stejných frekvencí se porovná jako podprostor.

### Ověření
`tests/test_calculix.py` se sestavením FEA Studia `ccx_spooles.exe` (CalculiX 2.23), strukturované sítě tet10:
- konzola hranol 10 x 10 x 100 mm, síla na konci, tlak, tíha: U 7e-8 ... 3e-7, von Mises 8e-6, reakce 1,7e-6, rovnováha CalculiX 1e-9 ... 6e-9;
- vetknutí + předepsaný posuv + rovnoměrná teplota 120 °C: U 3e-7, von Mises 5e-6, reakce 5e-8;
- teplotní pole tepelné analýzy (20 / 220 °C) přes relaci: U 5e-8, von Mises 4e-6;
- vlastní frekvence konzoly, 6 tvarů: ohybová dvojice 5e-7 / 7e-7, vyšší tvary do 4e-5 (přesnost vlastních čísel CalculiX), MAC > 0,99999;
- ošetření textu ve vstupu (nový řádek a '*' v názvech) a čtečka sloupců .frd bez ccx.

### Zdroje
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, Chichester, 2004. ISBN 978-0-470-85752-6.
2. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.23 (oddíly „Ten-node tetrahedral element (C3D10)“, „*NODE PRINT“, „*FREQUENCY“, „Results format“). https://www.dhondt.de/ccx_2.23.pdf
3. Soubor copyright balíku calculix-ccx v Debianu (GPL-2.0 bez „or later“). https://metadata.ftp-master.debian.org/changelogs/main/c/calculix-ccx/stable_copyright (neověřeno)

## gmsh

### Účel
Gmsh vytváří kvadratickou čtyřstěnovou síť (tet10) geometrie a kvadratické povrchové trojúhelníky (tri6) jejích ploch.
Nastavení `element` hex20 dá strukturovanou síť šestistěnů a klínů (`kernel.md#hex20`).

### Metoda
Geometrie (soubor STEP nebo kvádry) vstupuje do jádra OpenCASCADE v Gmsh [1].
Více objemů se společně fragmentuje (`occ.fragment`), takže dotýkající se díly sdílejí uzly: síť sestavy je konformní.
Prostorový algoritmus je HXT [2] (`Mesh.Algorithm3D` 10) a záložní je Delaunay (1).

### Proč tato volba
- Gmsh je otevřený (GPL), ovladatelný z Pythonu a má vlastní OpenCASCADE.
- HXT je rychlý a paralelní; FEAB používá jedno vlákno, aby stejný vstup dal stejnou síť.
- Netgen je alternativa pod LGPL; nyní se nepoužívá.

### Vnitřní postup
`feab.mesh.worker` běží jako podřízený proces (`python -m feab.mesh.worker job.json`). Gmsh nikdy nežije v relaci.
Nastavení:
- `General.NumThreads` 1 (opakovatelná síť), `Mesh.ElementOrder` 2, `Mesh.SecondOrderLinear` 0 (středové uzly na zakřivené geometrii),
  `Mesh.HighOrderOptimize` 0.
- `Mesh.MeshSizeMax` = nastavení `size` (výchozí 5 mm), volitelně `min_size`, velikosti po dílech v hraničních bodech dílu.
- Když HXT selže, proces síť smaže a použije Delaunay.
- Pořadí uzlů tet10 se převede z Gmsh na CalculiX C3D10: středové uzly 8 a 9 si vymění místo (`GMSH_TO_CCX`).
- Povrchové trojúhelníky mají normálu ven z prvního prvku, ke kterému patří; zaznamená se díl na každé straně.
- Síť se 2 miliony uzlů a více se odmítne (klíče ploch by přetekly).
- Klíč sítě je SHA-256 geometrie, nastavení a obsahu souboru STEP.

- Otisky (`MeshSettings.imprints`: kruh {face, center, radius} kolem normály plochy ve středu, nebo obdélník
  {face, lo, hi} na ploše kolmé k ose): křivky se vloží do plochy (`gmsh.model.mesh.embed`), síť je sleduje a plocha si
  ponechá číslo; výběr s pravidlem `sphere` nebo `box` pak vezme oblast (oblast zatížení nebo podpory bez úpravy CAD).
  Pravidla plane / box / sphere se vyhodnocují na jednom místě, `feab/mesh/rules.py`, pro síťovač i pro
  `feab.discrete.point_rules`.
- Trhliny (`MeshSettings.cracks`: {start, end, direction, length, midside}, `feab/mesh/crack.py`): rovinný pás délky `length` za
  přímým čelem `start` - `end` se změní na šev. Geometrie tam musí mít stěny (těleso rozdělené rovinou trhliny). Uzly pásu se
  zdvojí kromě uzlů na čele, rozhraní se změní na dvě vnější plochy se stejným číslem stěny. Uzly uprostřed hran, které
  začínají na čele, se posunou na `midside` délky hrany: 0,25 = čtvrtinové uzly, přetvoření jako 1 / sqrt(r) [4, 5]; 0,5 = bez
  posunu. Čtyřstěny se čela dotýkají vlastní hranou nebo rohem, takže nevznikají zhroucené stěny s uzly ke sjednocení.
  det J = 0 v rozích na čele bere kontrola kvality jako správný jen u těchto sítí.
- Výměna geometrie (`replace_geometry`): tabulky ploch starého a nového náhledu se spárují (`match_faces`:
  nejbližší těžiště do 5 % velikosti modelu, normála do asi 25 st., plocha do dvojnásobku, plochu žádanou dvakrát
  dostane bližší); čísla ploch ve výběrech a otiscích se přečíslují, plochy bez páru se odeberou a ohlásí. Čísla
  křivek a bodů se nepřečíslují. Výběr, kterému nezbyla žádná plocha, dostane číslo 0, které geometrie nemá: nevybírá nic,
  zatímco prázdný seznam by znamenal všechny vnější plochy a zatížení by šlo na celý díl.
- Soubor přepsaný na místě: projekt si pamatuje obsah souboru, ke kterému čísla ploch patří (`Project.faces_key`;
  výběry a otisky, jejichž plochy byly zvoleny na jiné geometrii, mají vlastní otisk v `Project.faces_keys`).
  `replace_geometry` s tímtéž souborem se porovná s náhledem původního obsahu, dokud je v pracovní složce; bez něj ohlásí,
  že čísla nelze ověřit. Do té doby hlásí kontrola nastavení `geometry_changed`.
### Kontroly
- Jiný typ prvku než požadovaný: návratový kód 3. Žádné těleso: návratový kód 2.
- Povrchový trojúhelník, který nepatří žádnému čtyřstěnu: chyba.
- `Mesh.check`: konečné souřadnice, platné indexy, čísla dílů.
- Sestavení se zastaví na převráceném nebo degenerovaném prvku (nejmenší det J <= 0), viz [jádro: tet10](kernel.md#tet10).

### Ověření
`tests/test_session.py` (označený slow) vytvoří síť konzoly v Gmsh a kontroluje průhyb konce na 2 %.
Rychlé testy používají `tests/helpers.box_mesh` (strukturovanou síť tet10 bez Gmsh).

- `tests/test_imprint.py`: kruh r = 5 na stěně krychle: uzly sítě na kružnici, plocha oblasti pi r^2 na 1e-3 (bez otisku
  odchylka > 5 %), číslo plochy beze změny; plocha obdélníkové oblasti přesně na 1e-9.
- `tests/test_crack_mesh.py`: šev zdvojí uzly pásu a čelo nechá spojené, obě líce míří ven, uzly leží ve čtvrtině, odmítnutí.
  Přesnost K: `modules/feab-fracture`.
- `tests/test_replace_geometry.py`: výběr a otisk sledují horní plochu kvádru, který se přečísloval a zvýšil; plocha,
  která zmizela, vyprázdní svůj výběr; `match_faces` odmítne otočenou normálu a pětinásobnou plochu;
  soubor STEP přepsaný na místě s jiným pořadím těles; výběr bez ploch nevybírá nic.
### Zdroje
1. C. Geuzaine, J.-F. Remacle: Gmsh: A 3-D finite element mesh generator with built-in pre- and post-processing facilities. International Journal for Numerical Methods in Engineering 79 (11), 1309-1331, 2009.
2. C. Marot, J. Pellerin, J.-F. Remacle: One machine, one minute, three billion tetrahedra. International Journal for Numerical Methods in Engineering, 2019, doi:10.1002/nme.5987. (ročník a strany neověřeny)
3. Referenční příručka Gmsh. https://gmsh.info/doc/texinfo/gmsh.html
4. R. D. Henshell, K. G. Shaw: Crack tip finite elements are unnecessary. International Journal for Numerical Methods in Engineering 9, 495-507, 1975.
5. R. S. Barsoum: On the use of isoparametric finite elements in linear fracture mechanics. International Journal for Numerical Methods in Engineering 10, 25-37, 1976.

## local_refinement

### Účel
Místní zjemnění zmenší prvky ve zvolených oblastech sítě: v koulích, na plochách výběrů a ve špičkách napětí statického výsledku.

### Metoda
Pole velikosti Gmsh [1] dávají podkladovou velikost prvku:
- koule {center, radius, size, transition}: pole `Ball` (VIn = velikost uvnitř, VOut = globální velikost, Thickness = přechod);
- velikost na plochách {selection, size, transition}: pole `Distance` (SurfacesList = geometrické plochy výběru, Sampling 100)
  a pole `Threshold` (SizeMin = velikost ve vzdálenosti 0, SizeMax = globální velikost ve vzdálenosti `transition`);
- pole `Min` ze všech je podkladová síť. Globální `size` dále omezuje prvky (`Mesh.MeshSizeMax`).

### Proč tato volba
- Pole Gmsh zjemní síť bez změny geometrie. Stejná pole slouží koulím i plochám.
- Plynulý růst (přechod) udrží kvalitu prvků; skok z jemné na hrubou síť dělá ploché čtyřstěny.
- Hrany nelze adresovat: výběr obsahuje jen plochy. Zjemnění u hrany je velikost na sousedních plochách, nebo koule.

### Vnitřní postup
- Výchozí přechod = (globální velikost - místní velikost) / 0,4 (`worker.GROWTH`): velikost roste o 0,4 mm na mm.
- Geometrické plochy výběru: proces nejprve vytvoří síť ploch v globální velikosti, použije pravidla `resolve_selection` na
  uzly každé plochy (jen vnější plochy, čísla ploch, díly, rovina, kvádr: každý uzel musí vyhovět), síť smaže a potom síťuje
  s poli. Nalezené plochy jsou v info sítě (`refinement`).
- Bez zjemnění se žádné pole nevytvoří: síť je stejná jako dříve.
- Jedno vlákno (`General.NumThreads` 1): stejné nastavení dá stejnou síť.
- `refine_hot_spots(analysis, count, radius, size, case, mesh, replace)`: `count` uzlů s nejvyšším napětím von Mises
  statického výsledku, alespoň `radius` od sebe (výchozí 2 x globální velikost), dostane koule velikosti `size` (výchozí
  globální velikost / 4). FEAB nemá klasifikaci singularit, proto špičky na hranách podpor, u bodových sil a u vnitřních hran
  NEJSOU vyloučeny. Zkontrolujte je pomocí [jádro: mesh_convergence](kernel.md#mesh_convergence).

### Kontroly
- Zjemnění ploch, jehož výběr nemá žádnou geometrickou plochu: chyba síťování.
- Neznámý výběr ve zjemnění ploch: stav sítě je input_missing.

### Ověření
- `tests/test_meshes.py::test_refinement_sphere_and_face_size_reduce_the_elements`: kvádr 40 x 20 x 20 mm, globální velikost 5 mm,
  koule poloměru 4 mm s velikostí 1 mm, velikost 1,5 mm na ploše x = 40. Medián průměrné délky hrany: 1,40 mm v kouli,
  1,84 mm u plochy, 4,13 mm daleko, 5,28 mm v nezjemněné síti. Druhé síťování dá stejné uzly.
- `tests/test_meshes.py::test_convergence_flags_the_clamped_edge_and_hot_spot_refinement`: koule ve špičkách leží u vetknutého konce; nová síť má více než 1,5násobek prvků.

### Zdroje
1. Gmsh reference manual, oddíl „Specifying mesh element sizes“ a seznam polí (Ball, Distance, Threshold, Min). https://gmsh.info/doc/texinfo/gmsh.html
