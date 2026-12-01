# Zpracování výsledků

Výsledky odvozené z vyřešených analýz: kombinace zatěžovacích stavů a obálky, výsledky podél přímky a linearizace
napětí, síly v řezu, odhad chyby, submodely a posouzení plasticity. Kód: `feab/post/combinations.py`,
`feab/post/path.py`, `feab/post/section.py`, `feab/post/error_estimate.py`, `feab/post/plasticity.py`,
`feab_plugins/submodel.py`, `feab/app/combine.py`, `feab/app/evaluate.py`.

## combinations

### Účel
Kombinace zatěžovacích stavů lineární statické analýzy: uživatelské kombinace (součinitel pro každý stav) a kombinace
podle EN 1990 vytvořené z kategorie zatížení každého stavu.

### Metoda
Superpozice: pro kombinaci se součiniteli w_c je U = sum w_c U_c, S = sum w_c S_c (tenzor napětí), dT = sum w_c dT_c,
reakce se sečtou stejně; von Mises z kombinovaného tenzoru. Kombinace se připojí ke stavům výsledku, takže každý
nástroj, který čte stavy (pole, přehled, hot-spoty, protokol, únava), je převezme.

EN 1990 (`en1990_combinations`), zatížení stavu: stálé G, proměnné Q (psi0, psi1, psi2 z tabulky A1.1 podle třídy,
nebo tři čísla), mimořádné A; proměnné stavy jedné vylučovací skupiny nikdy nepůsobí současně.
- MSÚ 6.10: gamma_G G + gamma_Q Q_1 + gamma_Q psi0,i Q_i, jedna kombinace pro každé hlavní Q_1, všechna G s gamma_G,sup = 1,35
  nebo všechna s gamma_G,inf = 1,0, a samotné G; 6.10a: gamma_G G + gamma_Q psi0 sum Q; 6.10b: xi gamma_G,sup G + gamma_Q Q_1 +
  gamma_Q psi0 Q_i.
- Mimořádná 6.11b: G + A_d + psi1,1 (nebo psi2,1) Q_1 + psi2,i Q_i.
- MSP charakteristická 6.14b: G + Q_1 + psi0 Q_i; častá 6.15b: G + psi1 Q_1 + psi2 Q_i; kvazistálá 6.16b: G + psi2 sum Q.

### Proč tato volba
- Výsledky lineární analýzy se sčítají přesně; řešení kombinace by stálo jedno řešení a dalo stejné pole.
- Každé proměnné zatížení se bere jako nepříznivé (působí se svým součinitelem); kombinace bez něj existují také, protože
  každé proměnné zatížení je jednou hlavní a vytvoří se i samotné G. Příznivé části stálého zatížení (gamma_G,inf na
  některá G, gamma_G,sup na jiná) se nevytvářejí: rozdělte takový stav na dva, nebo kombinaci přidejte ručně.

### Vnitřní postup
- Kombinace patří do `Analysis.combinations` (název, součinitele, druh); vytvořené nesou svůj druh (ULS, ULS accidental,
  SLS characteristic, SLS frequent, SLS quasi-permanent) a `replace` odstraní jen je.
- Nulové součinitele se vynechají; stejné kombinace se vytvoří jednou; nejvýše 2000.
- Síly šroubů a zpráva o svěrné síle se nekombinují (info ponechá stavy).

### Kontroly
- Kombinace mimo `static`, s neznámým stavem, bez součinitele nebo se jménem stavu či jiné kombinace:
  `DiscretizationError` / `CommandError`.
- Třída psi, která není v tabulce a nejsou to tři čísla v 0 ... 1: `CombinationError`.

### Ověření
- `tests/test_combinations.py::test_a_combination_is_the_superposition_of_its_cases`: U, S, von Mises a reakce.
- `test_en1990_uls_and_sls_factors`, `test_en1990_610ab_accidental_and_exclusive_groups`: součinitele výrazů.
- `test_session_generates_combinations_and_the_envelope_names_the_governing_case`.

### Zdroje
1. ČSN EN 1990:2004 + A1 Eurokód - Zásady navrhování konstrukcí, 6.4.3, 6.5.3, tabulka A1.1, A1.2(B). (neověřeno)

## envelope

### Účel
Největší (nebo nejmenší) hodnota uzlového pole přes stavy nebo kombinace a který stav kde rozhoduje.

### Metoda
V každém uzlu e = max_c v_c (nebo min); rozhodující stav = argmax. Přes: kombinace, stavy nebo vše, případně jen
kombinace jednoho druhu.

### Proč tato volba
- Obálka požadovaného pole v uzlech (von Mises, složka, |U|) je to, co čte posouzení; obálka složek tenzoru by míchala
  stavy a nebyla by stavem napjatosti.

### Vnitřní postup
- Vrací extrém, jeho uzel a bod, rozhodující stav a stavy, které rozhodují v nejvíce uzlech.

### Kontroly
- Výsledek není statický, neznámé pole, žádný stav k obálce: `CommandError`.

### Ověření
- `tests/test_combinations.py::test_session_generates_combinations_and_the_envelope_names_the_governing_case`.

### Zdroje
1. ČSN EN 1990:2004, 6.4.3 (návrhová hodnota z rozhodující kombinace). (neověřeno)

## path_results

### Účel
Uzlová pole na přímce skrz model (průběh přes stěnu, přes nosný průřez) a pro statický výsledek linearizace napětí na
ní: membránové, ohybové a špičkové napětí linie klasifikace napětí (tlakové nádoby, ASME VIII-2 příloha 5-A,
EN 13445-3 příloha C).

### Metoda
n rovnoměrně rozložených bodů z A do B; každý se najde ve svém prvku tet10 a uzlová pole se interpolují tvarovými
funkcemi. Linearizace každé složky tenzoru sigma(s), s v [0, t]:
sigma_m = 1/t int sigma ds, sigma_b = 6/t^2 int sigma (t/2 - s) ds (v s = 0, - sigma_b v s = t),
sigma_p(s) = sigma(s) - sigma_m - sigma_b (1 - 2 s/t). Integrály složeným Simpsonovým pravidlem (přesně pro kvadratické
napětí). Ekvivalentní napětí (von Mises a Tresca) membránového tenzoru, membránového + ohybového, celkového a špičkové
části na obou koncích.

### Proč tato volba
- Linearizace složek a ekvivalent linearizovaného tenzoru je postup norem; linearizace ekvivalentního napětí by nebyla
  tenzor.
- Uzlová napětí jsou průměrovaná rekonstrukce FEAB; čára přes málo prvků dá hrubý průběh: použijte 3 a více prvků přes
  tloušťku.

### Vnitřní postup
- Ohyb se počítá pro všech šest složek; normy v některých vydáních vynechávají smyk přes tloušťku (když na tom záleží,
  čtěte hodnoty složek).
- Složky napětí jsou v pořadí FEAB xx, yy, zz, xy, xz, yz (názvy polí Sxz a Syz ho sledují).

### Kontroly
- Bod dál mimo síť, než je tolerance (5 % velikosti prvku): `CommandError` s bodem.
- Začátek rovný konci, méně než 3 body: `CommandError`.

### Ověření
- `tests/test_path.py::test_simpson_and_the_linearization_of_known_fields`: lineární pole nemá špičku, kvadratické má
  přesný průměr a špičku.
- `test_thick_tube_linearization_matches_lame`: obvodová membrána p a / (b - a) na 0,5 %, ohyb Lamého pole na 2 %.
- `test_the_shear_fields_carry_the_kernel_order`.

### Zdroje
1. ASME Boiler and Pressure Vessel Code, Section VIII Division 2, Annex 5-A (Linearization of stress results). (neověřeno)
2. EN 13445-3:2021, příloha C (kategorizace napětí). (neověřeno)

## section_force

### Účel
Síla a moment přenášené řezem modelu (rovina nebo rozhraní dílů): vnitřní síly hřídele, oka, šroubované příruby, tok
zatížení konstrukcí; kontrola řezu submodelu.

### Metoda
Kladná strana E+ = prvky, jejichž těžiště leží na straně normály roviny (v zadaných dílech), nebo prvky zadaných dílů.
Uzly řezu = uzly, které E+ sdílí se zbytkem. Vnitřní uzlové síly samotného E+ (včetně teplotního přetvoření) v uzlech
řezu jsou síla záporné strany na kladnou: T = sum f+, M = sum (x - p) x f+. Normálová síla N = - T . n (tah kladný),
posouvající síla, krut M . n, ohybový moment.

### Proč tato volba
- Uzlové síly prvků splňují rovnováhu volného tělesa E+ přesně pro libovolnou síť (rovina mezi stěnami prvků dá
  zubatý řez, stále přesný).
- Integrace uzlových napětí přes řez by nesla chybu rekonstrukce napětí.

### Vnitřní postup
- Plošné pružiny, tuhé plochy a FE šrouby, které řez kříží, nejsou síly prvků a nepočítají se.
- Zatížení nebo podpora v uzlech řezu se rozdělí mezi strany tak, jak je rozdělí síly prvků.

### Kontroly
- Řez bez prvku na jedné straně nebo bez společného uzlu: `CommandError`.

### Ověření
- `tests/test_section.py`: řez konzolou dá posouvající sílu P a moment P (L - z) na 1e-9, rozhraní dvou dílů je rovné
  rovinnému řezu, ohřátá tyč mezi posuvnými podporami nese - E alpha dT A na 1e-9.

### Zdroje
1. K. J. Bathe: Finite Element Procedures, 2. vydání, 2014 (uzlové síly prvků). (neověřeno)

## error_estimate

### Účel
Odhad chyby diskretizace lineárního statického výsledku v energetické normě, celkem a po prvcích: kde zjemnit, a číslo
do protokolu vedle GCI konvergence sítě.

### Metoda
Zienkiewicz-Zhu: sigma_h = C (B u - alpha dT) ve 4 Gaussových bodech, sigma* = rekonstruovaná uzlová napětí
interpolovaná tvarovými funkcemi; ||e||_e^2 = int (sigma* - sigma_h)^T C^-1 (sigma* - sigma_h) dV, ||u||_e^2 = int
sigma_h^T C^-1 sigma_h dV (čtyřbodové pravidlo). eta = sqrt(sum ||e||^2 / (sum ||u||^2 + sum ||e||^2)); indikátor
eta_e = ||e||_e / sqrt(celkem / m) (1 = rovnoměrný podíl).

### Proč tato volba
- Rekonstrukce extrapolací a průměrem v uzlech je původní odhad ZZ; superkonvergentní rekonstrukce (SPR) by byla
  ostřejší, ale potřebuje okolí každého uzlu.
- Energetická norma je norma, kterou řešení MKP minimalizuje; lokální chyby napětí v singularitách se ukážou jako velké
  eta_e, které se zjemněním neklesají.

### Vnitřní postup
- Prvky po blocích 20000 (vektorizovaně, bez matice).
- Výstup: eta pro každý stav, prvky s největším eta_e (těžiště, díl), počet nad 2.

### Kontroly
- Analýza není statická, neznámý stav: `CommandError`.

### Ověření
- `tests/test_error_estimate.py`: napětí v Gaussových bodech se rovnají rekonstrukci jádra; rovnoměrný tah má eta
  < 1e-9; eta konzoly klesá monotónně při třech zjemněních; příkaz určí vetknutý konec jako první.

### Zdroje
1. O. C. Zienkiewicz, J. Z. Zhu: A simple error estimator and adaptive procedure for practical engineering analysis.
   Int. J. Numer. Methods Eng. 24 (1987) 337-357. (neověřeno)

## submodel_boundary

### Účel
Podrobný model oblasti (zaoblení, paty svaru, díry) řízený posuvy hrubého globálního modelu na jeho řezných plochách.

### Metoda
Submodel je analýza na pojmenované síti: jemnější síti, síti některých dílů (`MeshSettings.parts`) nebo vlastní geometrie
(`MeshSettings.geometry`). Relace přenese globální statický výsledek do uzlů submodelu tvarovými funkcemi tet10
globální sítě (`feab.mesh.transfer`); řezné plochy dostanou tyto posuvy (hodnota v každém uzlu, `Context.fix`). Jedna
analýza submodelu sleduje jeden stav nebo kombinaci globální analýzy.

### Proč tato volba
- Řezné hranice řízené posuvy jsou klasické submodelování (interpolace řezné hranice); hranice řízené silami potřebují
  navíc podporu proti tuhému pohybu.
- Předepsané hodnoty FEAB jsou jedna sada pro všechny stavy, stav na analýzu tedy ponechá řešič beze změny.

### Vnitřní postup
- `parts`: síťovač zasíťuje všechny díly a ponechá prvky zadaných; bývalá rozhraní se stanou vnějšími plochami.
- Zatížení uvnitř submodelu (tlak, tíha, teplota) se zadávají v jeho vlastním stavu.
- St. Venant: řez musí ležet daleko od detailu; porovnejte reakci řezu se `section_force` globálního modelu.

### Kontroly
- Zdroj, který není statický výsledek, neznámý stav, výsledky, které nesedí na uzly: `DiscretizationError`.
- Zdroj s FE šrouby nebo otevřenými kontakty na jiné síti: přenos ho odmítne.

### Ověření
- `tests/test_submodel.py::test_a_submodel_on_the_same_nodes_reproduces_the_global_solution`: U a S rovné globálnímu
  řešení, reakce řezu rovná síle v řezu globálního modelu.
- `test_mesh_of_some_parts_only` (pomalý, Gmsh).

### Zdroje
1. A. K. Cormier, B. R. Smallwood, G. B. Sinclair, G. Meda: Aggressive submodelling of stress concentrations.
   Int. J. Numer. Methods Eng. 46 (1999) 889-909. (neověřeno)

## plasticity_assessment

### Účel
Lokální pružně-plastické napětí a přetvoření ve špičkách napětí lineárního výsledku nad mezí kluzu (vruby, zaoblení):
rychlá kontrola před nelineární analýzou a přetvoření pro mezní přetvoření.

### Metoda
Monotónní křivka eps(s) = s / E + eps_p(s), eps_p po částech lineární: bilineární z Re a plastic_Et (H = E Et / (E - Et)),
nebo tabulka plastic_curve (poslední sklon pokračuje). Pružné napětí von Mises e:
Neuber s eps(s) = e^2 / E; Glinka s^2 / (2E) + int s d eps_p = e^2 / (2E). Řešeno půlením intervalu (s <= e); na
dokonale plastické prodlevě s = napětí prodlevy a přetvoření z pravidla.

### Proč tato volba
- Obě pravidla ohraničují lokální přetvoření (Neuber shora, Glinka zdola) pro lokální plastickou zónu; jednoosá křivka
  s ekvivalentním napětím je nejjednodušší víceosé použití (Hoffmann-Seeger bez poměru napětí).
- Stejná data materiálu jako nelineární statika, obě se tedy dají porovnat.

### Vnitřní postup
- Špičky nad Re v každém stavu, nejméně `radius` od sebe (`pick_hotspots`); materiál dílu každého uzlu.
- Díl, jehož podíl uzlů nad Re přesáhne `plastic_zone_limit` (5 %), dostane varování: nejde o lokální zónu.
- `strain_limit` > 0 posoudí přetvoření podle Neubera; lokální napětí nad Rm se označí.

### Kontroly
- Materiál bez Re a bez plastic_curve, křivka, která neroste, Et >= E: hlášeno v uzlu.
- Výsledek není statický: `CommandError`.

### Ověření
- `tests/test_plasticity_assessment.py`: bilineární uzavřené tvary obou pravidel na 1e-9, přetvoření dokonale
  plastického materiálu, tabulka rovná bilineární křivce, příkaz na konzole za mezí kluzu.

### Zdroje
1. H. Neuber: Theory of stress concentration for shear-strained prismatical bodies with arbitrary nonlinear stress-strain
   law. J. Appl. Mech. 28 (1961) 544-550. (neověřeno)
2. K. Molski, G. Glinka: A method of elastic-plastic stress and strain calculation at a notch root. Mater. Sci. Eng. 50
   (1981) 93-100. (neověřeno)


## margins

### Účel
Tabulka rezerv bezpečnosti (MoS) konstrukce kosmického prostředku ve tvaru ECSS-E-ST-32-10: pro každý díl a mezní
zatěžovací stav rezerva vůči mezi kluzu a mezi pevnosti se součiniteli bezpečnosti, modelovým, projektovým
a kvalifikačním součinitelem, rozhodující stav každého dílu a nejmenší rezerva; kvazistatická zatížení při startu
(osové a příčné g současně) ze tří jednotkových stavů.

### Metoda
- Návrhové napětí sigma_d = KM KP KQ sigma_vM(mezní zatížení); MoS_yield = Re / (FOSY sigma_d) - 1,
  MoS_ultimate = Rm / (FOSU sigma_d) - 1 v místě největšího napětí von Mises každého dílu (Re, Rm materiálu dílu).
  Rezerva >= 0 vyhovuje.
- Kvazistatická zatížení: statické stavy 1 g ve směrech +x, +y, +z (`unit_cases`); zrychlení (gx, gy, gz) [g] má tenzor
  napětí gx S_x + gy S_y + gz S_z (superpozice) a z něj napětí von Mises. Generované vektory (`qsl_vectors`): osové +-a
  s příčným l v `directions` směrech příčné roviny, samotné osové +-a a samotné příčné l.

### Proč tato volba
- Součinitele projektu závisí na způsobu ověření (kvalifikační nebo protoletový model, zkouška nebo jen výpočet) podle
  ECSS-E-ST-32-10; jsou to vstupy. Výchozí FOSY 1,1 a FOSU 1,25 jsou obvyklé hodnoty kovových konstrukcí ověřených
  kvalifikační zkouškou.
- Von Mises je podmínka plasticity tvárných kovů; rezerva k mezi pevnosti se stejným napětím je obvyklý tvar pružného
  výpočtu. Kompozity, vložky, šrouby a vzpěr potřebují vlastní kritéria (zde nejsou).
- Tři jednotkové stavy a superpozice dají každý směr příčného zatížení bez statického stavu pro každou kombinaci.

### Vnitřní postup
- `feab/post/margins.py` (numerika), příkaz relace `margins` v `feab/app/evaluate.py` (jen čtení).
- `exclude` = výběry, jejichž uzly a uzly do vzdálenosti `exclude_radius` mm se nepočítají (singularity napětí
  u podpor a bodových zatížení); `parts` omezí tabulku.
- Díl, jehož materiál nemá Re nebo Rm, nedostane rezervu, jen poznámku.

### Kontroly
- Součinitel menší než 1: `CommandError`. `unit_cases` bez x, y a z nebo bez axial_g / lateral_g: `CommandError`.
- Výsledek, který není statický s napětím: `CommandError`.

### Ověření
- `tests/test_margins.py`: tyč na posuvných podporách v rovnoměrném tahu (sigma = F / A přesně): obě rezervy na 1e-9
  s FOSY 1,25, FOSU 1,4, KM 1,1; totéž s KQ 1,25 nevyhoví; QSL 7,5 g osově s 3 g příčně z jednotkových stavů:
  rozhodující napětí 7,5 sigma_1 a jeho rezerva na 1e-9, 26 vektorů zatížení; vyloučení zatížené plochy; vektory QSL
  a rozhodující řádek.

### Zdroje
1. ECSS-E-ST-32-10C Rev.2: Space engineering - Structural factors of safety for spaceflight hardware. ESA-ESTEC, 2019.
   (neověřeno)
2. ECSS-E-HB-32-26A: Spacecraft mechanical loads analysis handbook. ESA-ESTEC, 2013. (neověřeno)


## sine_assessment

### Účel
Vyhodnocení sinusových vibrací kosmického prostředku nebo jednotky v sondě (místo uchycení jednotky, rozhraní):
hledání rezonancí při nízké úrovni, odezva proti kvalifikační úrovni jednotky nebo dovolené hodnotě a primární notching
vstupu, který udrží odezvu na této mezi.

### Metoda
- Odezva na jednotkový vstup H(f) = |odezva(f)| / vstup(f) z průběhů sondy harmonické analýzy se sinusovým buzením
  základny (`input_g`); vektorová veličina jako jedna složka nebo velikost výslednice sqrt(součet |a_c|^2).
- Rezonance: lokální maxima H nad `min_amplification`; Q = f0 / (f2 - f1) z bodů polovičního výkonu
  H = H(f0) / sqrt 2 na obou stranách (lineární interpolace mezi body frekvence).
- Mez (číslo nebo tabulka interpolovaná log-log): rezerva 20 log10(mez / odezva) dB; součinitel zářezu
  min(1, mez / odezva), zářezový vstup = vstup x součinitel (odezva je lineární ve vstupu, takže odezva po zářezu je
  min(odezva, mez)); pásma zářezů s hloubkou a úrovní vstupu po zářezu.

### Proč tato volba
- Průběhy sond už obsahují komplexní odezvu na každé frekvenci, vyhodnocení tedy nepotřebuje nový výpočet.
- Primární notching podle meze odezvy je obvyklá praxe sinusových zkoušek (ECSS-E-HB-32-26): profil vstupu po zářezu
  lze porovnat s profilem zkušebny i komerčního řešiče.
- Velikost výslednice je horní mez každého směru; složka dává hodnotu v ose zkoušky.

### Vnitřní postup
- `feab/post/sine.py` (numerika, také interpolace tabulek log-log `loglog` budicích funkcí), příkaz relace
  `sine_assessment` v `feab/app/evaluate.py` (jen čtení).
- Jeden zatěžovací stav analýzy (výchozí první); bez `input_g` (buzení silou) je H samotná odezva.
- Maximum na konci frekvenčního rozsahu se označí (`at_range_end`): rezonance není rozlišená.

### Kontroly
- Výsledek, který není harmonický se sondami, neznámá sonda, veličina, složka nebo stav: `CommandError`; záporná mez:
  `CommandError`.

### Ověření
- `tests/test_sine.py::test_resonance_search_on_the_single_dof_transmissibility`: maximum přenosu soustavy s jedním
  stupněm volnosti na frekvenci z uzavřeného tvaru (1e-3), zesílení 1 / (2 zeta) (2e-3), Q = 1 / (2 zeta) (2 %).
- `test_notching_keeps_the_response_at_the_limit`: odezva po zářezu <= mez, hloubka = 20 log10(mez / maximum), vstup
  mimo pásmo beze změny.
- `test_command_on_the_cantilever`: harmonické buzení 0,5 g konzoly z `test_response`: první ohybová rezonance (2e-3),
  Q = 1 / (2 zeta) (5 %), mez 1/4 maxima dá rezervu -12,04 dB, pásmo kolem rezonance se součinitelem 0,25 a vstupem
  0,125 g v maximu; tabulka meze napětí bez zářezu.

### Zdroje
1. ECSS-E-HB-32-26A: Spacecraft mechanical loads analysis handbook. ESA-ESTEC, 2013 (sinusová zkouška, notching). (neověřeno)
2. NASA-HDBK-7004C: Force limited vibration testing. NASA, 2012. (neověřeno)
3. W. T. Thomson, M. D. Dahleh: Theory of Vibration with Applications. Prentice Hall, 1998 (šířka pásma polovičního výkonu).


## steel_check

### Účel
Posouzení prutů ocelového rámu ve tvaru EN 1993-1-1 z vyřešené analýzy `frame_static`: třída průřezu, únosnost
průřezu, vzpěr a klopení a jejich interakce, pro každý prut a zatěžovací stav.

### Metoda
- Pro každý prut a stav: N_Ed = největší tlak po délce prutu, M_y,Ed a M_z,Ed = největší |M|, V_Ed = největší |V|; psi =
  poměr koncových momentů (menší ku většímu se znaménkem; žádný, když největší moment leží v poli).
- Třída (tabulka 5.2, eps = sqrt(235 / fy)): průřezy I (přečnívající pásnice 9 / 10 / 14 eps, stojina 72 / 83 / 124 eps
  v ohybu, 33 / 38 / 42 eps v tlaku), stěny RHS c = b - 3 t, CHS d / t <= 50 / 70 / 90 eps^2; ostatní tvary třída 3
  předpokládána; třída 4 označena (účinné průřezy nejsou zahrnuty).
- Únosnosti: N_Rk = A fy, M_Rk = W_pl fy (třída 1, 2) nebo W_el fy (třída 3), V_pl,Rd = A_v fy / (sqrt 3 gamma_M0);
  posouzení průřezu N / N_Rd + M_y / M_y,Rd + M_z / M_z,Rd <= 1 (6.2.1(7)), V / V_pl,Rd <= 1.
- Vzpěr (6.3.1): chi křivky podle tabulky 6.2, L_cr = k L (k pro každý prut, výchozí 1).
- Klopení průřezů I (6.3.2.2): M_cr = C1 pi^2 E I_z / (k L)^2 sqrt(I_w / I_z + (k L)^2 G I_t / (pi^2 E I_z)),
  C1 = 1,88 - 1,40 psi + 0,52 psi^2 <= 2,70 (1,0 s největším momentem v poli), křivka podle tabulky 6.4; uzavřené a plné
  průřezy a podepřené pruty chi_LT = 1.
- Interakce (6.3.3, příloha B): rovnice 6.61 a 6.62 s C_m = 0,6 + 0,4 psi >= 0,4 (1,0 s největším momentem v poli), k podle
  tabulky B.1 (nejsou náchylné ke zkroucení) nebo B.2.

### Proč tato volba
- Výsledky rámu obsahují síly v prutech, průřezy mají Wpl, Wel, Iw, It a rozměry: posouzení plyne bez dalšího modelu,
  stejně jako dimenzování prutů v programech pro rámy.
- Posouzení průřezu 6.2.1(7) je konzervativní lineární součet (plastická interakce 6.2.9 by pro třídu 1, 2 dala více).
- C1 podle koncových momentů a C_m = 1 pro momenty v poli jsou obvyklá zjednodušení na bezpečné straně.

### Vnitřní postup
- `feab/post/steel_check.py` (numerika, `chi_buckling` kalkulačky vzpěru), příkaz relace `steel_check` v
  `feab/app/evaluate.py` (jen čtení): fy = Re materiálu průřezu, G = E / (2 (1 + nu)), gamma_M0 = gamma_M1 = 1,0 (lze
  změnit); `buckling` {prut: {ky, kz, k_LT}}, `restrained` pruty bez klopení; zakřivené pruty se neposuzují.
- Nezahrnuto: průřezy třídy 4, snížení fy tlustých částí (t > 40 mm), kroucení, místní zavedení zatížení, klopení
  jednoose symetrických průřezů (z_j), boulení stojin ve smyku.

### Kontroly
- Materiál bez Re: `CommandError`; výsledek, který není rámový: `CommandError`.

### Ověření
- `tests/test_steel_check.py::test_pinned_column_buckles_about_the_weak_axis`: IPE 200, L = 3 m, 100 kN: třída 1, křivky
  a / b, chi_z shodné s kalkulačkou vzpěru (1e-9), 6.62 = N / N_b,Rd (1e-6).
- `test_uniform_moment_beam_lateral_torsional_buckling`: IPE 200, L = 4 m, koncové momenty 20 kNm: psi = 1, M_cr ručně
  (1e-6), chi_LT křivky a (1e-9); podepřený nosník má chi_LT = 1 a menší 6.61.
- `test_section_classes_and_curves`: IPE 200 třída 1, štíhlý svařovaný I třída 4 (stojina), CHS 100 x 1,6 třída 2 v S235
  a třída 4 v S355, prut třídy 4 nevyhoví.

### Zdroje
1. EN 1993-1-1:2005 Eurokód 3: Navrhování ocelových konstrukcí - Obecná pravidla a pravidla pro pozemní stavby (tabulky
   5.2, 6.1, 6.2, 6.4, 6.3.1, 6.3.2.2, 6.3.3, příloha B). (neověřeno proti textu: součinitele přílohy B z literatury)
2. ECCS: Rules for Member Stability in EN 1993-1-1, Background documentation and design guidelines. ECCS No. 119, 2006.
   (neověřeno)
3. Přibližný vztah C1 = 1,88 - 1,40 psi + 0,52 psi^2: např. SN003 (Access Steel), NCCI: Elastic critical moment for LTB.
   (neověřeno)
