# Kalkulátory: šrouby, svary, desky

Podoba výsledku a znaménková konvence: [kalkulátory: pruty](analytic_members.md).

Svar je čára s účinnou tloušťkou a; síť nemá tělesa svarů.

## bolt_joint

### Účel
Jeden centrický šroubový spoj podle VDI 2230 část 1: poddajnosti, součinitel zatížení, montážní předpětí a utahovací moment, sedání,
teplotní změna předpětí, zbytková svěrná síla, prokluz, provozní napětí, únava, tlak pod hlavou a stržení závitu.
Volitelně únosnosti šroubu podle EN 1993-1-8:2005.

### Metoda
VDI 2230 část 1:2015 [1], centrické sevření a zatížení:
- Poddajnost šroubu delta_S = součet částí: hlava l_SK / (E A_N) s l_SK = 0,5 d (šestihran) nebo 0,4 d (válcová hlava s vnitřním šestihranem),
  části dříku L / (E A), volný závit l / (E A_d3), zašroubovaný závit 0,5 d / (E A_d3), matice 0,4 d / (E_M A_N) nebo závit v díře 0,33 d / (E_M A_N).
- Sevřené díly: deformační kužel s tan(phi) podle směrnice:
  průchozí šroub (DSV) 0,362 + 0,032 ln(beta_L / 2) + 0,153 ln y, šroub zašroubovaný do závitu (ESV) 0,348 + 0,013 ln beta_L + 0,193 ln y,
  beta_L = l_K / d_W, y = D_A / d_W se skutečným vnějším průměrem D_A základního tělesa.
- Dva kužely vycházejí z obou dosedacích ploch (každý se svým dosedacím průměrem a stejným úhlem) a setkají se; kde kužel
  dosáhne D_A, pokračuje jako pouzdro. delta_P se integruje přesně vrstvu po vrstvě s E každé vrstvy.
- Součinitel zatížení Phi_K = delta_P / (delta_S + delta_P); spoj se závitem v díře Phi_K = (delta_P + delta_M) / (delta_S + delta_P).
  Phi_n = n Phi_K; F_SA = Phi_n F_A, F_PA = (1 - Phi_n) F_A.
- Montážní předpětí F_M,zul = A_0 nu R_p0.2 / sqrt(1 + 3 [3/2 d_2/d_0 (P / (pi d_2) + 1,155 mu_G)]^2);
  moment M_A = F_M (0,16 P + 0,58 d_2 mu_G + mu_K D_Km / 2), D_Km = (d_W + d_h) / 2.
- f_Z z tabulky podle drsnosti: závit + dosedací plochy + vnitřní styky; s příčným zatížením F_Q platí větší hodnoty
  tabulky (drsnost 10 až 40 um: 3 + 2 x 4,5 + 2,5 um místo 3 + 2 x 3 + 2). (Všechny hodnoty tabulky ověřeny podle [15].)
- Sedání F_Z = f_Z / (delta_S + delta_P). Teplotní změna předpětí pro každý teplotní stav:
  dF_Vth = (alpha_S dT_S l_K - suma alpha_i t_i dT_P) / (delta_S + delta_P), kladná = ztráta.
- Zbytková svěrná síla F_KR,min = F_M,max / alpha_A - F_PA - F_Z - dF_Vth (největší ztráta); F_S,max = F_M,max + F_SA + největší nárůst.
- Provozní napětí sigma_red = sqrt(sigma_z^2 + 3 (k_tau tau)^2), k_tau = 0,5.
- Mez únavy sigma_ASV = 0,85 (150 / d + 45) (závit válcovaný před tepelným zpracováním); válcovaný po tepelném zpracování
  (2 - F_Sm / F_0.2min) sigma_ASV.
- Stržení závitu podle Alexandera [2]: smykové plochy A_SGM, A_SGS, poměr pevností R_S, součinitele C1 (rozšíření matice), C2, C3 (ohyb závitu);
  m_ges,min = m_eff,min + m_zu s přirážkou m_zu = 2 P (VDI 2230-1:2015, 5.5.5, rovnice (213) [1]; vydání 2015 změnilo
  1,2 P na 2 P [10]), aby se šroub přetrhl dřív, než se strhne závit. Síla přetržení šroubu pro m_eff,min je
  F_mS = R_m,max A_s s R_m,max = 1,2 R_m,min pevnostní třídy [10]; smykové pevnosti a R_S používají R_m,min.
  Síly stržení F_mGM, F_mGS používají účinnou délku v záběru m_eff = m - 2 P ze zadané délky m.
- Výjimka pro normalizovanou matici: ISO 898-2 [13] navrhuje normální matici (typ 1, ISO 4032) nebo vysokou matici
  (typ 2, ISO 4033) pro šrouby do určité pevnostní třídy. Matice třídy 5, 6, 8, 10, 12 patří ke šroubům do tříd 5.8, 6.8,
  8.8, 10.9, 12.9 (5.2.1, článek 6, tabulka 2). Matice vyšší třídy může nahradit matici nižší třídy. ISO/TR 16224 [14] uvádí
  kritéria návrhu, aby se při statickém přetížení tahem závit nestrhl. Proto jsou řádky stržení závitu a délky zašroubování
  informativní (nepočítají se), když platí všechny tyto podmínky: ocelový šroub ISO 898-1, normální nebo vysoká matice,
  hrubý závit M5 ... M39, třída matice ne nižší než třída šroubu a není zadáno `m_engaged` ani `Rm_M`.
  Jinak se řádky počítají. Nízké matice (typ 0, třídy 04, 05) nejsou navrženy proti stržení závitu (5.2.2), proto se
  u nich řádky počítají také.
- Volba EN 1993-1-8 [3], tabulka 3.4: střih alpha_v f_ub A / gamma_M2 (alpha_v 0,6 pro 4.6, 5.6, 8.8 nebo dřík, jinak 0,5),
  tah k2 f_ub A_s / gamma_M2 (k2 0,9, zápustná hlava 0,63), kombinace F_v / F_v,Rd + F_t / (1,4 F_t,Rd) <= 1,
  protlačení 0,6 pi d_m t_p f_u / gamma_M2, otlačení k1 alpha_b f_u d t / gamma_M2 (deska mezi dvěma střižnými rovinami nese
  sílu obou, 2 F_v,Ed); prokluz 3.9 s F_p,C = 0,7 f_ub A_s; gamma_M2 = gamma_M3 = 1,25.

#### Součinitel zavedení síly n
- Co je n. Provozní síla F_A nevstupuje do sevřených dílů u hlavy a u matice. Vstupuje v bodě uvnitř sevřených dílů.
  n udává, kde tento bod je, jako podíl délky sevření l_K. n = 1: síla vstupuje přímo pod hlavou a pod maticí.
  n = 0: síla vstupuje v dělicí rovině (ve spáře). Výška zavedení síly je n l_K.
- Co n dělá. n násobí součinitel zatížení: Phi_n = n Phi_K. Šroub dostane přídavnou sílu F_SA = Phi_n F_A.
  Sevřené díly ztratí sílu F_PA = (1 - Phi_n) F_A.
- Velké n dává větší F_SA a větší amplitudu napětí ve šroubu (únava, provozní napětí).
  Malé n dává větší F_PA, takže zbytková svěrná síla proti otevření spáry a prokluzu je menší.
  Proto žádná jedna hodnota n není konzervativní pro všechny kontroly. Nepoužívejte odhad n = 0,5. Zadejte n, nebo n vezměte z tabulky 2.
- Typy spojů podle obrázku 22 VDI 2230 (jen slovní popis podle mechCalc [7]; obrázek z normy nebyl k dispozici). Základní těleso je ta část sevřeného
  bloku, kterou stlačuje předpětí. Připojovací tělesa jsou díly, které zavádějí provozní sílu do základního tělesa.
  - SV1: horní připojovací těleso je na horní ploše, dolní připojovací těleso je na dolní ploše.
  - SV2: horní připojovací těleso je o kus pod horní plochou, dolní je na dolní ploše.
  - SV3: zrcadlový obraz SV2: horní je pod horní plochou, dolní je nad dolní plochou.
  - SV4: dolní hrana horního připojovacího tělesa je v polovině výšky desky, dolní je na dolní ploše.
  - SV5: horní poloha jako u SV4, dolní připojovací těleso o kus nad dolní plochou.
  - SV6: obě připojovací tělesa jsou u dělicí roviny, jedno těsně nad ní a jedno těsně pod ní.
- Veličiny tabulky (vše v mm):
  - h: výška mezi hlavou a maticí. Obvykle h = l_K. Šroub zašroubovaný do závitu (ESV): h je jen výška horní desky.
    U zapuštěného závitu začíná h na začátku závitu. Distanční pouzdro pod hlavou nebo maticí do h nepatří.
  - l_A: vzdálenost od základního tělesa k bodu zavedení síly v připojovacím tělese. Centrické zatížení: l_A = 0.
  - a_k: vzdálenost od okraje plochy předpětí k bodu zavedení síly na základním tělese.
  - Spoj se závitem v díře může být jen SV1, SV2 nebo SV4 (díl se závitem je dolní deska). Program pro něj SV3, SV5, SV6 odmítne.
- Tabulka 2 VDI 2230 část 1:2015, strana 62 [6]: n podle poměrů l_A/h a a_k/h. Skupina čtyř sloupců začíná **l_A/h = ...**; ve skupině jsou sloupce a_k/h = 0; 0,1; 0,3; >= 0,5.
  Hodnoty jsou z nápovědy FVA Workbench 9.2 [6], která tabulku cituje. S tištěnou normou nebyly porovnány.

| SV \ a_k/h | **l_A/h = 0**: 0 | 0,1 | 0,3 | >= 0,5 | **l_A/h = 0,1**: 0 | 0,1 | 0,3 | >= 0,5 | **l_A/h = 0,2**: 0 | 0,1 | 0,3 | >= 0,5 | **l_A/h = >= 0,3**: 0 | 0,1 | 0,3 | >= 0,5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SV1 | 0,70 | 0,55 | 0,30 | 0,13 | 0,52 | 0,41 | 0,22 | 0,10 | 0,34 | 0,28 | 0,16 | 0,07 | 0,16 | 0,14 | 0,12 | 0,04 |
| SV2 | 0,57 | 0,46 | 0,30 | 0,13 | 0,44 | 0,36 | 0,21 | 0,10 | 0,30 | 0,25 | 0,16 | 0,07 | 0,16 | 0,14 | 0,12 | 0,04 |
| SV3 | 0,44 | 0,37 | 0,26 | 0,12 | 0,35 | 0,30 | 0,20 | 0,09 | 0,26 | 0,23 | 0,15 | 0,07 | 0,16 | 0,14 | 0,12 | 0,04 |
| SV4 | 0,42 | 0,34 | 0,25 | 0,12 | 0,33 | 0,27 | 0,16 | 0,08 | 0,23 | 0,19 | 0,12 | 0,06 | 0,14 | 0,13 | 0,12 | 0,03 |
| SV5 | 0,30 | 0,25 | 0,22 | 0,10 | 0,24 | 0,21 | 0,15 | 0,07 | 0,19 | 0,17 | 0,12 | 0,06 | 0,14 | 0,13 | 0,10 | 0,03 |
| SV6 | 0,15 | 0,14 | 0,14 | 0,07 | 0,13 | 0,12 | 0,10 | 0,06 | 0,11 | 0,11 | 0,11 | 0,06 | 0,10 | 0,10 | 0,08 | 0,03 |

- Jak tabulku číst. Spočítejte poměry x = l_A/h a y = a_k/h. Najděte řádek typu spoje. Interpolujte lineárně v x a v y
  (bilineární interpolace v buňce mřížky). Poměr nad posledním sloupcem („>= 0,3“, „>= 0,5“) bere poslední sloupec;
  program neextrapoluje a dá varování. Záporné l_A nebo a_k nebo h <= 0 program odmítne.
- Vzorové čtení (příklad kadkraft [9], SV4, l_A = 0, a_k = 3,89 mm, h = l_K = 42 mm): x = 0, y = 3,89 / 42 = 0,0926.
  Mezi a_k/h = 0 (0,42) a 0,1 (0,34): n = 0,42 - 0,926 x 0,08 = 0,346. Výpis uvádí n = 0,35 a výšku zavedení síly
  14,53 mm = 0,3459 x 42 mm.
- Klasická metoda (`load_introduction = "classic"`): n = 1. Síla působí u hlavy a u matice, jako v českých příručkách
  [11, 12] (F0 = F (psi + c1 / (c1 + c2))). Šroub pak dostane největší přídavnou sílu; zbytková svěrná síla je největší.
  Použijte ji pro srovnání s těmito příručkami, ne jako konzervativní hodnotu pro svěrnou sílu.
- Varování: n <= 0,2 (spoj se může otevřít; zjednodušená metoda VDI 2230 může být mimo své meze, 5.2.2.2);
  vrstvy s různým E při použití tabulky (tabulka je pro homogenní blok); ohybový moment M_b (n a Phi_n platí jen pro
  centrické sevření a zatížení).
- Ohybový moment šroubu M_b jde se silou F_A, jeho rozkmit je M_b (1 - F_A,min / F_A). Řádek únavy ho počítá:
  sigma_a = |F_SA rozkmit| / (2 A_s) + M_b rozkmit / (2 W_s), W_s = pi d_s^3 / 32, d_s = sqrt(4 A_s / pi). Statický řádek ohybu
  je informativní.

### Proč tato volba
- VDI 2230 je zavedená metoda pro vysoce namáhané šroubové spoje; dává řetězec předpětí (montáž, sedání,
  teplota, provozní zatížení), který samotná norma únosnosti nedává.
- EN 1993-1-8 dává návrhové únosnosti ocelových konstrukcí; oba pohledy jsou v jednom výsledku a řádky je drží odděleně.
- Přesná integrace kužele po vrstvách pokryje díly z více materiálů a různé dosedací průměry.
  Starý kód FEA Studia používal průměr 1/E a iteraci kužele zastavil po 3 krocích (revize portu C2, C3).

### Vnitřní postup
- Vstup je prostý popis spoje: sevřené vrstvy (tloušťka, E, alpha) od hlavy, d_W, d_h, D_A, části dříku. Žádné polohy z CAD.
- Výchozí hodnoty z tabulek (viz `fastener_data`): stoupání ISO 261, d_W hlavy / matice, d_h ISO 273 střední.
- D_A nezadáno: y = D_A,Gr / d_W se řeší jako samosouhlasný pevný bod (široká deska). To není pravidlo VDI; výsledek to uvádí ve `validity`.
- `d_W_nut` None u spoje se závitem v díře: kužel ESV jde do dílu se závitem (w = 2); zadaná hodnota udělá z čela dosedací plochu jako v příloze B1 VDI.
- Tabulka sedání (um): drsnost < 10, 10-40, 40-160 dává závit 3, 3, 3; dosedací plocha 2,5, 3, 4; spára 1,5, 2, 3;
  s příčnou silou 3, 3, 3; 3, 4,5, 6,5; 2, 2,5, 3,5.
- Součinitel zavedení síly n: zadejte právě jedno z `n` (0 ... 1), `load_introduction_table` (typ spoje SV1 ... SV6, h,
  l_A >= 0, a_k >= 0 v mm) nebo `load_introduction = "classic"` (n = 1). Bez nich program vstup odmítne (žádná výchozí hodnota).
  Výsledek uvádí `n`, `n_origin` (zadáno, tabulka s typem, h, l_A/h, a_k/h, oříznutím a čtyřmi rohovými hodnotami,
  nebo klasická metoda s citací), `load_introduction_height` = n l_K a `Phi_n`.
- Délka zašroubování: R_m,max = 1,2 R_m,min třídy šroubu, nebo zadané `Rm_max` (ne pod R_m,min).
  ISO 898-1 uvádí jen R_m,min; součinitel 1,2 je konvence VDI 2230, jak ji počítá HEXAGON [4, 10].
  Výsledek uvádí `Rm_max` a `Rm_max_source`. Vlastní materiál šroubu dostane varování (zadejte `Rm_max`).
- Přirážka délky m_zu = 2 P: výsledek uvádí `m_zu`, `m_zu_source`, `m_eff` (= m - 2 P), `m_eff_min` a `m_ges_min`.
  S touto přirážkou a s R_m,max může normalizovaná matice ISO 4032 nevyhovět v řádku délky zašroubování (M10 8.8, m = 8,4 mm:
  m_ges,min = 8,63 mm). S maticí odpovídající třídy je tento řádek informativní (výjimka pro normalizovanou matici, viz Metoda).
- Vstupy matice: `nut_class` (04, 05, 5, 6, 8, 10, 12; None = třída odpovídající třídě šroubu: 8 pro 8.8, 10 pro 10.9,
  12 pro 12.9) a `nut_style` (regular, high, thin). Třídy 04 a 05 musí mít `nut_style = "thin"` a nízká matice musí mít
  třídu 04 nebo 05. Nízká matice potřebuje `m_engaged` (výšky ISO 4035 nejsou v tabulce).
  Vysoká matice při posouzení použije výšku ISO 4032 (na straně bezpečnosti; varování).
- Výchozí Rm závitu matice: R_m,min šroubu pro třídu matice ne nižší než třída šroubu (jako dříve);
  100 x třída matice pro nižší třídu; 100 x druhá číslice pro nízkou matici (přibližné hodnoty).
  Třída matice nižší než třída šroubu dá varování.
- Výsledek `stripping` uvádí `exempt` a `nut` (`class`, `style`, `Rm_M`, `Rm_M_source`, `exempt`, `reason`, `source`).
  Informativní řádek má důvod a zdroj v `note`. `reason` posuzované matice uvádí nesplněné podmínky.
- p_G nezadáno: bez řádku tlaku pod hlavou, s varováním.
- Více teplotních stavů: největší ztráta snižuje zbytkovou svěrnou sílu, největší nárůst zvyšuje F_S,max. E nezávisí na teplotě.
- Řádky: montážní předpětí (počítá se jen pro zadané předpětí), svěrná síla, provozní napětí, prokluz (s F_Q), únava (s rozkmitem zatížení;
  počítá se jen pro ocelové třídy ISO 898-1), tlak pod hlavou, ohyb (informativní: excentrické zatížení není implementováno),
  stržení závitu a délka zašroubování.
- Stržení závitu u závitu v díře potřebuje `m_engaged` a `Rm_M`; jinak se neposuzuje (varování). tau_B / Rm šroubu je přibližná tabulková hodnota.
- Třídy šroubů mimo tabulku 3.1 EN 1993-1-8 (9.8, 12.9, vlastní materiál) udělají řádky EN informativními s f_ub = Rm.
- Jednotky: utahovací moment je v N mm (`M_A`) a také v N m (`M_A_Nm`).

### Kontroly
Vlastní kontrola: F_SA + F_PA = F_A (1e-9); D_A,Gr = d_W + w l_K tan(phi) (1e-9); pevný bod y d_W = D_A,Gr (1e-9, bez D_A);
pro jeden materiál a stejné dosedací průměry se delta_P po vrstvách rovná uzavřenému vzorci směrnice (1e-12);
pro zadaný moment se M_A(F_M,max) rovná zadanému momentu (1e-12).

### Ověření
- `tests/test_analytic_bolts.py::test_vdi_2230_annex_b1`: příloha B1 VDI 2230-1:2015 (píst na pístnici, ISO 4762 M12 x 60, 10.9, závit v díře)
  jak ji spočítal HEXAGON SR1+ V19.8 [4]: všechny části poddajnosti, delta_S, delta_P, Phi_K, F_Z, F_M,zul, M_A, F_SA, F_PA, F_KR,min,
  F_S,max, sigma_red, S_F, sigma_AS, S_D, p_B, D_A,Gr, phi souhlasí na tištěné číslice.
  n = 0,35 je zadáno přímo, jako na snímku HEXAGON. Tabulka 2 s daty B1 (SV4, l_A = 0, a_k = 3,89, h = 42) dává
  0,3459, což se zaokrouhlí na 0,35.
- `test_vdi_2230_annex_b1_engagement_length`: R_m,max = 1248 MPa (1,2 x 1040) a R_S = 0,988 souhlasí se snímkem HEXAGON [4].
  Snímek uvádí „m tr = h M - 2,0 P“ = 14,5 mm (m_geo = 18 mm), „m eff min Rmmax VDI 2230“ = 9,5 mm a poměr
  m tr / m min = 1,52. Hodnota 9,5 mm je tedy m_eff,min (bez přirážky) a 14,5 mm je dostupná účinná délka.
  Program dává m_eff = 18 - 2 x 1,75 = 14,5 mm, což souhlasí (test to kontroluje).
  Program dává m_eff,min = 7,71 mm s R_m,max (6,43 mm s R_m,min); HEXAGON uvádí 9,5 mm. Tedy m_ges,min = 7,71 + 3,5 = 11,21 mm;
  HEXAGON m_ges,min neuvádí (z jeho hodnot plyne 9,5 + 3,5 = 13,0 mm). Poměr je 1,88, ne 1,52.
  Rozdíl v m_eff,min zůstává. Možné příčiny: program používá jmenovité rozměry závitu bez tolerancí ISO 965
  (Ruoss [10]: s tolerancemi R_S > 1) a Alexanderovy polynomy C2 / C3 nejsou ověřeny proti textu směrnice.
  Test kontroluje 7,71 mm jako regresní hodnotu, ne 9,5 mm, a m_ges,min = m_eff,min + 2 P.
- `test_load_introduction_table_kadkraft_example`: SV4, a_k = 3,89, h = 42 dává n = 0,3459 (1e-4) a n l_K = 14,53 mm, jako výpis [9].
- `test_load_introduction_table_values`: rohové hodnoty (SV1 při a_k/h = 0: 0,70, 0,52, 0,34, 0,16; první sloupec 0,70, 0,57, 0,44,
  0,42, 0,30, 0,15, jako mechCalc [7]), střed buňky, oříznutí nad posledním sloupcem, odmítnutí záporných hodnot.
- `test_load_introduction_inputs_are_explicit`: bez n a bez tabulky odmítnuto; n a tabulka zároveň odmítnuto; SV3 u závitu v díře
  odmítnuto; klasická metoda dává n = 1 s citací. `test_load_introduction_warnings`: malé n, různé E, oříznutí, M_b.
- `test_cone_closed_forms_and_layers`: po vrstvách = uzavřené vzorce (DSV, ESV, kužel + pouzdro) s 1e-12; pevný bod široké desky konverguje (více než 3 kroky).
- `test_thermal_preload_change`: dF_Vth s 1e-12, jeho vliv na F_KR,min a F_S,max s 1e-12.
- `test_vdi_preload_and_torque`, `test_vdi_compliance_shank` (1e-12), `test_settlement_that_consumes_the_preload`, `test_vdi_assess_opening_and_slip`,
  `test_vdi_fatigue_limit`, `test_auto_preload_limited_by_pressure_is_a_row`.
- `test_thread_stripping_nut_hand` (F_mGM 84 009 N, F_mGS 71 154 N, m_eff,min 4,694 mm, m_ges,min 7,694 mm), `test_thread_stripping_tapped_aluminium` (R_S 0,45636, m_ges,min 9,967 mm): ruční výpočty se stejnými vzorci.
- `test_vdi_assess_opening_and_slip`: matice ISO 4032 M10 dává m_ges,min = 8,633 mm proti m = 8,4 mm (přirážka 2 P).
  Řádek je informativní (matice třídy 8 na šroubu 8.8) a jeho poznámka cituje ISO 898-2.
- `test_standard_nut_of_the_bolt_class_is_exempt_from_stripping`: 8.8 / 8, 10.9 / 10, 12.9 / 12, vyšší třída matice a vysoká
  matice mají výjimku; řádky zůstávají jako informativní; m_ges,min se nemění.
- `test_stripping_still_checked_where_the_exemption_does_not_apply`: závit v díře, třída matice nižší než třída šroubu
  (varování, Rm = 800 MPa pro třídu 8), zadané `m_engaged` nebo `Rm_M`, nízká matice, jemný závit a nerezový šroub se
  posuzují; nekonzistentní vstupy matice program odmítne.
- `test_en1993_resistances_s2`, `test_en1993_bearing_s3_and_spacing_warning`: únosnosti EN 1993-1-8 ručně.
- `test_bolt_joint_calculator_with_en1993`: všechny řádky jsou přítomny; d_h = 11 (ISO 273 střední), d_W = 14,63 (ISO 4017).

### Zdroje
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015.
2. E. M. Alexander: Analysis and design of threaded assemblies. SAE Technical Paper 770420, 1977, doi:10.4271/770420. (obsah neověřen: přečten jen abstrakt)
3. EN 1993-1-8:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-8: Navrhování styčníků, tabulka 3.4 a článek 3.9. (neověřeno)
4. HEXAGON Industriesoftware: příklady VDI 2230, snímky obrazovky z HEXAGON SR1+ V19.8 (příklad B1). https://hexagon.de/rs/vdibspe.htm (snímek image878.gif přečten pro n, Rm,max, R_S a m_eff,min)
5. ISO 898-1:2013 Mechanické vlastnosti spojovacích součástí z uhlíkové a legované oceli - Část 1: Šrouby a svorníky. (uvádí jen R_m,min)
6. Nápověda FVA Workbench 9.2, atribut „Krafteinleitungsfaktor“ (součinitel zavedení síly), PMID_19113. https://adoc.fva-service.de/help/9.2/de/attr/PMID_19113.htm
   Cituje VDI 2230 Blatt 1, VDI Verlag, Düsseldorf 2015, s. 62, tabulka 2 (zdroj všech 96 hodnot; s tištěnou normou neporovnáno).
7. mechCalc: VDI 2230-1 bolt calculation (oddíl 5.2.2.2, obrázek 22, tabulka 2, příklady B1 a B4). https://mechcalc.net/calc/machine_elements/vdi2230-bolt-calculation
8. Příručka eAssistant, kapitola 14 „Bolted Joints according to VDI 2230“. https://www.eassistant.eu/fileadmin/dokumente/eassistant/etc/HTMLHandbuch/en/eAssistantHandbch14.html
9. Bolted joint 01 Bolts (VDI 2230 Example 1), výpis výpočtu (kadkraft). https://www.kadkraft.com/wp-content/uploads/2022/11/01-Bolts-VDI-2230-Example-1.pdf
10. F. Ruoss (HEXAGON): errata k VDI 2230-1:2014 / 2015, příklad B3, R11: R_m,max = 1,2 R_m,min; rovnice (213) vydání 2015: m_zu = 2 P (dříve 1,2 P). https://hexagon.de/rs/vdi2230e.pdf, https://www.hexagon.de/rs/vdi2230f.pdf
11. Černoch S.: Strojně technická příručka, 12. vydání, SNTL, Praha 1968, díl 1, s. 518-519: F_0 = F_p (psi +
    c_1 / (c_1 + c_2)) s poddajnostmi c_1 (šroub) a c_2 (součásti) (kontrola 29. 11. 2026). Dřívější verze tohoto seznamu
    chybně uváděla 13. vydání (1977); strany patří 12. vydání.
12. Leinveber J., Vávra P.: Strojnické tabulky, 6. vydání, Albra, Úvaly 2017, s. 403.
13. ISO 898-2:2022 Spojovací součásti - Mechanické vlastnosti spojovacích součástí z uhlíkové a legované oceli - Část 2: Matice se stanovenými třídami pevnosti.
    5.2.1, 5.2.2, článek 6 a tabulka 2 přečteny v oficiální ukázce (https://standards.iteh.ai, ukázka ISO 898-2:2022).
    Vydání 2012 nepřečteno; že má stejné pravidlo, není ověřeno.
14. ISO/TR 16224:2012 Technical aspects of nut design (přečten abstrakt: https://knowledge.bsigroup.com/products/technical-aspects-of-nut-design;
    text nepřečten). VDI 2230-1:2015, 5.5.5 o normalizovaných maticích: veřejná citace nenalezena, neověřeno.
15. schweizer-fn.de, Schraubenverbindung (https://www.schweizer-fn.de/maschinenelemente/schraube/schraubenverbindung.php): celá tabulka sedání citovaná z VDI 2230;
    dswerk.de/schraubenverbindungen-vdi-2230 cituje řádek pod 10 um jako tabulku 5 z VDI 2230-1:2015 (22. 12. 2026).

## bolt_group

### Účel
Síly stejných šroubů pod tuhou deskou: smyk v rovině a kroucení, osová síla a ohyb. Volitelně řádky EN 1993-1-8 pro nejvíce zatížený šroub.

### Metoda
Pružná metoda s tuhou deskou [1]. Zatížení působí v bodě (výchozí je těžiště šroubů) a přesune se do těžiště.
- Smyk: Q_i = V / n + M_x (e_x x r_i) / suma r^2, r_i od těžiště.
- Osově: F_i = a + b y_i + c z_i, kde a, b, c plynou z N = suma F, M_y = suma z F, M_z = -suma y F (nejmenší čtverce).

### Proč tato volba
Pružná metoda je standardní rozdělení pro skupinu stejných šroubů; je jednoduchá a pro smyk na bezpečné straně.
FEA Studio ukázalo, že slepený spoj v MKP soustředí smyk na koncích přeplátování; skupinová metoda je pravidlo posouzení.

### Vnitřní postup
- Polohy šroubů (y, z) v rovině spoje; x je normála roviny (N > 0 tah).
- Bez kontaktu desky a bez páčení: záporné osové síly znamenají, že tam deska tlačí na spoj (varování).
- Řádky EN používají max |Q| a max F, které mohou patřit dvěma různým šroubům (varování).
- Jeden šroub nebo šrouby ve stejném bodě nepřenesou kroutící moment: chyba.

### Kontroly
Vlastní kontrola: síly šroubů sečtené zpět se rovnají každé složce zatížení (1e-9 měřítka zatížení, u momentů krát rameno).

### Ověření
`tests/test_analytic_bolts.py::test_group_shear_s3_and_torsion`: dva šrouby si rozdělí 20 kN (každý 10 kN); kroucení čtyř šroubů ve čtverci;
N s M_y; zpětně sečtené zatížení s 1e-9. `test_bolt_group_calculator`: suma F = N, řádky EN existují.

### Zdroje
1. EN 1993-1-8:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-8: Navrhování styčníků. (neověřeno)

## fastener_data

### Účel
Tabulky normalizovaných spojovacích součástí a přídavných materiálů svarů v `feab/analytic/data/fasteners.json`, které čte `feab/analytic/fasteners.py`.

### Metoda
- Metrický závit ISO [1]: d2 = d - 0,649519 P, d3 = d - 1,226869 P, d1 = d - 1,082532 P, výpočtový průřez A_s = pi/4 ((d2 + d3) / 2)^2.
- Tabulky, každá se svou normou, jak je uvádí soubor:

| Tabulka | Velikosti | Norma |
|---|---|---|
| pitch | M2 ... M42 | ISO 261 (hrubý závit) |
| hex_head (s, k, d_w) | M2 ... M42 | ISO 4014 / ISO 4017, třída výrobku A |
| socket_head (d_k, k, s, d_w) | M2 ... M36 | ISO 4762:1997 |
| nut (m) | M2 ... M42 | ISO 4032 (s a d_w jako u šestihranné hlavy) |
| washer (d1, d2, h) | M2 ... M36 | ISO 7089 |
| clearance (jemná, střední, hrubá) | M2 ... M42 | ISO 273 |
| classes (Rm, Rp0.2, f_ub, f_yb, E, alpha, tau_B / Rm) | 4.6 ... 12.9, A2 / A4 -50 / -70 / -80 | ISO 898-1, ISO 3506-1, f_ub a f_yb z tabulky 3.1 EN 1993-1-8 |
| fillers (Re, Rm) | 9 přídavných materiálů | ISO 14341-A, ISO 2560-A, ISO 14343-A, AWS A5.18 |

### Proč tato volba
Data v jednom souboru s normou u každé tabulky lze zkontrolovat a vyměnit bez změny kódu.
Velikost, kterou tabulka nemá, je chyba, nikdy tichý odhad (staré tabulky FEA Studia řádky M2 / M2.5 potichu odhadovaly).

### Vnitřní postup
- Řádky pocházejí z druhotných webových zdrojů (tabulky výrobců), ne přímo z norem.
- Kontrola proti tištěným tabulkám [9] našla shodu pro M2 až M24 v těchto tabulkách: díry ISO 273, hlavy ISO 4014/4017
  (s, k, d_w výrobní třídy A), výšky matic ISO 4032 a podložky ISO 7089.
- Tabulky [9] doplnily tři chybějící hodnoty: d_w šestihranné hlavy pro M2 (3,07 mm) a M2,5 (4,07 mm) a podložku ISO 7089
  pro M2,5 (d1 2,7, d2 6,0, h 0,5 mm).
- Tabulky uvádějí ISO 4762 až od M3. M3 a M4 souhlasí. Řádky M2 a M2,5 šroubů s vnitřním šestihranem zůstávají neověřené.
- Matice bere d_w a s z tabulky šestihranných hlav. Tabulky [9] uvádějí d_w matice zvlášť (M2: 3,1 mm); rozdíl je
  menší než 0,05 mm.
  Program pak odmítne výpočet zprávou „not sourced; give the value explicitly“ místo odhadu.
- Třída 8.8 má nad d = 16 mm vyšší minimum (Rm 830, Rp0.2 660).
- alpha je typická hodnota (ocel 11,5e-6, austenit 16e-6 1/K); tau_B / Rm pochází z literatury k VDI 2230 a je přibližné.
- Vlastní materiál šroubu (A286, titan, Inconel ...) přebírá hodnoty uživatele a není třídou EN 1993-1-8.
- Řádky válcové hlavy používají vydání ISO 4762 z roku 1997; platné vydání je ISO 4762:2004 (řádky neporovnány).

### Kontroly
`FastenerError` pro neznámou velikost, třídu nebo hodnotu null; vlastní materiál potřebuje 0 < Rp0.2 <= Rm, E > 0, 0 < tau_B / Rm <= 1.

### Ověření
`tests/test_analytic_bolts.py::test_thread_tables` (A_s pro M10 58,0, M8 36,6, M16 157, M20 245 mm^2 jako ISO 898-1),
`test_small_sizes_and_clear_errors` (hodnoty M2 / M2,5 z tabulek [9]), `test_a_value_that_is_not_sourced_is_refused`, `test_custom_bolt_material`, `test_weld_filler_table`.

### Zdroje
1. ISO 261:1998 Metrické závity ISO pro všeobecné použití - Přehled; ISO 724 (základní rozměry) a ISO 965-1 (tolerance). (ISO 724 a ISO 965-1 neověřeny)
2. ISO 898-1:2013 Mechanické vlastnosti spojovacích součástí z uhlíkové a legované oceli - Část 1: Šrouby a svorníky se stanovenými třídami pevnosti.
3. ISO 3506-1:2020 Spojovací součásti - Mechanické vlastnosti spojovacích součástí z korozivzdorných ocelí - Část 1.
4. ISO 4762:2004 Šrouby s válcovou hlavou s vnitřním šestihranem (tabulka je označena ISO 4762:1997).
5. ISO 4014 / ISO 4017 Šrouby se šestihrannou hlavou, třídy výrobku A a B. (vydání neověřeno)
6. ISO 4032:2012 Šestihranné matice (typ 1). ISO 7089:2000 Ploché podložky - Normální řada - Třída výrobku A. ISO 273:1979 Spojovací součásti - Průchozí díry pro šrouby.
7. EN 1993-1-8:2005, tabulka 3.1 (jmenovité f_yb, f_ub). (neověřeno)
8. ISO 14341, ISO 2560, ISO 14343 a AWS A5.18 (přídavné materiály; hodnoty jak je uvádí soubor). (neověřeno)
9. Leinveber J., Vávra P.: Strojnické tabulky, 6. vydání, Albra, Úvaly 2017, ISBN 978-80-7361-111-8 (normy platné k 1. 1.
   2017): strany 401 (ČSN EN 20273), 412 (ČSN EN ISO 4014/4017), 420 (ČSN EN ISO 4762), 432 (ČSN EN ISO 4032),
   446 (ČSN EN ISO 7089).

## weld

### Účel
Koutové svary jako čáry s účinnou tloušťkou a v rovině spoje pod N, V a M: napětí v účinném průřezu, metoda složek
podle EN 1993-1-8, zjednodušená metoda pro informaci a únava podle křivek S-N (EN 1993-1-9 nebo IIW).

### Metoda
- Skupina svarů: přímé čáry v rovině spoje (y, z); x je normála roviny. Pružná metoda na účinných plochách sklopených do roviny:
  normálové napětí sigma_x = c0 + c1 y' + c2 z' nese N, M_y, M_z; smyk v rovině je V / A plus kroucení tuhé desky
  M_x r / I_p kolem těžiště. Integrály po každé čáře používají Simpsonovo pravidlo (přesné pro kvadratický integrand).
- Napětí se rozloží do účinného průřezu pod 45 stupni u rovnoramenného koutového svaru: sigma_perp = (sigma_x + s tau_t) / sqrt 2,
  tau_perp = (sigma_x - s tau_t) / sqrt 2, tau_par = tau_l; s = strana svaru (+1 / -1; 0 = obě strany, rozhoduje horší).
- EN 1993-1-8, 4.5.3.2 [1]: sqrt(sigma_perp^2 + 3 (tau_perp^2 + tau_par^2)) <= f_u / (beta_w gamma_M2) a sigma_perp <= 0,9 f_u / gamma_M2.
  beta_w (tabulka 4.1) podle f_y: S235 0,8, S275 0,85, S355 0,9, S420 / S460 1,0. Zjednodušená metoda 4.5.3.3: f_vw,d = f_u / (sqrt 3 beta_w gamma_M2).
- Únava: Delta sigma_w = sqrt(Delta sigma_perp^2 + Delta tau_perp^2), Delta tau_w = Delta tau_par; Minerův součet D_sigma + D_tau s gamma_Ff gamma_Mf.
  - EN 1993-1-9 [2]: normálové napětí m = 3 do 5e6 cyklů (0,737 FAT), m = 5 do 1e8 (mez útlumu 0,405 FAT); smyk m = 5 do 1e8 (mez útlumu 0,457 FAT). Mez poškození 1,0.
  - IIW [3]: normálové m = 3 do zlomu křivky v 1e7, smyk m = 5 do zlomu v 1e8 (oddíl 3.2). Za zlomem platí m = 22 jen
    pro konstantní amplitudu při velmi vysokých počtech cyklů (oddíl 3.2, obrázek (3.2)-2).
    `amplitude = "variable"` (výchozí): Minerův součet s m2 = 2 m1 - 1 za zlomem (5 normálové, 9 smyk) a mezí poškození
    D = 0,5 (oddíl 4.3.1, tabulka {4.3}-2). Pro silně proměnné střední napětí dávají oddíl 4.3.1 a tabulka {4.3}-1 D = 0,2:
    nastavte `mean_stress = "varying"`.
  - IIW, `amplitude = "constant"`: jeden rozkmit napětí s n cykly (jedna položka spektra). Oddíl 4.3: rozkmity únosnosti
    Delta sigma_R,k(n) a Delta tau_R,k(n) při požadovaném počtu cyklů dává křivka S-N oddílu 3.2 (m = 22 za zlomem),
    Delta sigma_R,d = Delta sigma_R,k / gamma_Mf, Delta sigma_S,d = gamma_Ff Delta sigma_w. Kritérium rovnice (4.2):
    (Delta sigma_S,d / Delta sigma_R,d)^2 + (Delta tau_S,d / Delta tau_R,d)^2 <= CV = 1,0 (tabulka {4.3}-1, proporcionální napětí).
    Pro jeden rozkmit je to stejné jako poškození n / N <= 1. Žádný Minerův součet a žádné D = 0,5 ani 0,2.

### Proč tato volba
- Rozhodnutí vlastníka: svar je jen čára s účinnou tloušťkou a. Model svaru jako tělesa ve FEA Studiu potřeboval asi 450 řádků kódu sítě;
  čárový model pracuje se silami statického výsledku nebo se zadaným zatížením.
- Metoda složek je obecná metoda EN 1993-1-8; zjednodušená metoda se ukazuje jen pro informaci.
- Pružná metoda skupiny svarů je obvyklá ruční metoda; kontrola zpětnou integrací dokazuje, že napětí přenesou zatížení.

### Vnitřní postup
- Výchozí kategorie detailu: FAT 36 pro sigma_w (EN 1993-1-9 tabulka 8.5, detail 36*) a FAT 80 pro tau_w. Kód používá normální
  křivku FAT 36. Důvod: EN 1993-1-9:2005, 7.1(3) POZNÁMKA 3, řadí detaily s hvězdičkou o kategorii níž, než dávají zkoušky,
  takže normální křivka 36 je standardní posouzení. Alternativu z POZNÁMKY 3 (kategorie 40 se zlomem v 1e7, obrázek 7.3)
  kód nepoužívá; obrázek 7.3 nebyl přečten. EN 1993-1-9:2025 nahrazuje vydání 2005; nebyla přečtena.
- Mez poškození: `D_limit`, jinak 1,0 pro EN 1993-1-9 a pro IIW s proměnnou amplitudou 0,5 (`mean_stress = "steady"`) nebo 0,2 (`"varying"`).
  `mean_stress = "varying"` s křivkou EN dá varování a mez nezmění.
- IIW s konstantní amplitudou: řádky `fatigue_sigma`, `fatigue_tau` (rozkmit proti rozkmitu únosnosti) a `fatigue` (rovnice (4.2), CV = 1,0).
  Více položek spektra program odmítne. `D_limit` a `mean_stress = "varying"` se nepoužijí (varování).
  Rozkmit zatížení mění všechny složky napětí společně, napětí jsou tedy proporcionální (CV = 1,0).
  Výsledek uvádí návrhové rozkmity, rozkmity únosnosti, CV, počet cyklů a poškození n / N (pro informaci).
  `amplitude = "constant"` s křivkou EN dá varování a posouzení podle EN nezmění.
- Výchozí gamma_Mf 1,15, gamma_Ff 1,0, gamma_M2 1,25.
- Přídavný materiál slabší než základní sníží f_u na Rm přídavného materiálu (EN 1993-1-8, 4.2) s varováním; tabulka přídavných materiálů viz `fastener_data`.
- Základní materiál „other“ (například hliník): řádky jsou informativní; svary hliníku potřebují EN 1999-1-1 s tepelně ovlivněnou oblastí.
- a < 3 mm: varování (EN 1993-1-8, 4.5.2).
- Napětí se vyhodnocují na obou koncích každé čáry (extrémy lineárního pole).
- Ohybová tuhost samotného účinného průřezu se zanedbává; ramena jsou stejná.
- `welds.hot_spot` (IIW typ „a“, 1,67 s(0,4 t) - 0,67 s(1,0 t), hrubá síť 1,5 s(0,5 t) - 0,5 s(1,5 t)) existuje pro výsledky MKP; kalkulátor ho nepoužívá.

### Kontroly
Vlastní kontrola: napětí v účinném průřezu integrovaná zpět (2 Gaussovy body na čáru, složená z rozložených složek) se rovnají každému zatížení (1e-9);
s únavou dává 2e6 cyklů při FAT poškození D = 1 (1e-12); u IIW s konstantní amplitudou se rozkmit únosnosti při 2e6 cyklech rovná FAT (1e-12)
a N(Delta sigma_R(n)) = n (1e-9), pro normálové napětí i smyk.

### Ověření
`tests/test_analytic_welds.py`: dva podélné svary tau_par = F / (2 a L) = 10 MPa; příčný svar sigma_perp = tau_perp = 50 / sqrt 2;
ohyb sigma_x = M y / I; obvodový svar obdélníku: kroucení tau = M_x r / I_p a zpětná integrace s 1e-12; tabulka beta_w;
křivky S-N podle EN 1993-1-9 a IIW (sklony, zlomy, meze útlumu); váhy hot-spot; kalkulátor (mez f_u / (0,8 x 1,25), zjednodušený řádek informativní,
mez útlumu tau, řádky pro hliník informativní, varování a < 3 mm). `test_iiw_damage_limit_for_a_varying_mean_stress`: IIW D = 0,5 a 0,2,
EN 1,0 s varováním; text platnosti cituje oddíl 4.3.1. `test_sn_range_is_the_inverse_of_sn_cycles`: obě křivky a obě amplitudy,
m = 22 a m = 5 za zlomem IIW, mez útlumu EN. `test_iiw_constant_amplitude_compares_the_range_with_the_sn_curve`: příčný svar,
Delta sigma_w = 16 MPa, 1e8 cyklů: rozkmit únosnosti ručně, CV = (16 / Delta sigma_R,d)^2, poškození n / N = poměr^22; stejný
rozkmit jako proměnná amplituda dává Minerův součet s m2 = 5 a D = 0,5. `test_iiw_constant_amplitude_shear_and_input_rules`: rozkmity
normálového napětí a smyku s gamma_Ff = 1,1 ručně, dvě položky spektra odmítnuty, varování pro `D_limit`, `mean_stress` a křivku EN.

### Zdroje
1. EN 1993-1-8:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-8: Navrhování styčníků, články 4.2, 4.5.2, 4.5.3 a tabulka 4.1. (neověřeno)
2. EN 1993-1-9:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-9: Únava, článek 7.1 (s POZNÁMKOU 3 k 7.1(3)) a tabulka 8.5 (detail 36* potvrzen druhotným zdrojem: New Steel Construction, červen 2019, https://newsteelconstruction.com/wp/wp-content/uploads/digi/NSC_June2019_Digi/page_27.html).
3. A. Hobbacher: Recommendations for Fatigue Design of Welded Joints and Components. Dokument IIW IIW-1823-07 (dříve XIII-2151r4-07 / XV-1254r4-07), prosinec 2008,
   oddíl 3.2 (zlomy 1e7 / 1e8, m = 22, obrázek (3.2)-2), oddíl 4.3 (konstantní amplituda, rovnice (4.2), tabulka {4.3}-1: CV = 1,0) a oddíl 4.3.1 (m2 = 2 m1 - 1, D = 0,5, D = 0,2). Volně dostupné: https://svv.cz/files/IIW182307FatigueRecomm20121017.pdf
4. A. Hobbacher: Recommendations for Fatigue Design of Welded Joints and Components, 2. vydání. Springer (IIW Collection), Cham, 2016, doi:10.1007/978-3-319-23757-2.
5. EN 1999-1-1 Eurokód 9: Navrhování hliníkových konstrukcí - Část 1-1 (uvedena jen ve varování). (neověřeno)
6. J. Leinveber, P. Vávra: Strojnické tabulky, 6. vydání. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, s. 711-712 (výběr z ČSN 05 0120): dva podélné koutové svary
   tau_par = N / (2 x 0,7 t l), ohyb dvou koutových svarů 3 M_o / (a l^2). Čárový model FEAB dává stejná jmenovitá napětí
   v účinném průřezu. ČSN 05 0120 porovnává celé napětí v účinném průřezu s dovoleným napětím; EN 1993-1-8 ho rozkládá na
   sigma_perp, tau_perp a tau_par, stejně jako FEAB (kontrola 29. 11. 2026).

## plate

### Účel
Ohyb tenkých rovinných desek stálé tloušťky: kruhové a mezikruhové desky s libovolnou dvojicí okrajových podmínek
a obdélníkové desky prostě uložené nebo vetknuté po všech čtyřech okrajích. Kalkulačka dává w_max, momenty, sigma_max a jeho
místo, reakce a při zadané hustotě první vlastní frekvenci.

### Metoda
- Kirchhoffova teorie desek: D = E t^3 / (12 (1 - nu^2)), sigma = 6 M / t^2 na povrchu [1].
- Kruhové a mezikruhové desky: přesné osově symetrické řešení w = A + B rho^2 + C ln rho + K rho^2 ln rho + q a^4 rho^4 / (64 D)
  s rho = r / a, jedna sada (A, B, C, K) pro každý radiální úsek [1, kapitola 3].
  - Úseky končí na vnitřním a vnějším okraji, na mezích pásma tlaku a u prstencových zatížení.
  - Na konci úseku jsou spojité w, sklon a M_r. Celková posouvající síla 2 pi r Q_r skočí o sílu prstence.
  - Okrajové podmínky: clamped (w = 0, sklon = 0), simply_supported (w = 0, M_r = 0), free (M_r = 0, posouvající síla = síla
    prstence na okraji), guided (sklon = 0, posouvající síla = síla prstence na okraji). Plná deska nemá člen ln rho; osamělá
    síla P ve středu dává K = P a^2 / (8 pi D).
  - M_r = -D (w'' + nu w' / r), M_t = -D (w' / r + nu w'').
- Síla ve středu plné desky s poloměrem zatížení r_o < 0,5 t: `sigma_centre_equivalent_radius` je napětí ve středu
  s náhradním poloměrem r'_o = sqrt(1,6 r_o^2 + t^2) - 0,675 t [2, kapitola 11]. Osamělá síla (r_o = 0) používá tuto
  hodnotu jako `sigma_max`. Pro 0 < r_o < 0,5 t je `sigma_max` větší z obou hodnot. Je to hodnota tenké desky na skutečné
  kružnici zatížení (na bezpečné straně; při r_o = 0,1 t asi o 25 % nad hodnotou s r'_o).
- Obdélníková deska, prosté uložení: Navierova dvojná sinová řada [1, kapitola 5]:
  w = sum W_mn sin(m pi x / a) sin(n pi y / b), W_mn = q_mn / (pi^4 D ((m/a)^2 + (n/b)^2)^2).
  Rovnoměrný tlak: q_mn = 16 q / (pi^2 m n) pro lichá m, n. Plocha u x v se silou P v bodě (x0, y0):
  q_mn = 4 P / (a b) sin(alpha x0) sinc(alpha u / 2) sin(beta y0) sinc(beta v / 2).
  Reakce okraje je Kirchhoffova posouvající síla V = Q + dM_xy/ds; síly v rozích jsou 2 M_xy.
- Obdélníková deska, vetknutí, rovnoměrný tlak: Ritzova metoda. Funkce jsou x^2 (a - x)^2 y^2 (b - y)^2 P_i P_j
  (sudé Legendrovy polynomy, 7 x 7 funkcí). Energie je D/2 int (Laplace w)^2 dA - q int w dA. Člen Gaussovy křivosti je pro
  vetknuté okraje nulový [1].
- První vlastní frekvence: f1 = lambda^2 / (2 pi a^2) sqrt(D / (rho t)).
  - Kruhová deska: lambda z Besselovy charakteristické rovnice [3, kapitola 2].
  - Prostě uložený obdélník: přesně, lambda^2 = pi^2 (1 + (a / b)^2).
  - Vetknutý obdélník: nejnižší vlastní číslo Ritzovy matice tuhosti a hmotnosti.

### Proč tato volba
- Řešení po úsecích je přesné pro každou kombinaci zatížení, kterou kalkulačka přijme. Jeden výpočet nahradí mnoho případů
  z tabulek příruček, takže tabulky slouží jako nezávislá kontrola.
- Navierova řada je standardní přesné řešení prostě uloženého obdélníku. Platí pro libovolnou polohu zatěžovací plochy.
- Vetknutý obdélník nemá jednoduchý uzavřený tvar. Ritzova metoda s vetknutými polynomy rychle konverguje a je krátká. Je to
  výpočet, ne opis tabulky; hodnoty tabulky ho kontrolují.

### Vnitřní postup
- Kruhová deska řeší plnou soustavu 4n x 4n (n = počet úseků). Program kontroluje číslo podmíněnosti; nad 1e12 vydá varování.
- Aspoň jeden okraj musí být clamped nebo simply_supported. Jinak se deska může pohybovat jako tuhé těleso; kalkulačka výpočet odmítne.
- Prstencové zatížení na drženém okraji jde přímo do reakce tohoto okraje.
- Průběh má `points` poloměrů a všechny konce úseků. Pod osamělou silou jsou momenty v r = 0 singulární; průběh začíná v r > 0
  a w_max se bere v r = 0.
- Navierova řada používá 200 x 200 členů. Malá zatěžovací plocha zvýší počet členů až na 1000. Reakce používají 2000 členů,
  protože Kirchhoffova posouvající síla konverguje pomalu.
- Osamělá síla na obdélníku (u = 0 nebo v = 0): jen w. Napětí jsou singulární; zadejte rozměr zatěžovací plochy.
- Varování: w_max > t / 2 (membránový účinek není malý, lineární výsledek je příliš velký), t > rozpětí / 10 (tlustá deska,
  bez smykové deformace).
- f1 je jen pro plnou kruhovou desku (vetknutou nebo prostě uloženou) a pro oba obdélníkové případy.

### Kontroly
Samokontrola:
- Součet reakcí okrajů se rovná celkovému zatížení (kruh 1e-9, obdélník s 2000 členy 1e-3).
- Rovnováha prvku d(r M_r)/dr - M_t = r Q_r centrálními diferencemi ve vnitřních bodech, nezávisle na řešení (1e-5).
- Plná kruhová deska s plným rovnoměrným tlakem nebo osamělou silou: w(0), M(0) a moment ve vetknutí proti uzavřeným vzorcům [1] (1e-9).
- Navier: změna rozhodujícího momentu mezi N a N/2 členy (5e-3).
- Obdélník s nu = 0,3 a b/a = 1; 1,5 nebo 2: w_max a M_max proti tabulce 8 v [1]. Čtverec: reakce uprostřed okraje (0,420 q a)
  a síla v rohu (0,065 q a^2).
- Vetknutý obdélník: moment na okraji se 7 x 7 a s 5 x 5 funkcemi (2e-3). Čtverec: hodnoty [4] (mez 5e-3, obvykle 1e-3);
  b/a = 1,5 a 2: tabulka 35 v [1] (tři platné číslice).
- Vlastní frekvence: vetknutý kruh lambda^2 = 10,2158 [3]; vetknutý čtverec lambda^2 = 35,99 [3].

### Ověření
`tests/test_analytic_plates.py`:
- Vetknutý kruh q = 0,1 MPa, a = 100, t = 5: w = q a^4 / (64 D) = 0,0650 mm, napětí na okraji 3 q a^2 / (4 t^2) = 30 MPa (na 1e-12).
  Prosté uložení: w = 0,265 mm, napětí ve středu 49,5 MPa (1e-12).
- Osamělá síla 1000 N, vetknutí: w = P a^2 / (16 pi D) (1e-6). Zatěžovací kruh c = 10 mm, prosté uložení: M(0) a w(0) podle
  uzavřených vzorců [1], oddíl 19 (1e-12).
- Volný otvor o poloměru 0,001 a: w se rovná plné desce (1e-4); obvodové napětí na otvoru je dvojnásobek napětí ve středu plné
  desky (1e-4).
- Mezikruhová deska, vně vetknutá, uvnitř vedená: Maxwellova-Bettiho vzájemnost dvou prstencových zatížení (1e-10).
- Prostě uložený obdélník, b/a = 1; 1,5; 2: tabulka 8 v [1] (alpha, beta) do 0,06 %. Čtverec: reakce okraje 0,09 %, síla v rohu 0,05 %.
- Vetknutý obdélník: čtverec w 8e-7, moment na okraji 1,6e-4, moment ve středu 4e-6 proti [4]; b/a = 1,5 a 2 do 0,3 % od tabulky 35.
- Frekvence: vetknutý kruh lambda^2 = 10,21583 (2,6e-6 proti 10,2158); prostě uložený kruh 4,9351 proti 4,935; vetknutý čtverec
  35,985 proti 35,99 [3].

### Zdroje
1. S. Timoshenko, S. Woinowsky-Krieger: Theory of Plates and Shells, 2. vydání. McGraw-Hill, New York, 1959. Kapitola 3
   (kruhové desky, oddíly 15 až 19), kapitola 5 (Navierovo řešení), tabulka 8 (prostě uložený obdélník, nu = 0,3)
   a tabulka 35 (vetknutý obdélník). (čísla tabulek a hodnoty neověřeny proti knize)
2. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7. vydání. McGraw-Hill, New York, 2002. Kapitola 11
   (rovinné desky), náhradní poloměr r'_o pro osamělé zatížení. (oddíl nepřečten; výsledek pro osamělou sílu potvrzuje
   [5])
3. A. W. Leissa: Vibration of Plates. NASA SP-160, Washington, 1969. Kapitola 2 (kruhové desky), kapitola 4 (obdélníkové desky).
   (hodnoty lambda neověřeny proti knize)
4. R. L. Taylor, S. Govindjee: Solution of clamped rectangular plate problems. Communications in Numerical Methods in
   Engineering 20 (2004), 757-765. (hodnoty neověřeny)
5. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 461-462, tabulka 5.9 (nu = 0,3; kontrola 29. 11. 2026).
   Kruhová deska, rovnoměrný tlak, prostě uložená / vetknutá: w_max = 0,7 / 0,17 p r^4 / (E t^3) (FEAB 0,6956 / 0,1706),
   sigma_max = 1,25 / 0,75 p (r/t)^2 (FEAB 1,2375 / 0,75; kniha zaokrouhluje 3 (3 + nu) / 8). Síla ve středu: w_max = 0,55 /
   0,215 F r^2 / (E t^3) (FEAB 0,5515 / 0,2172) a sigma_max = F / t^2 (0,63 lg (r/t) + 1,15), vetknutá + 0,675. Součinitel
   0,63 = 3 (1 + nu) / (2 pi) patří k přirozenému logaritmu, „lg“ v knize je tedy ln. S ln kniha dává hodnotu FEAB pro
   osamělou sílu (r'_o při r_o = 0) s rozdílem 0,2 % (r/t = 20: 3,037 / 3,035 a 2,562 / 2,557).
   Čtvercová deska: vetknutá w = 0,0138 p a^4 / (E t^3) a sigma = 0,308 p (a/t)^2 (FEAB 0,01382 / 0,3080); prostě uložená
   w = 0,0443 (FEAB 0,04436), ale sigma = 0,278 p (a/t)^2 je o 3,2 % menší než FEAB 0,2873 (= 6 x 0,0479, součinitel momentu
   z [1]); kniha svou hodnotu nevysvětluje.
