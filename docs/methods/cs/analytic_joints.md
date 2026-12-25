# Kalkulátory: šrouby, svary, desky

| Položka | Použití |
|---|---|
| [bolt_joint](#bolt_joint) | jeden šroubový spoj: předpětí, moment, svěrná síla, napětí, únava, závit |
| [bolt_group](#bolt_group) | síla v každém šroubu pod tuhou deskou |
| [fastener_data](#fastener_data) | tabulky závitů, šroubů, matic, podložek a přídavných materiálů |
| [weld](#weld) | koutové svary při statickém a únavovém zatížení |
| [plate](#plate) | kruhové a obdélníkové desky v ohybu |

Podoba výsledku, řádky a znaménková konvence: [kalkulátory: pruty](analytic_members.md). Informativní řádek (`counts` false)
hodnotu jen ukazuje, není to kritérium.

## bolt_joint

### Účel
Jeden šroubový spoj podle VDI 2230 část 1 [1]: utahování, ztráta předpětí, svěrná síla, prokluz, napětí, únava, tlak pod hlavou a
stržení závitu. Volitelně únosnosti šroubu podle EN 1993-1-8:2005 [3].
**Jen centrické sevření a zatížení**: excentrické zatížení není implementováno, řádek ohybu je informativní.

Zadejte vždy:

| Vstup | Význam |
|---|---|
| `d` | průměr závitu |
| `layers` | sevřené díly od hlavy: tloušťka, E, alpha; podložka je také vrstva |
| `n`, `load_introduction_table` nebo `load_introduction` = "classic" | kde vstupuje provozní síla; právě jedno, bez výchozí hodnoty (viz níže) |
| `F_A`, `F_A_min` | osová provozní síla, největší a nejmenší (výchozí 0) |

Zadejte podle potřeby:

| Vstup | K čemu | Bez něj |
|---|---|---|
| `F_Q`, `mu_T` 0.15, `q_F` 1 | příčná síla, tření ve spáře a počet spár | bez řádku prokluzu |
| `M_b` | ohybový moment šroubu ve fázi s F_A | bez ohybu |
| `F_K_req` | požadovaná svěrná síla (těsnost) | 0 |
| `dT` | změny teploty (šroub, díly), jedna dvojice na stav | beze změny |
| `p_G` | mezní tlak pod hlavou | bez řádku tlaku, varování |
| `D_A` | vnější průměr úzkých dílů | široká deska |
| `m_engaged`, `Rm_M` | délka v záběru a pevnost závitu v díře | stržení se neposuzuje, varování |
| `preload` = "force" nebo "torque", `preload_value` | zadaná síla F_M,max nebo moment | F_M,max = F_M,zul |
| `en1993` | řádky EN 1993-1-8; povinné `fu` desek | bez řádků EN |

Výchozí hodnoty ke kontrole: `bolt_class` 8.8, `head` hex, `connection` nut (nebo tapped), `mu_G` a `mu_K` 0.12, `nu` 0.9,
`alpha_A` 1.6, `roughness` 10-40 um, `rolled` before (před tepelným zpracováním), `S_G_min` 1.2 (při střídavém zatížení zadejte
1.8), `S_D_min` 1.2. Stoupání, dosedací průměry a díru dává [fastener_data](#fastener_data).

### Metoda
Poddajnosti. A_N = jmenovitý průřez, A_d3 = průřez jádra, l_K = délka sevření.

| Část šroubu | delta |
|---|---|
| Hlava | l_SK / (E A_N), l_SK = 0.5 d (šestihran) nebo 0.4 d (válcová hlava s vnitřním šestihranem) |
| Části dříku; volný závit | L / (E A); l / (E A_d3) |
| Zašroubovaný závit | 0.5 d / (E A_d3) |
| Matice; závit v díře (delta_M) | 0.4 d / (E_M A_N); 0.33 d / (E_M A_N) |

Sevřené díly: z dosedacích ploch vycházejí dva deformační kužely se stejným úhlem phi a setkají se. Kužel, který dosáhne D_A,
pokračuje jako pouzdro. delta_P se integruje přesně, vrstvu po vrstvě, s E každé vrstvy.

```
průchozí šroub (DSV)     tan(phi) = 0.362 + 0.032 ln(beta_L / 2) + 0.153 ln y
závit v díře (ESV)       tan(phi) = 0.348 + 0.013 ln beta_L + 0.193 ln y
beta_L = l_K / d_W   y = D_A / d_W
```

Síly:

```
Phi_K = delta_P / (delta_S + delta_P)       závit v díře: (delta_P + delta_M) / (delta_S + delta_P)
Phi_n = n Phi_K     F_SA = Phi_n F_A (šroub)     F_PA = (1 - Phi_n) F_A (díly)
F_M,zul = A_0 nu R_p0.2 / sqrt(1 + 3 [3/2 d_2/d_0 (P / (pi d_2) + 1.155 mu_G)]^2)
M_A = F_M (0.16 P + 0.58 d_2 mu_G + mu_K D_Km / 2)      D_Km = (d_W + d_h) / 2
F_Z = f_Z / (delta_S + delta_P)
dF_Vth = (alpha_S dT_S l_K - suma alpha_i t_i dT_P) / (delta_S + delta_P)       kladná = ztráta
F_KR,min = F_M,max / alpha_A - F_PA - F_Z - dF_Vth (největší ztráta)
F_S,max = F_M,max + F_SA + největší teplotní nárůst
```

d_0, A_0 = průměr a plocha nejmenšího průřezu.

Sedání f_Z [um] = závit + dosedací plochy + vnitřní spáry [15]. Pro 10-40 a jednu spáru: 3 + 2 x 3 + 2, s F_Q 3 + 2 x 4.5 + 2.5.

| Drsnost Rz | Závit | Dosedací plocha, osově / s F_Q | Spára, osově / s F_Q |
|---|---|---|---|
| < 10 | 3 | 2.5 / 3 | 1.5 / 2 |
| 10-40 | 3 | 3 / 4.5 | 2 / 2.5 |
| 40-160 | 3 | 4 / 6.5 | 3 / 3.5 |

Napětí:

```
sigma_red = sqrt(sigma_z^2 + 3 (k_tau tau)^2)      k_tau = 0.5
sigma_ASV = 0.85 (150 / d + 45)                    válcovaný po tepelném zpracování: (2 - F_Sm / F_0.2min) sigma_ASV
sigma_a = |rozkmit F_SA| / (2 A_s) + rozkmit M_b / (2 W_s)
rozkmit M_b = M_b (1 - F_A,min / F_A)      W_s = pi d_s^3 / 32      d_s = sqrt(4 A_s / pi)
```

| Řádek | Kritérium | Počítá se |
|---|---|---|
| Montážní předpětí | F_M,max <= F_M,zul | se zadaným předpětím |
| Svěrná síla | max(F_K_req, F_Q / (q_F mu_T)) + F_PA + F_Z + dF_Vth <= F_M,max / alpha_A | ano |
| Prokluz | S_G F_Q <= F_KR,min q_F mu_T | s F_Q |
| Provozní napětí | sigma_red <= R_p0.2 | ano |
| Únava | S_D sigma_a <= sigma_AS | s rozkmitem zatížení; jen ocelové třídy ISO 898-1 |
| Tlak pod hlavou | F_S,max / A_p <= p_G | s p_G |
| Ohyb | sigma_z + sigma_b <= R_p0.2 | informativní |
| Stržení závitu | F_S,max <= min(F_mGM, F_mGS) | viz níže |
| Délka zašroubování | m_ges,min <= m | viz níže |

Součinitel zavedení síly n: F_A vstupuje do sevřených dílů mezi hlavou a maticí. n l_K je výška zavedení síly.

| n | F_A vstupuje | Důsledek |
|---|---|---|
| 1 | přímo pod hlavou a maticí | největší F_SA: nejhorší pro napětí a únavu šroubu |
| 0 | ve spáře | největší F_PA: nejhorší pro svěrnou sílu a prokluz |

**Žádné jedno n není na bezpečné straně pro všechny řádky. Nepoužívejte odhad n = 0.5**: n zadejte, nebo ho vezměte z tabulky 2
[6] VDI 2230.

| Typ spoje [7] | Horní připojovací těleso | Dolní připojovací těleso |
|---|---|---|
| SV1 | na horní ploše | na dolní ploše |
| SV2 | o kus pod horní plochou | na dolní ploše |
| SV3 (zrcadlový obraz SV2) | pod horní plochou | nad dolní plochou |
| SV4 | dolní hrana v polovině výšky desky | na dolní ploše |
| SV5 | jako SV4 | o kus nad dolní plochou |
| SV6 | těsně nad spárou | těsně pod spárou |

Základní těleso je část bloku, kterou stlačuje předpětí. Připojovací tělesa do něj zavádějí provozní sílu. Spoj se závitem v díře
může být jen SV1, SV2 nebo SV4, protože závit je v dolní desce. Slovní popis typů je podle [7]; obrázek 22 z normy nebyl k
dispozici.

- `h`: výška mezi hlavou a maticí, obvykle l_K, bez distančních pouzder. Závit v díře: jen horní deska. Zapuštěný závit: od
  začátku závitu.
- `l_A`: vzdálenost od základního tělesa k bodu zavedení síly v připojovacím tělese (centrické zatížení: 0).
- `a_k`: vzdálenost od okraje plochy předpětí k bodu zavedení síly na základním tělese.

Tabulka 2, n podle l_A/h a a_k/h. Hodnoty jsou z nápovědy FVA Workbench [6]; s tištěnou normou nebyly porovnány.

| l_A/h | a_k/h | SV1 | SV2 | SV3 | SV4 | SV5 | SV6 |
|---|---|---|---|---|---|---|---|
| 0 | 0 | 0.70 | 0.57 | 0.44 | 0.42 | 0.30 | 0.15 |
| 0 | 0.1 | 0.55 | 0.46 | 0.37 | 0.34 | 0.25 | 0.14 |
| 0 | 0.3 | 0.30 | 0.30 | 0.26 | 0.25 | 0.22 | 0.14 |
| 0 | >= 0.5 | 0.13 | 0.13 | 0.12 | 0.12 | 0.10 | 0.07 |
| 0.1 | 0 | 0.52 | 0.44 | 0.35 | 0.33 | 0.24 | 0.13 |
| 0.1 | 0.1 | 0.41 | 0.36 | 0.30 | 0.27 | 0.21 | 0.12 |
| 0.1 | 0.3 | 0.22 | 0.21 | 0.20 | 0.16 | 0.15 | 0.10 |
| 0.1 | >= 0.5 | 0.10 | 0.10 | 0.09 | 0.08 | 0.07 | 0.06 |
| 0.2 | 0 | 0.34 | 0.30 | 0.26 | 0.23 | 0.19 | 0.11 |
| 0.2 | 0.1 | 0.28 | 0.25 | 0.23 | 0.19 | 0.17 | 0.11 |
| 0.2 | 0.3 | 0.16 | 0.16 | 0.15 | 0.12 | 0.12 | 0.11 |
| 0.2 | >= 0.5 | 0.07 | 0.07 | 0.07 | 0.06 | 0.06 | 0.06 |
| >= 0.3 | 0 | 0.16 | 0.16 | 0.16 | 0.14 | 0.14 | 0.10 |
| >= 0.3 | 0.1 | 0.14 | 0.14 | 0.14 | 0.13 | 0.13 | 0.10 |
| >= 0.3 | 0.3 | 0.12 | 0.12 | 0.12 | 0.12 | 0.10 | 0.08 |
| >= 0.3 | >= 0.5 | 0.04 | 0.04 | 0.04 | 0.03 | 0.03 | 0.03 |

n se interpoluje lineárně v obou poměrech. Poměr nad poslední hodnotou bere poslední hodnotu, s varováním. Příklad [9]: SV4,
l_A = 0, a_k = 3.89 mm, h = 42 mm: a_k/h = 0.0926, n = 0.42 - 0.926 x 0.08 = 0.346, výška 14.53 mm.

`load_introduction` = "classic": n = 1 jako v českých příručkách [11, 12] s F0 = F (psi + c1 / (c1 + c2)). Šroub dostane největší
přídavnou sílu a svěrná síla zůstane největší. **Použijte ji pro srovnání s těmito příručkami, ne jako svěrnou sílu na bezpečné
straně.**

Stržení závitu podle Alexandera [2]: smykové plochy A_SGM (matice), A_SGS (šroub), poměr pevností R_S, součinitele C1 (rozšíření
matice), C2, C3 (ohyb závitu). Šroub se musí přetrhnout dřív, než se strhne závit:

```
m_ges,min = m_eff,min + m_zu      m_zu = 2 P      (VDI 2230-1:2015, 5.5.5, rovnice (213) [1, 10]; před vydáním 2015 1.2 P)
F_mS = R_m,max A_s = síla přetržení šroubu pro m_eff,min      R_m,max = 1.2 R_m,min třídy [10], nebo vstup Rm_max
m_eff = m - 2 P pro F_mGM a F_mGS ze zadané délky m
```

Smykové pevnosti a R_S používají R_m,min.

Normalizované matice navrhuje ISO 898-2 [13] proti stržení závitu (5.2.1, článek 6, tabulka 2; kritéria v ISO/TR 16224 [14]).
Řádky stržení a délky zašroubování jsou proto informativní, když platí všechny tyto podmínky:
- ocelový šroub ISO 898-1 a hrubý závit M5 ... M39;
- normální matice (typ 1, ISO 4032) nebo vysoká matice (typ 2, ISO 4033);
- třída matice ne nižší než třída šroubu: 5, 6, 8, 10, 12 pro šrouby do 5.8, 6.8, 8.8, 10.9, 12.9;
- není zadáno `m_engaged` ani `Rm_M`.

Nízké matice (typ 0, třídy 04, 05) nejsou navrženy proti stržení závitu (5.2.2), jejich řádky se proto počítají.

Řádky EN 1993-1-8, tabulka 3.4 a článek 3.9 [3]; gamma_M2 = gamma_M3 = 1.25:

| Řádek | Únosnost |
|---|---|
| Střih | alpha_v f_ub A / gamma_M2; alpha_v 0.6 pro 4.6, 5.6, 8.8 nebo dřík, jinak 0.5 |
| Tah | k2 f_ub A_s / gamma_M2; k2 0.9, zápustná hlava 0.63 |
| Kombinace | F_v / F_v,Rd + F_t / (1.4 F_t,Rd) <= 1 |
| Protlačení | 0.6 pi d_m t_p f_u / gamma_M2 |
| Otlačení | k1 alpha_b f_u d t / gamma_M2; deska mezi dvěma střižnými rovinami nese 2 F_v,Ed |
| Prokluz (kategorie B, C) | s F_p,C = 0.7 f_ub A_s |

### Proč tato volba
- VDI 2230 dává řetězec předpětí (montáž, sedání, teplota, provozní zatížení). Samotná norma únosnosti ho nedává.
- EN 1993-1-8 dává návrhové únosnosti ocelových konstrukcí. Výsledek ukazuje obojí v oddělených řádcích.
- Přesná integrace kužele pokryje díly z více materiálů a různé dosedací průměry; průměr 1/E přesný není.

### Vnitřní postup
Předpoklady a volby programu:
- `D_A` nezadáno: y = D_A,Gr / d_W se řeší jako pevný bod (široká deska). Není to pravidlo VDI, výsledek to uvádí ve `validity`.
- Závit v díře bez `d_W_nut`: kužel jde do dílu se závitem (w = 2). Zadaná hodnota udělá z čela dosedací plochu jako v příloze B1
  VDI.
- Více teplotních stavů: největší ztráta snižuje F_KR,min, největší nárůst zvyšuje F_S,max. E nezávisí na teplotě.
- R_m,max: ISO 898-1 uvádí jen R_m,min [5]. Součinitel 1.2 je konvence VDI 2230, jak ji počítá HEXAGON [4, 10].
- tau_B / Rm šroubu je přibližná tabulková hodnota; vnitřní závit má `tau_ratio_M` 0.65.
- Řádky EN pro třídy mimo tabulku 3.1 EN 1993-1-8 (9.8, 12.9, vlastní materiál) jsou informativní, s f_ub = Rm.
- Nerezové šrouby A2 / A4: f_ub a alpha_v 0.5 (závit) / 0.6 (dřík) podle EN 1993-1-4 [3]. Řádek prokluzu je informativní,
  s varováním: předepjaté nerezové šrouby potřebují pro únosnost v prokluzu zkoušky.

Matice:

| Vstup | Pravidlo |
|---|---|
| `nut_class` | 04, 05, 5, 6, 8, 10, 12; prázdné = třída šroubu (8 pro 8.8, 10 pro 10.9, 12 pro 12.9) |
| `nut_style` | regular, high, thin; thin patří ke třídám 04 a 05 a potřebuje `m_engaged` (výšky ISO 4035 v tabulce nejsou) |
| Posuzovaná vysoká matice | výška ISO 4032 (na bezpečné straně, varování) |
| Rm závitu matice, třída ne nižší než třída šroubu | R_m,min šroubu |
| Rm, nižší třída | 100 x třída (přibližně), varování |
| Rm, nízká matice | 100 x druhá číslice (přibližně) |

Normalizovaná matice ISO 4032 může v řádku délky zašroubování nevyhovět: M10 8.8, m = 8.4 mm, m_ges,min = 8.63 mm. S maticí
odpovídající třídy je řádek informativní.

Na co se ve výsledku podívat: `n_origin` (odkud je n, s rohovými hodnotami tabulky), `M_A` v N mm a `M_A_Nm` v N m, `F_KR_min`,
`S_F`, `S_D`. `stripping` obsahuje `m_eff`, `m_eff_min`, `m_zu`, `m_ges_min`, `Rm_max` se zdroji a pro matici `exempt` s důvodem
`reason`.

### Kontroly
Program odmítne:
- žádnou vrstvu; žádný nebo více než jeden způsob zadání n; záporné l_A nebo a_k, h <= 0; SV3, SV5, SV6 pro závit v díře;
- díru, která není menší než dosedací průměr; dřík delší než délka sevření; délku v záběru m <= 2 P;
- `Rm_max` pod R_m,min; třídu 04 nebo 05 bez `nut_style` = "thin" a naopak; nízkou matici bez `m_engaged`.

Varování:
- n <= 0.2: spoj se může otevřít, zjednodušená metoda může být mimo své meze (5.2.2.2);
- vrstvy s různým E při použití tabulky 2, která je pro homogenní blok;
- M_b: n a Phi_n platí jen pro centrické zatížení;
- předpětí nad F_M,zul; vlastní materiál šroubu bez `Rm_max`.

Vlastní kontrola: F_SA + F_PA = F_A, D_A,Gr = d_W + w l_K tan(phi) a pevný bod y d_W = D_A,Gr (1e-9). Pro jeden materiál a stejné
dosedací průměry se delta_P po vrstvách rovná uzavřenému vzorci (1e-12). Pro zadaný moment se mu M_A(F_M,max) rovná (1e-12).

### Ověření
`tests/test_analytic_bolts.py`:

| Případ | Výsledek |
|---|---|
| VDI 2230-1:2015 příloha B1, jak ji spočítal HEXAGON SR1+ V19.8 [4]: ISO 4762 M12 x 60, 10.9, závit v díře, n = 0.35 | poddajnosti, síly, moment, napětí, S_F, S_D, p_B, D_A,Gr, phi souhlasí na tištěné číslice |
| B1, R_m,max = 1248 MPa (1.2 x 1040), R_S = 0.988, m_eff = 18 - 2 x 1.75 = 14.5 mm | souhlasí s HEXAGON |
| B1, m_eff,min | **7.71 mm, HEXAGON 9.5 mm: nevysvětleno** (viz níže) |
| Tabulka 2 pro B1 a kadkraft [9]: SV4, a_k = 3.89, h = 42 | n = 0.3459 (1e-4), výška 14.53 mm; výpis uvádí 0.35 |
| Tabulka 2, rohové hodnoty proti mechCalc [7], střed buňky, oříznutí | souhlasí |
| Kužel po vrstvách proti uzavřeným vzorcům (DSV, ESV, kužel + pouzdro) | 1e-12 |
| Teplotní změna předpětí a její vliv na F_KR,min a F_S,max; poddajnost dříku | 1e-12 |
| Závit matice ručně: F_mGM 84 009 N, F_mGS 71 154 N, m_eff,min 4.694 mm, m_ges,min 7.694 mm | souhlasí |
| Závit v hliníku ručně: R_S 0.45636, m_ges,min 9.967 mm | souhlasí |
| Matice ISO 4032 M10 8.8: m_ges,min 8.633 mm proti m = 8.4 mm | řádek informativní, poznámka cituje ISO 898-2 |
| Výjimka matic: 8.8 / 8, 10.9 / 10, 12.9 / 12, vyšší třída, vysoká matice; opačné případy se posuzují | |
| Únosnosti a otlačení EN 1993-1-8 ručně; d_h = 11 (ISO 273), d_W = 14.63 (ISO 4017) pro M10 | souhlasí |

Otevřený rozdíl v B1:

| | FEAB | HEXAGON |
|---|---|---|
| m_eff,min s R_m,max | 7.71 mm (6.43 mm s R_m,min) | 9.5 mm |
| m_ges,min = m_eff,min + 3.5 mm | 11.21 mm | 13.0 mm (neuvádí) |
| m_eff / m_eff,min | 1.88 | 1.52 |

Možné příčiny:
- program používá jmenovité rozměry závitu bez tolerancí ISO 965 (s tolerancemi R_S > 1 [10]);
- Alexanderovy polynomy pro C2 a C3 nejsou ověřeny proti textu směrnice.

Test drží 7.71 mm jako regresní hodnotu. Únava s M_b, otlačení vnitřní desky a větší sedání: `tests/test_revision_calculators.py`.

### Zdroje
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015.
2. E. M. Alexander: Analysis and design of threaded assemblies. SAE Technical Paper 770420, 1977, doi:10.4271/770420. (obsah neověřen: přečten jen abstrakt)
3. EN 1993-1-8:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-8: Navrhování styčníků, tabulka 3.4 a článek 3.9. (neověřeno) Nerezové šrouby: EN 1993-1-4:2006, 2.2.2, 6.2 a tabulka 2.2 (text přečten).
4. HEXAGON Industriesoftware: příklady VDI 2230, snímky obrazovky z HEXAGON SR1+ V19.8 (příklad B1). https://hexagon.de/rs/vdibspe.htm (snímek image878.gif přečten pro n, Rm,max, R_S a m_eff,min)
5. ISO 898-1:2013 Mechanické vlastnosti spojovacích součástí z uhlíkové a legované oceli - Část 1: Šrouby a svorníky. (uvádí jen R_m,min)
6. Nápověda FVA Workbench 9.2, atribut „Krafteinleitungsfaktor“ (součinitel zavedení síly), PMID_19113. https://adoc.fva-service.de/help/9.2/de/attr/PMID_19113.htm
   Cituje VDI 2230 Blatt 1, VDI Verlag, Düsseldorf 2015, s. 62, tabulka 2 (zdroj všech 96 hodnot; s tištěnou normou neporovnáno).
7. mechCalc: VDI 2230-1 bolt calculation (oddíl 5.2.2.2, obrázek 22, tabulka 2, příklady B1 a B4). https://mechcalc.net/calc/machine_elements/vdi2230-bolt-calculation
8. Příručka eAssistant, kapitola 14 „Bolted Joints according to VDI 2230“. https://www.eassistant.eu/fileadmin/dokumente/eassistant/etc/HTMLHandbuch/en/eAssistantHandbch14.html
9. Bolted joint 01 Bolts (VDI 2230 Example 1), výpis výpočtu (kadkraft). https://www.kadkraft.com/wp-content/uploads/2022/11/01-Bolts-VDI-2230-Example-1.pdf
10. F. Ruoss (HEXAGON): errata k VDI 2230-1:2014 / 2015, příklad B3, R11: R_m,max = 1.2 R_m,min; rovnice (213) vydání 2015: m_zu = 2 P (dříve 1.2 P). https://hexagon.de/rs/vdi2230e.pdf, https://www.hexagon.de/rs/vdi2230f.pdf
11. Černoch S.: Strojně technická příručka, 12. vydání, SNTL, Praha 1968, díl 1, s. 518-519: F_0 = F_p (psi +
    c_1 / (c_1 + c_2)) s poddajnostmi c_1 (šroub) a c_2 (součásti) (kontrola 29. 11. 2026). Strany patří 12. vydání, ne 13. (1977).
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
Síly stejných šroubů pod tuhou deskou: smyk a kroucení v rovině, osová síla a ohyb. Se zadaným `d` a tloušťkou desky `t` také
řádky EN 1993-1-8 pro nejvíce zatížený šroub.

### Metoda
Pružná metoda s tuhou deskou [1]. `points` = polohy (y, z) v rovině spoje; x je její normála, N > 0 je tah. Zatížení působí v bodě
`centre` (výchozí těžiště šroubů) a přesune se do těžiště. r_i = vektor od těžiště.

```
smyk    Q_i = V / n + M_x (e_x x r_i) / suma r^2
osově   F_i = a + b y_i + c z_i      a, b, c z N = suma F, M_y = suma z F, M_z = -suma y F (nejmenší čtverce)
```

### Proč tato volba
- Pružná metoda je standardní rozdělení pro stejné šrouby; je jednoduchá a pro smyk na bezpečné straně.
- Slepený spoj v MKP soustředí smyk na koncích přeplátování. Pravidlem posouzení je skupinová metoda.

### Vnitřní postup
- **Bez kontaktu desky a bez páčení.** Záporná osová síla znamená, že tam deska tlačí na spoj (varování).
- Řádky EN spojují max |Q| a max F, které mohou patřit dvěma různým šroubům (varování).

### Kontroly
- Jeden šroub nebo šrouby ve stejném bodě s kroutícím momentem: chyba.
- Vlastní kontrola: sečtené síly šroubů se rovnají každé složce zatížení (1e-9 měřítka zatížení, u momentů krát rameno).

### Ověření
- `tests/test_analytic_bolts.py`: dva šrouby si rozdělí 20 kN (každý 10 kN); kroucení čtyř šroubů ve čtverci; N s M_y; zpětně
  sečtené zatížení na 1e-9.

### Zdroje
1. EN 1993-1-8:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-8: Navrhování styčníků. (neověřeno)

## fastener_data

### Účel
Tabulky normalizovaných spojovacích součástí a přídavných materiálů svarů, které používají kalkulátory a šrouby v MKP:
`feab/analytic/data/fasteners.json`.

### Metoda
Metrický závit ISO [1]:

```
d2 = d - 0.649519 P      d3 = d - 1.226869 P      d1 = d - 1.082532 P
A_s = pi/4 ((d2 + d3) / 2)^2      výpočtový průřez
```

| Tabulka | Velikosti | Norma |
|---|---|---|
| pitch | M2 ... M42 | ISO 261 (hrubý závit) |
| hex_head (s, k, d_w) | M2 ... M42 | ISO 4014 / ISO 4017, třída výrobku A |
| socket_head (d_k, k, s, d_w) | M2 ... M36 | ISO 4762:1997 |
| nut (m) | M2 ... M42 | ISO 4032 (s a d_w jako u šestihranné hlavy) |
| washer (d1, d2, h) | M2 ... M36 | ISO 7089 |
| clearance (jemná, střední, hrubá) | M2 ... M42 | ISO 273 |
| classes (Rm, Rp0.2, f_ub, f_yb, E, alpha, tau_B / Rm) | 4.6 ... 12.9, A2 / A4 -50 / -70 / -80 | ISO 898-1, ISO 3506-1; f_ub a f_yb z tabulky 3.1 EN 1993-1-8, u nerezu z tabulky 2.2 EN 1993-1-4 [7] |
| fillers (Re, Rm) | 9 přídavných materiálů | ISO 14341-A, ISO 2560-A, ISO 14343-A, AWS A5.18 |

- Třída 8.8 má nad d = 16 mm vyšší minimum (Rm 830, Rp0.2 660).
- alpha je typická hodnota: ocel 11.5e-6, austenit 16e-6 1/K. tau_B / Rm pochází z literatury k VDI 2230 a je přibližné.
- Vlastní materiál šroubu (A286, titan, Inconel ...) přebírá hodnoty uživatele a není třídou EN 1993-1-8.

### Proč tato volba
- Data v jednom souboru s normou u každé tabulky lze zkontrolovat a vyměnit bez změny kódu.
- Velikost, kterou tabulka nemá, je chyba, nikdy tichý odhad.

### Vnitřní postup
Původ hodnot: druhotné webové zdroje (tabulky výrobců), ne přímo normy. Kontrola proti tištěným tabulkám [9]:

| Řádky | Výsledek |
|---|---|
| M2 až M24: díry ISO 273, hlavy ISO 4014/4017 (s, k, d_w), výšky matic ISO 4032, podložky ISO 7089 | souhlasí |
| d_w šestihranné hlavy M2 (3.07 mm) a M2.5 (4.07 mm); podložka M2.5 (d1 2.7, d2 6.0, h 0.5 mm) | převzato z tabulek |
| ISO 4762, M3 a M4 | souhlasí |
| ISO 4762, M2 a M2.5 | neověřeno: tabulky začínají u M3 |
| d_w matice | převzato ze šestihranné hlavy; tabulky mají vlastní hodnotu (M2: 3.1 mm), rozdíl pod 0.05 mm |

Tabulka válcové hlavy je z vydání ISO 4762 z roku 1997; platné vydání je 2004 (řádky neporovnány).

### Kontroly
`FastenerError` a „give the value explicitly“ (zadejte hodnotu přímo):
- velikost, která v tabulce není (například válcová hlava nad M36), nebo stoupání, které v tabulce není;
- hodnota bez zdroje (null v souboru). Žádný rozměr ji teď nemá; f_ub a f_yb chybí u tříd 9.8 a 12.9, jejich řádky EN 1993-1-8
  jsou proto informativní.

Odmítne se také neznámá třída a vlastní materiál bez 0 < Rp0.2 <= Rm, E > 0 a 0 < tau_B / Rm <= 1.

### Ověření
- `tests/test_analytic_bolts.py`: A_s pro M8 36.6, M10 58.0, M16 157, M20 245 mm^2 jako ISO 898-1; hodnoty M2 a M2.5
  z tabulek [9]; odmítnutí; vlastní materiál; přídavné materiály.

### Zdroje
1. ISO 261:1998 Metrické závity ISO pro všeobecné použití - Přehled; ISO 724 (základní rozměry) a ISO 965-1 (tolerance). (ISO 724 a ISO 965-1 neověřeny)
2. ISO 898-1:2013 Mechanické vlastnosti spojovacích součástí z uhlíkové a legované oceli - Část 1: Šrouby a svorníky se stanovenými třídami pevnosti.
3. ISO 3506-1:2020 Spojovací součásti - Mechanické vlastnosti spojovacích součástí z korozivzdorných ocelí - Část 1.
4. ISO 4762:2004 Šrouby s válcovou hlavou s vnitřním šestihranem (tabulka je označena ISO 4762:1997).
5. ISO 4014 / ISO 4017 Šrouby se šestihrannou hlavou, třídy výrobku A a B. (vydání neověřeno)
6. ISO 4032:2012 Šestihranné matice (typ 1). ISO 7089:2000 Ploché podložky - Normální řada - Třída výrobku A. ISO 273:1979 Spojovací součásti - Průchozí díry pro šrouby.
7. EN 1993-1-8:2005, tabulka 3.1 (jmenovité f_yb, f_ub). (neověřeno) EN 1993-1-4:2006, tabulka 2.2 (nerezové šrouby, tabulka přečtena).
8. ISO 14341, ISO 2560, ISO 14343 a AWS A5.18 (přídavné materiály; hodnoty jak je uvádí soubor). (neověřeno)
9. Leinveber J., Vávra P.: Strojnické tabulky, 6. vydání, Albra, Úvaly 2017, ISBN 978-80-7361-111-8 (normy platné k 1. 1.
   2017): strany 401 (ČSN EN 20273), 412 (ČSN EN ISO 4014/4017), 420 (ČSN EN ISO 4762), 432 (ČSN EN ISO 4032),
   446 (ČSN EN ISO 7089).

## weld

### Účel
Koutové svary jako čáry s účinnou tloušťkou a v rovině spoje pod N, V a M. Výsledky: napětí v účinném průřezu, metoda složek podle
EN 1993-1-8 [1], zjednodušená metoda pro informaci a únava podle křivek S-N z EN 1993-1-9 [2] nebo IIW [3]. Svar v MKP modelu:
[weld](connections.md#weld).

Zadejte:
- `lines`: začátek, konec (y, z), `a`, `side`;
- `fu`, `fy` slabšího dílu;
- zatížení N, V_y, V_z, M_x, M_y, M_z v bodě `ref` (výchozí (0, 0));
- `fatigue`: `load_range` a `spectrum` = dvojice (podíl rozkmitu, počet cyklů).

### Metoda
Skupina svarů: účinné plochy se sklopí do roviny spoje; x je její normála.
- Normálové napětí sigma_x = c0 + c1 y' + c2 z' nese N, M_y, M_z.
- Smyk v rovině = V / A plus kroucení tuhé desky M_x r / I_p kolem těžiště.

V účinném průřezu pod 45 stupni u rovnoramenného koutového svaru (s = `side`, +1 nebo -1; 0 = obě strany, rozhoduje horší):

```
sigma_perp = (sigma_x + s tau_t) / sqrt 2      tau_perp = (sigma_x - s tau_t) / sqrt 2      tau_par = tau_l
```

EN 1993-1-8, 4.5.3.2 (metoda složek) a 4.5.3.3 (zjednodušená):

```
sqrt(sigma_perp^2 + 3 (tau_perp^2 + tau_par^2)) <= f_u / (beta_w gamma_M2)      sigma_perp <= 0.9 f_u / gamma_M2
f_vw,d = f_u / (sqrt 3 beta_w gamma_M2)
```

beta_w podle f_y (tabulka 4.1): S235 0.8, S275 0.85, S355 0.9, S420 a S460 1.0. gamma_M2 1.25.

Únavové rozkmity: Delta sigma_w = sqrt(Delta sigma_perp^2 + Delta tau_perp^2), Delta tau_w = Delta tau_par.

| `curve`, `amplitude` | Normálové napětí | Smyk | Kritérium |
|---|---|---|---|
| EN 1993-1-9 (výchozí) | m = 3 do 5e6 cyklů (0.737 FAT), m = 5 do 1e8 (mez útlumu 0.405 FAT) | m = 5 do 1e8 (mez útlumu 0.457 FAT) | D_sigma + D_tau <= 1.0 |
| IIW, variable (výchozí `amplitude`) | m = 3 do 1e7, pak m2 = 5 | m = 5 do 1e8, pak m2 = 9 | D_sigma + D_tau <= 0.5; 0.2 pro proměnné střední napětí |
| IIW, constant | m = 3 do 1e7, pak m = 22 | m = 5 do 1e8, pak m = 22 | rovnice (4.2) níže |

- Minerovy součty používají gamma_Ff (výchozí 1.0) a gamma_Mf (výchozí 1.15).
- **Při silně proměnném středním napětí nastavte `mean_stress` = "varying"**: IIW pak má D = 0.2 (oddíl 4.3.1, tabulka {4.3}-1).
- m2 = 2 m1 - 1 a D = 0.5: oddíl 4.3.1, tabulka {4.3}-2. Sklon 22 je jen pro konstantní amplitudu s velmi vysokým počtem cyklů
  (oddíl 3.2, obrázek (3.2)-2).

IIW s konstantní amplitudou: jeden rozkmit napětí s n cykly, bez Minerova součtu (oddíl 4.3).

```
(Delta sigma_S,d / Delta sigma_R,d)^2 + (Delta tau_S,d / Delta tau_R,d)^2 <= CV = 1.0      rovnice (4.2)
Delta sigma_S,d = gamma_Ff Delta sigma_w      Delta sigma_R,d = Delta sigma_R,k(n) / gamma_Mf      (tau stejně)
```

Delta sigma_R,k(n) dává křivka S-N. CV = 1.0 platí pro proporcionální napětí (tabulka {4.3}-1); proporcionální jsou, protože
rozkmit zatížení mění všechny složky společně. Pro jeden rozkmit je kritérium stejné jako n / N <= 1.

### Proč tato volba
- Svar je čára s účinnou tloušťkou. Model svaru jako tělesa by potřeboval asi 450 řádků kódu sítě; čára pracuje se silami
  statického výsledku nebo se zadaným zatížením.
- Metoda složek je obecná metoda EN 1993-1-8.
- Pružná metoda skupiny svarů je obvyklá ruční metoda. Zpětná integrace dokazuje, že napětí přenesou zatížení.

### Vnitřní postup
- Výchozí kategorie detailu: FAT 36 pro sigma_w (EN 1993-1-9 tabulka 8.5, detail 36*) a FAT 80 pro tau_w.
- Detail 36* používá normální křivku FAT 36. Podle 7.1(3) POZNÁMKY 3 jsou detaily s hvězdičkou o kategorii níž, než dávají
  zkoušky. Alternativa z poznámky (kategorie 40 se zlomem v 1e7, obrázek 7.3) se nepoužívá; obrázek 7.3 nebyl přečten.
- EN 1993-1-9:2025 nahrazuje vydání 2005; nebyla přečtena.
- `D_limit` nahradí mez poškození. U IIW s konstantní amplitudou nemá účinek (varování), stejně jako `mean_stress`.
- S křivkou EN dají `mean_stress` = "varying" a `amplitude` = "constant" varování a nic nezmění.
- IIW s konstantní amplitudou má řádky `fatigue_sigma`, `fatigue_tau` (rozkmit proti únosnosti) a `fatigue` (rovnice (4.2)).
- `filler`: přídavný materiál slabší než základní sníží f_u na své Rm (EN 1993-1-8, 4.2), s varováním.
- Napětí se vyhodnocují na obou koncích každé čáry, kde má lineární pole extrémy.
- Ohybová tuhost samotného účinného průřezu se zanedbává; ramena jsou stejná.
- Vzorec hot-spot pro výsledky MKP je ve `feab.analytic.welds`: IIW typ „a“, 1.67 s(0.4 t) - 0.67 s(1.0 t), hrubá síť
  1.5 s(0.5 t) - 0.5 s(1.5 t). Kalkulátor ho nepoužívá.

### Kontroly
- `base_material` = "other" (hliník): řádky jsou informativní. Hliník potřebuje EN 1999-1-1 [5] s tepelně ovlivněnou oblastí.
- a < 3 mm: varování (EN 1993-1-8, 4.5.2).
- Odmítne se: žádná čára, čára bez délky nebo bez a, neznámý přídavný materiál, IIW s konstantní amplitudou s více položkami
  spektra nebo bez cyklů.

Vlastní kontrola:
- napětí v účinném průřezu integrovaná zpět se rovnají každému zatížení (1e-9);
- 2e6 cyklů při FAT dává D = 1 (1e-12); u IIW s konstantní amplitudou je rozkmit únosnosti při 2e6 cyklech FAT (1e-12);
- N(Delta sigma_R(n)) = n (1e-9), normálové napětí i smyk.

### Ověření
`tests/test_analytic_welds.py`, proti ručnímu výpočtu:

| Případ | Reference |
|---|---|
| Dva podélné svary | tau_par = F / (2 a L) = 10 MPa |
| Příčný svar | sigma_perp = tau_perp = 50 / sqrt 2 |
| Ohyb; obvodový svar obdélníku v kroucení | M y / I; M_x r / I_p, zpětná integrace 1e-12 |
| beta_w; mez f_u / (0.8 x 1.25) | tabulka 4.1 |
| Křivky S-N podle EN a IIW: sklony, zlomy, meze útlumu; rozkmit jako inverze počtu cyklů | m = 22 a m = 5 za zlomem IIW |
| Mez poškození IIW; proměnné střední napětí | 0.5; 0.2; EN 1.0 s varováním |
| IIW, konstantní amplituda, příčný svar, 16 MPa, 1e8 cyklů | CV = (16 / Delta sigma_R,d)^2, n / N = poměr^22 |
| Stejný rozkmit jako proměnná amplituda | Minerův součet s m2 = 5, D = 0.5 |
| Rozkmity normálového napětí a smyku, gamma_Ff = 1.1; váhy hot-spot; hliník, a < 3 mm, odmítnutí a varování | |

### Zdroje
1. EN 1993-1-8:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-8: Navrhování styčníků, články 4.2, 4.5.2, 4.5.3 a tabulka 4.1. (neověřeno)
2. EN 1993-1-9:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-9: Únava, článek 7.1 (s POZNÁMKOU 3 k 7.1(3)) a tabulka 8.5 (detail 36* potvrzen druhotným zdrojem: New Steel Construction, červen 2019, https://newsteelconstruction.com/wp/wp-content/uploads/digi/NSC_June2019_Digi/page_27.html).
3. A. Hobbacher: Recommendations for Fatigue Design of Welded Joints and Components. Dokument IIW IIW-1823-07 (dříve XIII-2151r4-07 / XV-1254r4-07), prosinec 2008,
   oddíl 3.2 (zlomy 1e7 / 1e8, m = 22, obrázek (3.2)-2), oddíl 4.3 (konstantní amplituda, rovnice (4.2), tabulka {4.3}-1: CV = 1.0) a oddíl 4.3.1 (m2 = 2 m1 - 1, D = 0.5, D = 0.2). Volně dostupné: https://svv.cz/files/IIW182307FatigueRecomm20121017.pdf
4. A. Hobbacher: Recommendations for Fatigue Design of Welded Joints and Components, 2. vydání. Springer (IIW Collection), Cham, 2016, doi:10.1007/978-3-319-23757-2.
5. EN 1999-1-1 Eurokód 9: Navrhování hliníkových konstrukcí - Část 1-1 (uvedena jen ve varování). (neověřeno)
6. J. Leinveber, P. Vávra: Strojnické tabulky, 6. vydání. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, s. 711-712 (výběr z ČSN 05 0120): dva podélné koutové svary
   tau_par = N / (2 x 0.7 t l), ohyb dvou koutových svarů 3 M_o / (a l^2). Čárový model FEAB dává stejná jmenovitá napětí
   v účinném průřezu. ČSN 05 0120 porovnává celé napětí v účinném průřezu s dovoleným napětím; EN 1993-1-8 ho rozkládá na
   sigma_perp, tau_perp a tau_par, stejně jako FEAB (kontrola 29. 11. 2026).

## plate

### Účel
Ohyb tenkých rovinných desek stálé tloušťky: w_max, momenty, sigma_max a jeho místo, reakce a při zadané hustotě první vlastní
frekvence.

| Deska | Okraje | Zatížení |
|---|---|---|
| Kruhová, mezikruhová | libovolná dvojice z clamped, simply_supported, free, guided | rovnoměrný tlak nebo jeho pásmo, prstencová zatížení, síla ve středu (plná deska) |
| Obdélníková, simply_supported | všechny čtyři okraje | rovnoměrný tlak, síla P na ploše u x v |
| Obdélníková, clamped | všechny čtyři okraje | rovnoměrný tlak |

f1 je pro plnou kruhovou desku (vetknutou nebo prostě uloženou) a pro obě obdélníkové desky. Výchozí nu je 0.3.

### Metoda
Kirchhoffova teorie desek [1]: D = E t^3 / (12 (1 - nu^2)), sigma = 6 M / t^2 na povrchu.

Kruhové a mezikruhové desky: přesné osově symetrické řešení [1, kapitola 3] s konstantami A, B, C, K v každém radiálním úseku,
rho = r / a:

```
w = A + B rho^2 + C ln rho + K rho^2 ln rho + q a^4 rho^4 / (64 D)
M_r = -D (w'' + nu w' / r)      M_t = -D (w' / r + nu w'')
```

- Úseky končí na okrajích, na mezích pásma tlaku a u prstencových zatížení. Tam jsou spojité w, sklon a M_r; posouvající síla
  2 pi r Q_r skočí o sílu prstence.
- Plná deska nemá člen ln rho. Osamělá síla ve středu dává K = P a^2 / (8 pi D).

| Okraj | Podmínky |
|---|---|
| clamped (vetknutý) | w = 0, sklon = 0 |
| simply_supported (prosté uložení) | w = 0, M_r = 0 |
| free (volný) | M_r = 0, posouvající síla = síla prstence na okraji |
| guided (vedený) | sklon = 0, posouvající síla = síla prstence na okraji |

Síla ve středu na malé kružnici, r_o < 0.5 t: napětí tenké desky je tam příliš velké. Poloměr r_o nahradí náhradní poloměr
[2, kapitola 11]:

```
r'_o = sqrt(1.6 r_o^2 + t^2) - 0.675 t
```

`sigma_max` je pak napětí ve středu s r'_o, uvedené i v `sigma_centre_equivalent_radius`. Hodnota tenké desky na skutečné kružnici
by byla větší (při r_o = 0.1 t asi o 25 %) a nepoužívá se.

Obdélníková deska, prosté uložení: Navierova dvojná sinová řada [1, kapitola 5]; alpha = m pi / a, beta = n pi / b:

```
w = suma W_mn sin(m pi x / a) sin(n pi y / b)      W_mn = q_mn / (pi^4 D ((m/a)^2 + (n/b)^2)^2)
rovnoměrný tlak      q_mn = 16 q / (pi^2 m n), lichá m, n
plocha v (x0, y0)    q_mn = 4 P / (a b) sin(alpha x0) sinc(alpha u / 2) sin(beta y0) sinc(beta v / 2)
```

Reakce okraje je Kirchhoffova posouvající síla V = Q + dM_xy/ds; síly v rozích jsou 2 M_xy.

Obdélníková deska, vetknutí: Ritzova metoda s funkcemi x^2 (a - x)^2 y^2 (b - y)^2 P_i P_j (sudé Legendrovy polynomy, 7 x 7
funkcí). Energie je D/2 int (Laplace w)^2 dA - q int w dA; člen Gaussovy křivosti je pro vetknuté okraje nulový [1].

První vlastní frekvence: f1 = lambda^2 / (2 pi a^2) sqrt(D / (rho t)).

| Deska | lambda |
|---|---|
| Kruhová | Besselova charakteristická rovnice [3, kapitola 2] |
| Prostě uložený obdélník | přesně, lambda^2 = pi^2 (1 + (a / b)^2) |
| Vetknutý obdélník | nejnižší vlastní číslo Ritzovy matice tuhosti a hmotnosti |

### Proč tato volba
- Řešení po úsecích je přesné pro každou kombinaci zatížení kalkulátoru. Nahradí mnoho případů z příruček, jejich tabulky jsou
  tedy nezávislá kontrola.
- Navierova řada je standardní přesné řešení prostě uloženého obdélníku pro libovolnou polohu zatěžovací plochy.
- Vetknutý obdélník nemá jednoduchý uzavřený tvar. Ritzova metoda rychle konverguje; hodnoty tabulek ji kontrolují.

### Vnitřní postup
- Průběh má `points` poloměrů (výchozí 41) a konce úseků. Pod osamělou silou jsou momenty v r = 0 singulární, průběh proto začíná
  v r > 0; w_max se bere v r = 0.
- Prstencové zatížení na drženém okraji jde přímo do reakce tohoto okraje.
- Navierova řada má 200 x 200 členů, pro malou zatěžovací plochu až 1000. Reakce používají 2000 členů, protože Kirchhoffova
  posouvající síla konverguje pomalu.
- **Osamělá síla na obdélníku (u = 0 nebo v = 0): jen w.** Napětí jsou singulární; zadejte rozměr zatěžovací plochy.

### Kontroly
Odmítne se:
- kruhová deska bez okraje clamped nebo simply_supported (může se pohybovat jako tuhé těleso);
- síla ve středu mezikruhové desky, zatěžovací plocha přes okraj, jiné zatížení vetknutého obdélníku než rovnoměrný tlak.

Varování:
- w_max > t / 2: membránový účinek, lineární výsledek je příliš velký;
- t > rozpětí / 10: tlustá deska, smykovou deformaci teorie nemá;
- číslo podmíněnosti nad 1e12;
- u vetknutého obdélníku vždy: moment na okraji konverguje pomaleji než w.

| Vlastní kontrola | Mez |
|---|---|
| Součet reakcí okrajů = zatížení | kruh 1e-9, obdélník 1e-3 |
| Rovnováha prvku d(r M_r)/dr - M_t = r Q_r diferencemi, nezávisle na řešení | 1e-5 |
| Plná kruhová deska, rovnoměrný tlak nebo osamělá síla: w(0), M(0), moment na okraji proti uzavřeným vzorcům [1] | 1e-9 |
| Navier: rozhodující moment s N a N/2 členy | 5e-3 |
| Prosté uložení, nu = 0.3, b/a = 1, 1.5, 2: w_max a M_max proti tabulce 8 v [1] | 2e-3 |
| Prostě uložený čtverec: reakce okraje 0.420 q a; síla v rohu 0.065 q a^2 | 3e-3; 1e-2 |
| Vetknutý obdélník: moment na okraji se 7 x 7 a 5 x 5 funkcemi | 2e-3 |
| Vetknutý čtverec proti [4]; b/a = 1.5 a 2 proti tabulce 35 v [1] (tři číslice) | 5e-3 (obvykle 1e-3) |
| Vetknutý kruh lambda^2 = 10.2158; vetknutý čtverec 35.99 [3] | 5e-5; 1e-3 |

### Ověření
`tests/test_analytic_plates.py`:

| Případ | Odchylka nebo mez |
|---|---|
| Vetknutý kruh, q = 0.1 MPa, a = 100, t = 5: w = q a^4 / (64 D) = 0.0650 mm, napětí na okraji 3 q a^2 / (4 t^2) = 30 MPa | 1e-12 |
| Totéž prostě uložené: w = 0.265 mm, napětí ve středu 49.5 MPa | 1e-12 |
| Osamělá síla 1000 N, vetknutí: w = P a^2 / (16 pi D) | 1e-6 |
| Zatěžovací kruh 10 mm, prosté uložení: M(0), w(0), uzavřené vzorce [1], oddíl 19 | 1e-12 |
| Volný otvor o poloměru 0.001 a: w jako plná deska, obvodové napětí dvojnásobek napětí ve středu plné desky | 1e-4 |
| Mezikruhová deska, vně vetknutá, uvnitř vedená: vzájemnost dvou prstencových zatížení (Maxwell-Betti) | 1e-10 |
| Prostě uložený obdélník, b/a = 1, 1.5, 2, tabulka 8 v [1] | 0.06 % |
| Prostě uložený čtverec: reakce okraje; síla v rohu | 0.09 %; 0.05 % |
| Vetknutý čtverec proti [4]: w; moment na okraji; moment ve středu | 8e-7; 1.6e-4; 4e-6 |
| Vetknutý obdélník, b/a = 1.5 a 2, tabulka 35 | 0.3 % |
| lambda^2 vetknutého kruhu 10.21583 proti 10.2158 | 2.6e-6 |
| lambda^2 prostě uloženého kruhu 4.9351 proti 4.935; vetknutý čtverec 35.985 proti 35.99 [3] | |

### Zdroje
1. S. Timoshenko, S. Woinowsky-Krieger: Theory of Plates and Shells, 2. vydání. McGraw-Hill, New York, 1959. Kapitola 3
   (kruhové desky, oddíly 15 až 19), kapitola 5 (Navierovo řešení), tabulka 8 (prostě uložený obdélník, nu = 0.3)
   a tabulka 35 (vetknutý obdélník). (čísla tabulek a hodnoty neověřeny proti knize)
2. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7. vydání. McGraw-Hill, New York, 2002. Kapitola 11
   (rovinné desky), náhradní poloměr r'_o pro osamělé zatížení. (oddíl nepřečten; výsledek pro osamělou sílu potvrzuje
   [5])
3. A. W. Leissa: Vibration of Plates. NASA SP-160, Washington, 1969. Kapitola 2 (kruhové desky), kapitola 4 (obdélníkové desky).
   (hodnoty lambda neověřeny proti knize)
4. R. L. Taylor, S. Govindjee: Solution of clamped rectangular plate problems. Communications in Numerical Methods in
   Engineering 20 (2004), 757-765. (hodnoty neověřeny)
5. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 461-462, tabulka 5.9 (nu = 0.3; kontrola 29. 11. 2026).
   Kruhová deska, rovnoměrný tlak, prostě uložená / vetknutá: w_max = 0.7 / 0.17 p r^4 / (E t^3) (FEAB 0.6956 / 0.1706),
   sigma_max = 1.25 / 0.75 p (r/t)^2 (FEAB 1.2375 / 0.75; kniha zaokrouhluje 3 (3 + nu) / 8). Síla ve středu: w_max = 0.55 /
   0.215 F r^2 / (E t^3) (FEAB 0.5515 / 0.2172) a sigma_max = F / t^2 (0.63 lg (r/t) + 1.15), vetknutá + 0.675. Součinitel
   0.63 = 3 (1 + nu) / (2 pi) patří k přirozenému logaritmu, „lg“ v knize je tedy ln. S ln kniha dává hodnotu FEAB pro
   osamělou sílu (r'_o při r_o = 0) s rozdílem 0.2 % (r/t = 20: 3.037 / 3.035 a 2.562 / 2.557).
   Čtvercová deska: vetknutá w = 0.0138 p a^4 / (E t^3) a sigma = 0.308 p (a/t)^2 (FEAB 0.01382 / 0.3080); prostě uložená
   w = 0.0443 (FEAB 0.04436), ale sigma = 0.278 p (a/t)^2 je o 3.2 % menší než FEAB 0.2873 (= 6 x 0.0479, součinitel momentu
   z [1]); kniha svou hodnotu nevysvětluje.
