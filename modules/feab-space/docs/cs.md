# Družice (feab-space)

Volitelný modul FEABu s tím, co potřebuje kosmická konstrukce a co běžný výpočet nepotřebuje:

| Část | Příkaz nebo zatížení | V okně |
|---|---|---|
| Ohřev na oběžné dráze (Slunce se zatměním, albedo, infračervené záření planety) | zatížení `orbit_load` | Zatížení tepelné analýzy |
| Dráha z reportu programu GMAT | `gmat_orbit`, `import_gmat` | Tools > Model Setup |
| Rezervy bezpečnosti konstrukce podle ECSS-E-ST-32-10 | `margins` | Výsledky > Posoudit > Rezervy; Tools > Assessments |
| Rezervy šroubů podle ECSS-E-HB-32-23 | `bolt_margins` | Výsledky > Posoudit > Rezervy šroubů; Tools > Assessments |

Instalace do prostředí FEABu: `pip install -e modules/feab-space` (ZIP: `"Install FEAB.bat" --modules space`). Instalátory
`.exe` a `.run` modul obsahují. FEAB ho najde podle vstupního bodu `feab.modules`; vypnout ho jde v okně
(Nástroje > Volitelné moduly). Bez modulu tyto příkazy v okně, MCP ani příkazové řádce nejsou. Projekt se zatížením
`orbit_load` se otevře i bez modulu: zatížení v něm zůstane, ale je neaktivní a jeho analýza se nespočítá. Nápověda
k nástrojům: [tools_cs.md](tools_cs.md).

Kód: `modules/feab-space/feab_space/` (`orbit_load.py` zatížení, `orbit_heat.py` jeho numerika, `margins.py`,
`bolt_margins.py`, `gmat_reader.py` čtení reportu, `gmat_orbit.py` dráha, `commands.py` příkazy). Testy:
`python -m pytest modules/feab-space/tests` ze složky FEABu.

## Dráha z GMATu

Modul přečte report programu GMAT a vytvoří z něj zatížení `orbit_load`. GMAT neobsahuje ani nespouští.

**Stav:** vyzkoušeno na uměle vytvořených reportech ve formátu GMATu, zatím ne na souboru přímo z GMATu. Po prvním importu
porovnejte periodu, výšku a zatmění z příkazu `gmat_orbit` s tím, co ukazuje GMAT.

### Co nastavit v GMATu

```
Create ReportFile FeabReport;
FeabReport.Filename = 'feab.txt';
FeabReport.WriteHeaders = true;
FeabReport.Precision = 16;
FeabReport.Add = {Sat.UTCGregorian, Sat.ElapsedSecs, Sat.EarthMJ2000Eq.X, Sat.EarthMJ2000Eq.Y, Sat.EarthMJ2000Eq.Z, Sat.EarthMJ2000Eq.VX, Sat.EarthMJ2000Eq.VY, Sat.EarthMJ2000Eq.VZ, Sat.Q1, Sat.Q2, Sat.Q3, Sat.Q4};
```

- Počítejte aspoň jeden celý oběh. Krok 60 s na nízké dráze stačí, řádky nesmí být dál než 30 stupňů dráhy.
- Sloupce `VX` až `VZ` a `Q1` až `Q4` jsou nepovinné. Bez `Q1` až `Q4` použijte orientaci `nadir` nebo `sun`.
- Místo `UTCGregorian` stačí `UTCModJulian` nebo `A1ModJulian`. Oddělovač může být mezera, čárka, středník i tabulátor.
- Směr ke Slunci se spočítá z data. Přesnější je přidat polohu v souřadnicovém systému se středem ve Slunci, osami MJ2000Eq
  a názvem, který začíná `Sun`. Směr se kontroluje proti datu (nejvýše 1 stupeň); hlášení bez data musí mít v názvu
  `MJ2000Eq` nebo `ICRF`. Poloha v otáčejících se nebo ekliptikálních osách se odmítne.
- Měsíc: `planet` = `Moon` a poloha v systému se středem v Měsíci a osami MJ2000Eq (název zadejte do `frame`).

### Postup

1. `gmat_orbit(path)`: perioda, výška, úhel beta, podíl zatmění a sluneční tok. Podle nich vyberte horký a studený případ.
2. `import_gmat(analysis, case, path, selections, absorptivity, emissivity)`: přidá zatížení do stavu analýzy `heat` nebo
   `transient_heat`. `duration` 0 = jeden oběh, který se opakuje.
3. Přidejte podporu `radiation` na stejné plochy s okolím -270 °C a stejnou `emissivity`.
4. V `transient_heat` zvolte `dt` nejvýš několik desítek sekund a `end_time` několik oběhů, dokud se teploty neopakují.

MCP: nástroje `feab_gmat_orbit` a `feab_import_gmat`. V okně: Tools > Model Setup.

### Orientace

| `attitude` | Význam |
|---|---|
| `file` | Osy modelu jsou tělesové osy GMATu; otočení je z `Q1` až `Q4`. |
| `nadir` | Osa `pointing_axis` modelu (výchozí -z) míří k planetě, `velocity_axis` (výchozí +x) co nejblíž směru letu. |
| `sun` | Osa `pointing_axis` míří ke Slunci, `velocity_axis` co nejblíž směru letu. |

`Q4` je skalární část a kvaternion převádí inerciální složky na tělesové. Je to podle zdrojového kódu GMATu
(`Attitude::ToCosineMatrix`, `CSFixed`). Kontrola: u družice zaměřené k Zemi musí `file` a `nadir` dát stejnou tabulku.

### Předpoklady

- Planeta je koule bez atmosféry, polostín je zahrnutý.
- Výchozí hodnoty: Země albedo 0,30 a 237 W/m^2; Měsíc albedo 0,12, 5 W/m^2 a pod Sluncem navíc 1190 W/m^2. Jsou to střední
  hodnoty. Pro horký a studený případ zadejte vlastní (`albedo`, `planet_infrared`, `planet_infrared_day`, `flux`).
- Směr ke Slunci z data má přesnost asi 0,01 stupně (u Měsíce 0,15 stupně).

# Metody

Cesty testů a kódu níže jsou ve složce `modules/feab-space/`.

## orbit_load

### Účel
Teplo pohlcené plochami družice na oběžné dráze: slunce se zatměním, sluneční světlo odražené planetou (albedo)
a infračervené záření planety. Tabulka dráhy je v osách modelu; zadá se ručně, nebo ji z reportu GMATu vytvoří příkaz
`import_gmat`. Vlastní sálání ploch je samostatná podpora (`radiation` nebo `cavity_radiation` do vesmíru).

### Metoda
- Slunce: jako `solar_load` (rovnoběžný svazek, stíny modelu), krát viditelná část Slunce.
- Planeta je koule s difúzním povrchem. Plocha ji vidí jako vrchlík oblohy s polovičním úhlem asin(R / d). Vrchlík se rozdělí
  na paprsky: Gaussovy body v sin^2 úhlu od středu (`rings`) krát 12 směrů. Každý paprsek je svazek se stíny modelu.
- Zář paprsku: sluneční pásmo a S mu / pi, infračervené (q + q_den mu) / pi. mu = max(cos zeta, 0), zeta je zenitový úhel
  Slunce v místě, kde paprsek protne povrch. Pohlceno: alfa krát sluneční pásmo, eps krát infračervené.
- Čas: každý bod tabulky je jeden vektor zatížení s trojúhelníkovou časovou křivkou, takže zatížení je mezi body lineární.
  `period` tabulku opakuje. Váhy křivek jsou zvolené tak, že součet při činiteli 1 je časový průměr: ten bere ustálená
  analýza `heat`.

### Proč tato volba
Pohlcené teplo nezávisí na teplotě, je to tedy zatížení. Zatížení drží čísla dráhy, takže projekt nepotřebuje soubor
reportu ani GMAT; potřebuje jen tento modul. Pro plochu, která vidí celou planetu, je integrace přes vrchlík přesná.

### Vnitřní postup
- `feab_space.orbit_heat`: `cap_rays`, `PlanetView` (směr planety, který se nezmění o víc než 0,25 stupně, sdílí testy stínů), `hat_tables`.
- Paměť: jeden vektor zatížení na bod tabulky v `transient_heat`. Velký model má mít desítky bodů, ne stovky.
- Nezahrnuje odrazy mezi plochami, rozdílné albedo oceánu a pevniny ani zrcadlový odraz. Časový krok `dt` má být krátký
  proti zatmění; okraje kratší než krok se vystihnou jen přibližně.

### Kontroly
- `info["orbit"]`: časy a pohlcený výkon ze Slunce, albeda a planety [W] v každém bodě a jejich průměr.
- Odmítnou se časy, které nerostou, nulový směr, vzdálenost pod povrchem planety a plocha ve dvou výběrech.

### Ověření
`tests/test_orbit_load.py`: činitel osálání koule (R/d)^2 cos(lambda) a deska rovnoběžná se směrem k planetě; albedo
a denní strana Lambertovy koule (2/3); časový průměr v ustálené analýze; tenká deska přes dva oběhy proti obyčejné
diferenciální rovnici.

### Zdroje
1. D. G. Gilmore (ed.): Spacecraft Thermal Control Handbook, Vol. I. The Aerospace Press, 2002 (tepelné prostředí dráhy). (neověřeno)
2. J. R. Howell: A Catalog of Radiation Heat Transfer Configuration Factors (koule a rovinný prvek). (neověřeno)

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
  s příčným l v `directions` směrech příčné roviny (výchozí 36: nejhorší směr mezi dvěma z nich přidá nejvýše 0,4 %;
  8 směrů 7,6 %), samotné osové +-a a samotné příčné l.

### Proč tato volba
- Součinitele projektu závisí na způsobu ověření (kvalifikační nebo protoletový model, zkouška nebo jen výpočet) podle
  ECSS-E-ST-32-10; jsou to vstupy. Výchozí FOSY 1,1 a FOSU 1,25 jsou obvyklé hodnoty kovových konstrukcí ověřených
  kvalifikační zkouškou.
- Von Mises je podmínka plasticity tvárných kovů; rezerva k mezi pevnosti se stejným napětím je obvyklý tvar pružného
  výpočtu. Kompozity, vložky, šrouby a vzpěr potřebují vlastní kritéria (zde nejsou).
- Tři jednotkové stavy a superpozice dají každý směr příčného zatížení bez statického stavu pro každou kombinaci.

### Vnitřní postup
- `feab_space/margins.py` (numerika), příkaz relace `margins` v `feab_space/commands.py` (jen čtení).
- `exclude` = výběry, jejichž uzly a uzly do vzdálenosti `exclude_radius` mm se nepočítají (singularity napětí
  u podpor a bodových zatížení); `parts` omezí tabulku.
- Díl, jehož materiál nemá Re nebo Rm, nedostane rezervu, jen poznámku.
- Uzel na rozhraní dvou dílů se posuzuje jednou pro každý díl, pokaždé s napětím a pevností tohoto dílu.

### Kontroly
- Součinitel menší než 1: `CommandError`. `unit_cases` bez x, y a z nebo bez axial_g / lateral_g: `CommandError`.
- Výsledek, který není statický s napětím: `CommandError`.

### Ověření
- `tests/test_margins.py`: tyč na posuvných podporách v rovnoměrném tahu (sigma = F / A přesně): obě rezervy na 1e-9
  s FOSY 1,25, FOSU 1,4, KM 1,1; totéž s KQ 1,25 nevyhoví; QSL 7,5 g osově s 3 g příčně z jednotkových stavů:
  rozhodující napětí 7,5 sigma_1 a jeho rezerva na 1e-9, 26 vektorů zatížení; vyloučení zatížené plochy; vektory QSL
  a rozhodující řádek; ohřátý hliník na oceli: největší napětí a rezerva každého dílu z jeho vlastních prvků, v obou
  pořadích dílů.

### Zdroje
1. ECSS-E-ST-32-10C Rev.2: Space engineering - Structural factors of safety for spaceflight hardware. ESA-ESTEC, 2019.
   (neověřeno)
2. ECSS-E-HB-32-26A: Spacecraft mechanical loads analysis handbook. ESA-ESTEC, 2013. (neověřeno)

## bolt_margins

### Účel
Rezervy bezpečnosti šroubových spojů kosmického prostředku ve tvaru ECSS-E-HB-32-23: rozevření sevřených dílů,
mez kluzu a pevnosti šroubu a prokluz, pro každý FE šroub a zatěžovací stav (příkaz relace `bolt_margins`).

### Metoda
- Síly v každém stavu z rozdělení MKP podle [bolt_assessment](../../../docs/methods/cs/connections.md#bolt_assessment): F_SA (přírůstek síly ve šroubu),
  F_PA = F_A - F_SA (odlehčení sevřených dílů), F_Q (příčná síla přes rovinu spoje), M_b (ohyb šroubu).
- Předpětí: předpětí MKP F_V je jmenovité; F_V,max = (1 + Gamma) F_V, F_V,min = (1 - Gamma) F_V - F_Z - dF_th (Gamma
  rozptyl metody utahování, F_Z ztráta sednutím podle VDI 2230, pokud není zadaná, dF_th teplotní ztráta).
- Kd = KM KP KQ. MoS_sep = F_V,min / (FOS_sep Kd F_PA) - 1 (F_PA > 0); MoS_y = 1 / sqrt((sigma / Rp0,2)^2 + 3 (tau / Rp0,2)^2) - 1,
  sigma = (F_V,max + FOSY Kd F_SA+) / A_s + FOSY Kd |M_b| / W_s, tau = FOSY Kd F_Q / A_s; MoS_u stejně s Rm a FOSU;
  W_s = pi d_s^3 / 32, d_s = sqrt(4 A_s / pi); MoS_slip = mu q_F (F_V,min - Kd F_PA+) / (FOS_slip Kd F_Q) - 1 (mu > 0).
  Předpětí se součiniteli nenásobí (není to vnější zatížení).
- tau = 0 jen tehdy, když F_Q přenese tření (zadané mu a MoS_slip >= 0). Bez součinitele tření, nebo když spoj proklouzne,
  nese celou F_Q šroub (`F_Q_carried_by`), závit ve střižné rovině.

### Proč tato volba
- Lineární MKP dá rozdělení sil ve spoji (součinitel zatížení Phi z tuhosti skutečných dílů); rezervy příručky pak
  potřebují jen rozsah předpětí a součinitele, což jsou data projektu (vstupy).
- Samotné rozevření (nelineární otevření) modeluje `nonlinear_static` s kontaktem a předepnutými šrouby
  ([analýzy: nonlinear_static](../../../docs/methods/cs/analyses_nonlinear.md#nonlinear_static)); tato rezerva je návrhová kontrola lineárního výpočtu.

### Vnitřní postup
- `feab_space/bolt_margins.py` (numerika), příkaz relace `bolt_margins` spustí `bolt_assessment.assess` pro síly a vezme d,
  třídu a A_s každého šroubu z jeho nosníku (`info["constraints"]["beams"]`), Rp0,2 a Rm podle ISO 898-1 / 3506-1.
- Síly pod 1e-6 F_V se počítají jako nula (zaokrouhlení stavu předpětí).
- Výchozí hodnoty (nahradit hodnotami projektu): rozptyl 0,25, FOSY 1,1, FOSU 1,25, FOS_sep 1,2, FOS_slip 1,1.

### Kontroly
- Šroub bez předpětí, F_V,min <= 0, součinitel menší než 1, rozptyl mimo 0 ... 1: `CommandError`.

### Ověření
- `tests/test_bolt_margins.py::test_ecss_bolt_margins_by_hand`: dvě desky s M10 8.8, F_V 10 kN, F_A 4 kN, F_Q 500 N:
  čtyři rezervy ručně ze sil MKP na 1e-12; stav předpětí nemá rezervu rozevření ani prokluzu.
- `test_a_bolt_without_friction_carries_the_transverse_force`: M8 8.8 s 20 kN příčně: bez tření záporná rezerva.

### Zdroje
1. ECSS-E-HB-32-23A: Space engineering - Threaded fasteners handbook. ESA-ESTEC, 2010. (neověřeno)
2. VDI 2230 Part 1: Systematic calculation of highly stressed bolted joints. VDI, 2015 (ztráta sednutím F_Z).
3. NASA-STD-5020B: Requirements for threaded fastening systems in spaceflight hardware. NASA, 2021. (neověřeno)
