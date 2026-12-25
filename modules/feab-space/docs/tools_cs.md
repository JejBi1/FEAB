# Nástroje modulu feab-space

Vytvořeno z nápovědy modulu (`python -m feab.ui.tool_help`). Stejný text ukazuje tlačítko **Nápověda** v okně nástroje.

## Rezervy bezpečnosti ECSS

Příkaz: `margins` (volitelný modul `feab-space`)

*Rezervy bezpečnosti podle ECSS-E-ST-32-10 (kosmický průmysl): MoS vůči mezi kluzu a pevnosti pro každý díl.*

### K čemu
Posudek dílů podle evropské kosmické normy. Pro každý díl a zatěžovací stav:

- MoS_yield = Re / (FOSY · KM · KP · KQ · σ_vM) − 1
- MoS_ultimate = Rm / (FOSU · KM · KP · KQ · σ_vM) − 1

Kladná rezerva = vyhovuje, záporná = nevyhovuje.

### Co potřebuje
Vyřešenou statiku. Materiál každého dílu musí mít **Re** a **Rm** (materiál z knihovny je má).

### Pole
- **FOSY**, **FOSU** = součinitele bezpečnosti k mezi kluzu a pevnosti (ECSS letový hardware 1,1 a 1,25; zkušební
  kusy a jiné obory podle zadání).
- **KM** model, **KP** projekt, **KQ** kvalifikace: další součinitele nejistoty, 1 = žádný.
- **Zatěžovací stavy**: prázdné = všechny stavy a kombinace.

### Výsledek
Tabulka dílů: rozhodující stav, největší von Mises, MoS k mezi kluzu a pevnosti a nejmenší rezerva.

### Pozor
Rezerva se počítá z největšího napětí dílu, tedy i ze singularity u podpory. Zkontrolujte místo maxima (**Horká místa**).
Teplotně závislé materiály berou Re(T), Rm(T) v každém uzlu.

### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Zatěžovací stavy (`cases`) | Názvy zatěžovacích stavů nebo kombinací oddělené čárkou (prázdné = všechny). |  |
| Součinitel bezpečnosti k mezi kluzu FOSY (`FOSY`) | Součinitel bezpečnosti k mezi kluzu (ECSS-E-ST-32-10: 1,1 pro letový hardware). | 1.1 |
| Součinitel bezpečnosti k mezi pevnosti FOSU (`FOSU`) | Součinitel bezpečnosti k mezi pevnosti (ECSS-E-ST-32-10: 1,25 pro letový hardware). | 1.25 |
| Součinitel modelu KM (`KM`) | Součinitel modelu (nejistota výpočtového modelu; 1 = žádná). | 1.0 |
| Součinitel projektu KP (`KP`) | Součinitel projektu (rezerva požadovaná projektem; 1 = žádná). | 1.0 |
| Kvalifikační součinitel KQ (`KQ`) | Kvalifikační součinitel (1 = žádný). | 1.0 |

## Rezervy šroubů (ECSS)

Příkaz: `bolt_margins` (volitelný modul `feab-space`)

*Rezervy šroubů podle ECSS-E-HB-32-23: rozevření spoje, mez kluzu a pevnost šroubu, prokluz.*

### K čemu
Posudek šroubů v kosmickém stylu s rozptylem předpětí a součiniteli bezpečnosti.

### Co potřebuje
Statiku se šrouby (jako **Posouzení šroubů**).

### Pole
- **Rozptyl předpětí**: přesnost utahování (0,25 = ±25 % momentový klíč; 0,1 úhlové utažení).
- **FOSY**, **FOSU**, **FOS_sep** (rozevření), **FOS_slip** (prokluz): součinitele bezpečnosti.
- **Součinitel tření**: > 0 zapne posudek prokluzu.

### Výsledek
Pro každý šroub a stav rezervy (MoS) a rozhodující, nejmenší rezerva šroubu a vyhověl / nevyhověl.

### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Zatěžovací stavy (`cases`) | Názvy zatěžovacích stavů nebo kombinací oddělené čárkou (prázdné = všechny). |  |
| Rozptyl předpětí (`scatter`) | Rozptyl předpětí podle způsobu utahování (0,25 = ±25 %, momentový klíč). | 0.25 |
| Součinitel bezpečnosti k mezi kluzu FOSY (`FOSY`) | Součinitel bezpečnosti k mezi kluzu (ECSS-E-ST-32-10: 1,1 pro letový hardware). | 1.1 |
| Součinitel bezpečnosti k mezi pevnosti FOSU (`FOSU`) | Součinitel bezpečnosti k mezi pevnosti (ECSS-E-ST-32-10: 1,25 pro letový hardware). | 1.25 |
| Součinitel bezpečnosti k rozevření FOS_sep (`FOS_sep`) | Součinitel bezpečnosti proti rozevření spoje. | 1.2 |
| Součinitel bezpečnosti k prokluzu FOS_slip (`FOS_slip`) | Součinitel bezpečnosti proti prokluzu. | 1.1 |
| Součinitel tření (`mu`) | Tření v rovině spoje pro rezervu proti prokluzu. 0 = bez posudku prokluzu. | 0.0 |
