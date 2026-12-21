# Data z GMATu

Modul přečte report programu GMAT a vytvoří z něj tepelné zatížení družice ve FEABu: slunce se zatměním, albedo
a infračervené záření planety. GMAT neobsahuje ani nespouští.

**Stav:** vyzkoušeno na uměle vytvořených reportech ve formátu GMATu, zatím ne na souboru přímo z GMATu. Po prvním importu
porovnejte periodu, výšku a zatmění z příkazu `gmat_orbit` s tím, co ukazuje GMAT.

Kód: `modules/feab-gmat/feab_gmat/` (`reader.py` čtení, `orbit.py` dráha, `commands.py` příkazy). Fyziku počítá jádro FEABu:
zatížení `orbit_load` (`docs/methods/cs/kernel.md`).

## Co nastavit v GMATu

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

## Postup

1. `gmat_orbit(path)`: perioda, výška, úhel beta, podíl zatmění a sluneční tok. Podle nich vyberte horký a studený případ.
2. `import_gmat(analysis, case, path, selections, absorptivity, emissivity)`: přidá zatížení do stavu analýzy `heat` nebo
   `transient_heat`. `duration` 0 = jeden oběh, který se opakuje.
3. Přidejte podporu `radiation` na stejné plochy s okolím -270 °C a stejnou `emissivity`.
4. V `transient_heat` zvolte `dt` nejvýš několik desítek sekund a `end_time` několik oběhů, dokud se teploty neopakují.

MCP: nástroje `feab_gmat_orbit` a `feab_import_gmat`. V okně: Tools > Model Setup.

## Orientace

| `attitude` | Význam |
|---|---|
| `file` | Osy modelu jsou tělesové osy GMATu; otočení je z `Q1` až `Q4`. |
| `nadir` | Osa `pointing_axis` modelu (výchozí -z) míří k planetě, `velocity_axis` (výchozí +x) co nejblíž směru letu. |
| `sun` | Osa `pointing_axis` míří ke Slunci, `velocity_axis` co nejblíž směru letu. |

`Q4` je skalární část a kvaternion převádí inerciální složky na tělesové. Je to podle zdrojového kódu GMATu
(`Attitude::ToCosineMatrix`, `CSFixed`). Kontrola: u družice zaměřené k Zemi musí `file` a `nadir` dát stejnou tabulku.

## Předpoklady

- Planeta je koule bez atmosféry, polostín je zahrnutý.
- Výchozí hodnoty: Země albedo 0,30 a 237 W/m^2; Měsíc albedo 0,12, 5 W/m^2 a pod Sluncem navíc 1190 W/m^2. Jsou to střední
  hodnoty. Pro horký a studený případ zadejte vlastní (`albedo`, `planet_infrared`, `planet_infrared_day`, `flux`).
- Směr ke Slunci z data má přesnost asi 0,01 stupně (u Měsíce 0,15 stupně).
