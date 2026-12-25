# Nástroje modulu feab-fracture

Vytvořeno z nápovědy modulu (`python -m feab.ui.tool_help`). Stejný text ukazuje tlačítko **Nápověda** v okně nástroje.

## Posouzení trhliny (BS 7910 FAD, Paris)

Příkaz: `crack_assessment` (volitelný modul `feab-fracture`)

*Posouzení trhliny podle BS 7910 (diagram FAD, úroveň 1) a růst trhliny podle Parise – kritická velikost a životnost.*

### K čemu
Zjistíte, zda daná trhlina vyhoví, jaká je kritická velikost a kolik cyklů zbývá do porušení.

### Co potřebuje
Vyřešenou statiku se sítí tet10. Napětí se vezme na dráze přes stěnu (jako **Dráha a linearizace napětí**).

### Postup
1. **Počáteční bod** = bod na povrchu, kde trhlina začíná; **Koncový bod** = bod na protějším povrchu stěny.
2. **Těleso s trhlinou** a **Tvar trhliny** (deska: povrchová, vnitřní, rohová, průchozí, okrajová; válec; tyč; díra).
3. Rozměry trhliny **a** (hloubka) a **c** (polovina délky).
4. Materiál: **Lomová houževnatost K_mat** [MPa√m], Re a Rm (0 = z materiálu), Parisův zákon **C**, **m**, práh **dK_th**.
5. Cyklus: **Zatěžovací stav** a **Stav minima** (nebo **Součinitel rozkmitu**).
6. **Požadovaná životnost** v blocích (0 = bez kontroly).

### Výsledek
K_r, L_r a bod v diagramu FAD, součinitel zatížení k čáře FAD, kritická velikost, životnost v cyklech a blocích a
průběh růstu a, c.

### Pozor
Všechna napětí se berou jako primární. Výchozí C a m (1,65e-8, 3) jsou z BS 7910 pro ocel na vzduchu; pro jiné
prostředí volte podle normy.

### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Počáteční bod * (`start`) | Bod na povrchu, kde trhlina začíná. | [0.0, 0.0, 0.0] mm |
| Koncový bod * (`end`) | Bod na protějším povrchu stěny. | [0.0, 0.0, 10.0] mm |
| Těleso s trhlinou (`geometry`) | deska, válec (trubka, nádoba), plná kruhová tyč nebo deska s dírou. (`plate` = Deska, `cylinder` = Válec (trubka, nádoba), `bar` = Kruhová tyč, `hole` = Deska s dírou) | `plate` |
| Tvar trhliny (`crack`) | Deska: povrchová, vnitřní, rohová, průchozí, okrajová; válec: povrchová, průchozí; tyč: povrchová, obvodová; díra: průchozí. (`surface` = Povrchová (poloeliptická), `embedded` = Vnitřní, `corner` = Rohová, `through` = Průchozí stěnou, `edge` = Okrajová, `circumferential` = Obvodová (po celém obvodu)) | `surface` |
| Hloubka trhliny a (`a`) | Hloubka trhliny a (vnitřní trhlina: poloviční výška). | 2.0 mm |
| Poloviční délka c (`c`) | Poloviční délka c trhliny podél povrchu. | 10.0 mm |
| Šířka desky (`width`) | Šířka desky (0 = široká deska). | 0.0 mm |
| Povrch s trhlinou (`location`) | Válec: povrch v počátečním bodě. (`inside` = Uvnitř, `outside` = Vně) | `inside` |
| Orientace (`orientation`) | Válec: trhlina podél osy (obvodové napětí), nebo kolem osy (osové napětí). (`axial` = Podélná, `circumferential` = Obvodová) | `axial` |
| Vnitřní poloměr R_i (`Ri`) | Válec: vnitřní poloměr. | 0.0 mm |
| Průměr tyče D (`D`) | Průměr tyče (0 = délka dráhy). | 0.0 mm |
| Poloměr díry (`hole_radius`) | Deska s dírou: poloměr díry. | 0.0 mm |
| Trhliny u díry (`cracks`) | Díra: trhlina na jedné, nebo na obou stranách. (`1`, `2`) | 1 |
| Hloubka středu d (`d`) | Vnitřní trhlina: hloubka jejího středu pod počátečním povrchem (0 = střed stěny). | 0.0 mm |
| Bráněný ohyb (`bending_restrained`) | Okrajová trhlina: ohyb průřezu je bráněn (výchozí: volný ohyb). | False |
| U paty svaru (`weld_toe`) | Povrchová trhlina u paty svaru: součinitel M_k podle Bownesse a Leeho. | False |
| Délka přípoje L (`weld_L`) | Pata svaru: délka přípoje L od paty k patě. | 0.0 mm |
| Zatěžovací stav (`case`) | Zatěžovací stav, který se vyhodnotí. |  |
| Stav minima (`case_min`) | Stav s nejmenším napětím cyklu (prázdné = součinitel rozkmitu × stav). |  |
| Součinitel rozkmitu (`range_factor`) | Rozkmit napětí / napětí stavu. | 1.0 |
| Houževnatost K_mat * (`K_mat`) | Lomová houževnatost materiálu. | 100.0 MPa √m |
| Mez kluzu Re (`Re`) | Mez kluzu (0 = z materiálu). | 0.0 MPa |
| Mez pevnosti Rm (`Rm`) | Mez pevnosti (0 = z materiálu). | 0.0 MPa |
| Parisova konstanta C (`C`) | Součinitel C Parisova zákona (da/dN v mm/cyklus, dK v MPa sqrt(m)). | 1.65e-08 |
| Parisův exponent m (`m`) | Exponent m Parisova zákona. | 3.0 |
| Práh dK_th (`dK_th`) | Prahový rozkmit součinitele intenzity napětí: pod ním trhlina neroste. | 2.0 MPa √m |
| Cyklů v bloku (`cycles_per_block`) | Počet cyklů zatížení v jednom bloku (např. jeden let, jeden den). | 1.0 |
| Požadovaná životnost (`design_blocks`) | Požadovaná životnost v blocích (0 = bez kontroly). | 0.0 |
