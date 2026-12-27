# 2. První výpočet krok za krokem

[Obsah průvodce](../README.md) · Předchozí: [1. Instalace](01_install.md) · Další: [3. Typické úlohy](03_typical_tasks.md)

Příklad: ocelový díl ze STEP, vetknutý na jedné ploše, zatížený silou na druhé ploše. Lineární statika.
Všechny hodnoty jsou v mm, N, MPa, t a s ([jednotky](00_how_to_use.md#jednotky)).

## Krok 1: Import geometrie

1. **Soubor > Importovat STEP...** (nebo tlačítko **Importovat STEP...** na úvodní stránce, nebo **STEP** v pásu
   fáze **Model**).
2. Vyberte soubor. FEAB ukáže jeho plochy ještě bez sítě (díl za pár sekund, sestavu s tisíci ploch asi za půl minuty).
   Model z kvádrů se také kreslí hned.
3. Zkontrolujte ve stromu pod **Geometrie** a **Díly**, že tam jsou všechny díly sestavy.
4. V panelu **Vlastnosti** se otevře stránka **Geometrie** (později klikněte ve stromu na **Geometrie**). Nastavení importu:
   - **Kvalita zobrazení** (**Hrubá** až **Velmi jemná**): jak hladce se model kreslí před síťováním. Na síť a výsledky nemá vliv.
     FEAB si ji pamatuje pro další import.
   - **Odstranit tvary menší než**: hrany a plochy menší než zadaná velikost v mm FEAB při načtení odstraní. Použijte to, když
     drobné tvary brání síťování nebo zbytečně zjemňují síť. 0 = tvar zůstane, jak je v souboru. Opravu, která by změnila
     počet dílů nebo objem o víc než 0,5 %, FEAB odmítne.

Díl, který nechcete počítat, vynecháte pravým tlačítkem > **Vynechat (nesíťovat ani neřešit)**. **Skrýt** díl jen
nekreslí, počítá se dál.

| Co jde importovat | Formáty |
|---|---|
| CAD | STEP, IGES, BREP |
| Síť (z její hranice se udělá těleso) | STL, MSH, BDF, UNV, VTK, INP |

- Soubor MSH musí být síť Gmsh (první řádek `$MeshFormat`, nebo `$NOD` formátu MSH 1). Skripty Gmsh FEAB nespouští.
- Síťovou cestu (`\\server\sdílení`) FEAB nečte. Použijte připojenou jednotku (písmeno disku).

## Krok 2: Materiál z knihovny

1. **Materiály > Knihovna materiálů...**
2. Do pole hledání napište název nebo číslo: `S355`, `1.0577`, `11 523`, `A36`, `6061` ...
3. Vyberte řádek. Na kartě **Podrobnosti** zkontrolujte E, ν, hustotu, Re, Rm.
4. **Přidat do projektu**.

Jeden materiál v projektu platí pro všechny díly. Pro víc materiálů přiřaďte materiál každému dílu:
strom **Díly** > klik na díl > v panelu **Vlastnosti** pole **Materiál** > **Použít**.

Vlastní materiál: **Materiály > Nový materiál...** Formulář má skupiny (Pružnost, Hustota, Tepelné vlastnosti, Pevnost,
Únava ...). Seznam **Knihovna:** a tlačítko **Použít hodnoty** je vyplní z knihovny.

## Krok 3: Výběry ploch

Podpory a zatížení se odkazují na pojmenované výběry.

1. V hlavičce pohledu nastavte režim výběru **Plochy** (jiné: **Hrany**, **Body**).
2. Klikněte na plochu. **Shift + klik** přidá další plochu.
3. Klikněte na **Výběr z vybraných** (nebo **Přidat > Výběr (z vybraných ploch)**, nebo **Výběr** v pásu fáze Model).
4. V panelu **Vlastnosti** vyplňte **Název** (například `Vetknuti`). Pole **Plochy** je už vyplněné.
5. **Použít**.
6. Opakujte pro plochu zatížení (například `Sila`).

Výběr můžete udělat i přímo ve formuláři podpory nebo zatížení: klikněte na plochu v modelu a pak na **Použít označené**.

Výběr může místo ploch používat pravidla **Díly**, **Rovina** (s tolerancí) a **Kvádr**. Platit musí každé zadané pravidlo.

## Krok 4: Uložení

**Soubor > Uložit** (Ctrl+S). Projekt je soubor `*.feab.json`. Hvězdička `*` v titulku okna = neuložené změny.
Soubor STEP nechte ve složce projektu.

**Úpravy > Zpět** (Ctrl+Z) a **Znovu** (Ctrl+Y) vracejí změny modelu, i import a výměnu geometrie.

## Krok 5: Analýza, podpora, zatížení

![Schéma okrajových podmínek konzoly](../images/cs/sketch_cantilever_bc.png)

![Fáze Nastavení se symboly podpor a zatížení](../images/cs/window_setup.png)

1. Přepněte do fáze **Nastavení**.
2. V pásu klikněte na **Analýza**. Ve formuláři: **Název**, **Typ** = Statika, **Síť** = `default`. **Použít**.
3. Klikněte na **Podpora**. Zvolte druh **Vetknutí** a v poli **Výběr** výběr `Vetknuti`. **Použít**.
4. Klikněte na **Zatížení**. V poli **Zatěžovací stav** vyberte stav nebo napište nový název, například `LC1`. Pak druh:
   - **Síla**: **Výběr** = `Sila`, **Síla F** = celková síla (Fx, Fy, Fz) v N, nebo
   - **Tlak**: **Tlak p** v MPa; kladný tlak působí do tělesa.

   **Použít**.
5. Pro vlastní tíhu přidejte zatížení **Zrychlení (tíha)**. Materiál musí mít hustotu.
6. Zkontrolujte obrázek: zaškrtněte **Nastavení** v hlavičce pohledu. Šipky musí mířit tam, kam čekáte.

Popis pole je v bublině nad jeho názvem ([Formuláře](09_window.md#formuláře)).

## Krok 6: Síť

Po importu FEAB sám vyplní hodnoty kvality **Střední**, pokud jste nastavení sítě ještě neměnili.

1. Ve stromu **Sítě** klikněte na `default`.
2. V panelu **Vlastnosti** vyberte **Kvalita (jemnost)**: **Hrubá**, **Střední**, **Jemná** nebo **Velmi jemná**. FEAB vyplní velikost
   prvku, nejmenší prvek a počet prvků na kružnici podle tloušťky stěn a oblých tvarů modelu a napíše zhruba počet prvků.
   Odhad je přesný asi na dvojnásobek, u hodně členitého dílu může být prvků i víc. Pro první výpočet stačí **Hrubá** nebo
   **Střední**.

   Hodnoty můžete změnit: **Velikost prvku** = největší velikost prvku v mm (výchozí 5), vhodná je 1/3 až 1/2 nejtenčí stěny.
3. Kde je potřeba, síť zjemněte (nepovinné), pak **Použít**:
   - zakřivené plochy: **Prvků na celou kružnici**,
   - jedno místo: otevřete **Rozšířené nastavení** a v něm **Jemnější síť jen někde**. Jsou tam tabulky **Velikosti
     na plochách**, **Zjemňovací koule** a **Velikosti podle dílů** a pole **Nejmenší prvek**. Plochy označte v modelu
     a klikněte na **Použít označené**.

   Ostatní skupiny rozšířeného nastavení jsou pro zvláštní úlohy.
4. Fáze **Model** > **Síť**. Síť `default` je síť prvků tet10 (kvadratické čtyřstěny).
5. Zkontrolujte kvalitu: v hlavičce pohledu přepněte obarvení na **Kvalita sítě**. Barva ukazuje nejmenší poměr Jacobiánů
   prvků u každého uzlu povrchu (1 = ideální, pod 0,1 = zdeformovaný prvek, 0 a méně = převrácený prvek).

Síť nemusíte vytvářet ručně: **Řešit** síťuje samo, když síť chybí.

Když jsou prvky moc velké pro tenkou stěnu nebo malé zaoblení, FEAB zkusí síť znovu a na těch plochách prvky sám zmenší.
Které plochy to jsou, napíše do stavového řádku a do bubliny u sítě ve stromu. Když síť nevznikne ani tak, hláška uvede díl,
plochu a místo, například mezeru v povrchu dílu. Prvkům na malých zaobleních, které by se zakřivenými hranami převrátily,
narovná FEAB hrany.

## Krok 7: Kontrola nastavení

1. Fáze **Nastavení** > **Kontrola**.
2. Okno **Kontrola nastavení** vypíše řádky s **Úroveň** (chyba / varování / poznámka), **Položka**, **Zpráva**.
3. Opravte všechny chyby a přečtěte si varování.

Stejná kontrola běží před každým řešením. Chyba řešení zastaví. Při varování se okno zeptá: **Přesto řešit**.
Význam častých hlášení je v [kapitole 5](05_checking_results.md#varování-kontroly-nastavení).

## Krok 8: Výpočet

1. Ve stromu vyberte analýzu (řeší se vybraná analýza).
2. Fáze **Nastavení** > **Řešit**.
3. Průběh je ve stavovém řádku. Výpočet můžete zrušit.
4. Po dokončení okno ukáže výsledek. Stav analýzy ve stromu: `vyřešeno`, `neaktuální`, `chyba`.

Po změně modelu zůstane starý výsledek na obrazovce se štítkem **NEAKTUÁLNÍ**. Sonda a export jsou vypnuté,
dokud analýzu znovu nevyřešíte. Nový výběr nebo materiál, který zatím nic nepoužívá, výsledek neaktuálním neudělá.

## Krok 9: Výsledky

![Zobrazení výsledků napětí von Mises](../images/cs/window_results.png)

Ve fázi **Výsledky**:

1. V panelu **Zobrazení výsledku** vyberte **Pole** (napětí von Mises, posuv ...) a **Stav**.
2. Podívejte se na zdeformovaný tvar. Díl se musí pohnout tam, kam ho zatížení tlačí.
3. Podívejte se na místo maxima. Osamělá špička u vetknuté hrany nebo v ostrém rohu bývá
   [singularita](05_checking_results.md#singularity). Napětí kolem ní uvidíte, když stáhnete posuvník **Max** dolů nebo
   použijete **Špičky**.
4. Dole v panelu **Výsledky** otevřete **Reakce**. Nerovnováha musí být blízko nuly
   ([rovnováha](05_checking_results.md#rovnováha)).
5. Otevřete **Bezpečnost**: největší napětí von Mises a bezpečnost k Re a Rm pro každý díl. Přečtěte si **Varování**.

Skupina **NÁSTROJE** v pásu má **Horká místa** (největší lokální extrémy), **Dráha** (průběh po úsečce, linearizace napětí)
a **Řezová síla**. Všechny ovládací prvky zobrazení: [9. Okno programu](09_window.md#výsledky-zobrazení).

## Krok 10: Zpráva a export

1. Fáze **Výsledky** > **Zpráva**.
2. V okně **Výpočtová zpráva** vyberte analýzy, pole pro obrázky, jazyk a název. Když potřebujete PDF, zaškrtněte
   **Zapsat také PDF**.
3. **Zapsat zprávu**. Zpráva je HTML (a PDF). Na konci má blok reprodukovatelnosti: verze, SHA-256 projektu, síť.

Export: skupina **VÝSTUP** v pásu nebo **Soubor**: **PNG** (snímek pohledu), **Animace** (GIF nebo snímky PNG),
**CSV**, **VTU** (ParaView).

## Typické chyby

- **Podpora jen v jednom směru nebo jen symetrie** → model je mechanismus. Kontrola hlásí `no_support` nebo `mechanism`.
- **Síla do bodu nebo hrany místo na plochu** → singularita: napětí roste se zjemněním sítě. Na ploše se celková síla
  rozdělí na výběr.
- **Tlak se špatným znaménkem**: kladný tlak tlačí do tělesa.
- **Hustota v kg/m³**: FEAB bere t/mm³ (7850 kg/m³ = 7,85e-9).
- **Výběr po změně STEP ukazuje jinam**: použijte **Soubor > Nahradit geometrii (STEP)...**, ne nový import. Plochy výběrů
  najde znovu podle těžiště, normály a velikosti plochy.
- **Analýza ve stromu není vybraná** → **Řešit** hlásí „Nejdřív přidejte nebo vyberte analýzu“.
- **Soubor STEP mimo složku projektu**: relativní cesta ke STEP se čte ze složky projektu, proto nechte oba
  soubory v jedné složce.
