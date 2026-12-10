# FEAB method documentation / Dokumentace metod FEAB

This folder describes every solver, kernel method, analysis type and analytic calculator of FEAB.
Each entry tells what the method does, why FEAB uses it and what happens internally.
The entries quote the numbers of the code (tolerances, defaults, limits).

Tato složka popisuje každý řešič, metodu jádra, typ analýzy a analytický kalkulátor programu FEAB.
Každé heslo říká, co metoda dělá, proč ji FEAB používá a co se děje uvnitř.
Hesla uvádějí čísla z kódu (tolerance, výchozí hodnoty, meze).

Step-by-step user guide / Uživatelská příručka krok za krokem: [docs/guide](../guide/README.md).

## Files / Soubory

| Topic | English | Česky |
|---|---|---|
| Solvers and the mesher | [en/solvers.md](en/solvers.md) | [cs/solvers.md](cs/solvers.md) |
| Kernel methods (element, assembly, recovery, mass, checks) | [en/kernel.md](en/kernel.md) | [cs/kernel.md](cs/kernel.md) |
| Analysis types (one entry per type key) | [en/analyses.md](en/analyses.md) | [cs/analyses.md](cs/analyses.md) |
| Analytic calculators (one entry per calculator kind) | [en/analytic.md](en/analytic.md) | [cs/analytic.md](cs/analytic.md) |
| Links between analyses | [en/links.md](en/links.md) | [cs/links.md](cs/links.md) |
| Connections (FE bolt, VDI 2230 and ECSS-E-HB-32-23 bolt margins, tied non-matching meshes) | [en/connections.md](en/connections.md) | [cs/connections.md](cs/connections.md) |
| Shells (CalculiX S6: shell_static, shell_modal, layered shells PCOMP) | [en/shells.md](en/shells.md) | [cs/shells.md](cs/shells.md) |
| 2D sections (CalculiX CAX6 / CPS6 / CPE6: twod_static, twod_modal) | [en/twod.md](en/twod.md) | [cs/twod.md](cs/twod.md) |
| Supports and loads (remote loads and supports, supports in local axes, elastic and compression-only support, point and surface mass, rotation, hydrostatic and bearing loads) | [en/loads.md](en/loads.md) | [cs/loads.md](cs/loads.md) |
| Result post-processing (load combinations, envelopes, paths and linearization, section forces, ZZ error, submodel, Neuber / Glinka, ECSS margins of safety, sine resonances and notching, EN 1993-1-1 member checks) | [en/results.md](en/results.md) | [cs/results.md](cs/results.md) |

The two languages have the same files, the same entries and the same facts.
An entry heading is the key that the program uses, for example `## static` or `## beam`.

Obě jazykové verze mají stejné soubory, stejná hesla a stejná fakta.
Nadpis hesla je klíč, který používá program, například `## static` nebo `## beam`.

## How to read an entry / Jak číst heslo

Every entry has these subsections, in this order:

| English | Česky | Content |
|---|---|---|
| Purpose | Účel | What the method calculates and for which task. |
| Method | Metoda | The equations, in plain text. |
| Why this option | Proč tato volba | The alternatives and why FEAB does not use them. |
| Internal procedure | Vnitřní postup | What happens internally: defaults and where they come from, assumptions, limits, tolerances, what the user does not see. |
| Checks | Kontroly | The self-checks of the program and the limits at which it stops. |
| Validation | Ověření | The FEAB tests that prove the method, with their tolerances. |
| Sources | Zdroje | Numbered list of papers, standards, books and software documents. |

A source marked "(not verified)" was not confirmed by a search when this documentation was written.
All other sources were checked against a bibliographic record or the publisher page.

Zdroj označený „(neověřeno)“ nebyl při psaní této dokumentace potvrzen vyhledáním.
Ostatní zdroje byly porovnány s bibliografickým záznamem nebo se stránkou vydavatele.

Units of the program: mm, N, t, s, MPa; heat in degC, W, W/m^2, W/(m K), J/(kg K).
Code references use the form `file.py` or `module.function`.

## Language rules / Jazyková pravidla

The English text follows the ASD-STE100 Simplified Technical English rules:
short sentences (descriptive at most 25 words, procedural at most 20), one topic per sentence,
active voice, present tense, one word for one meaning, lists for steps, paragraphs of at most six sentences.
Technical names (rslab, Lanczos, HHT-alpha) stay as they are.

Český text používá stejné zásady: krátké věty, jedno téma ve větě, činný rod, přítomný čas,
stále stejný termín pro stejnou věc. Český text má stejnou stavbu a stejná fakta jako anglický.

## Keeping the documentation true / Udržování dokumentace

`tests/test_docs.py` checks that every analysis type of `feab.analyses.TYPES` and every calculator kind of
`feab.analytic.registry` has an entry in both languages, and that each entry has the same subsections in both.
When code changes a number that an entry quotes, change the entry in both languages.

`tests/test_docs.py` kontroluje, že každý typ analýzy a každý druh kalkulátoru má heslo v obou jazycích
a že každé heslo má v obou jazycích stejné pododdíly. Když kód změní číslo, které heslo uvádí, opravte heslo v obou jazycích.
