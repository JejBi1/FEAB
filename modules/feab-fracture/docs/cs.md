# stress_intensity: J a K trhliny v síti

## Účel
J-integrál a součinitele intenzity napětí K_I, K_II, K_III podél rovného čela trhliny, která je součástí sítě vyřešené
statické analýzy. Trhlinu, která v síti není, posuzuje příkaz `crack_assessment` ([assessment_cs.md](assessment_cs.md)).

## Použití
`stress_intensity(analysis, start, end, direction, case="", points=11, radius=0, contours=5)`; MCP `feab_stress_intensity`;
v okně Nástroje > Posudky.

- Geometrie: šev ze sítě (nastavení sítě `cracks`, doporučeno), tenká štěrbina s ostrou špičkou, nebo polovina tělesa rozříznutá v rovině symetrie (podpora jen na
  nerozlomené části). Polovinu příkaz pozná: J a K_I se zdvojnásobí, K_II = K_III = 0.
- `start`, `end`: konce čela, musí ležet na hraně geometrie. `direction`: směr růstu trhliny.
- `radius`: poloměr vnější kontury (0 = 5 délek prvku na čele); kontury leží mezi polovinou a celým poloměrem.
- Síť: na čele zjemnit (zjemňovací koule podél čela), vzdálenost poloh nesmí být menší než délka prvku.
- Výstup na každé poloze: J [N/mm], K_I, K_II, K_III a K_J = sqrt(E' J) [MPa sqrt(m)] jako průměr kontur a rozptyl J.
  1 MPa sqrt(m) = 31,62 MPa sqrt(mm).

## Metoda
Osy: x1 směr růstu, x2 normála trhliny, x3 tečna čela. Doménový integrál [1, 2] s vahou q = q_r(r) q_s(s) v uzlech sítě:

- J int q_s ds = int_V (sigma_ij u_j,1 - W delta_1i) q,i dV
- interakční integrál [3] s rovinně deformačním Williamsovým polem každého módu (K = 1); K_I = E' I / 2, K_II = E' I / 2,
  K_III = mu I, E' = E / (1 - nu^2). Na koncových plochách tělesa se odečítá int n_i sigma^a_ij u_j,1 q dA, protože pomocné
  pole tam na rozdíl od tělesa není bez napětí.

Integrand se sestaví jednou do uzlového vektoru (Gaussovy body matice tuhosti); každá kontura a poloha je skalární součin.

## Meze
- Jen `static` na síti tet10, lineární izotropní materiál, jeden materiál v doméně, rovné čelo.
- Teplotní přetvoření stavu: chyba. Zatížení uvnitř domény (tlak na lících, objemová síla): varování, jeho práce chybí.
- Doména nesmí zasáhnout jiný povrch (dno vrubu, otvor, zadní stěnu): chyba.
- Kontakt lící není; K_I < 0 dá varování.
- Na volném povrchu nemá singularita přesně tvar r^-0,5; K v koncových bodech je smluvní hodnota.

## Ověření
- `test_williams_gradient_...`: derivace polí numericky, líce bez napětí, 1 / sqrt(2 pi r) na ligamentu.
- `test_mixed_mode_of_a_given_field`: zadané K_I, K_II, K_III se vrátí do 3 % na každé kontuře.
- `test_edge_crack_in_tension_against_tada`: okrajová trhlina a/W = 0,5 [4]: 2,4 až 3,2 % pod řešením při prvcích a/10, 1,3 až
  1,7 % při a/20.
- `test_seam_with_quarter_points_against_tada`: celá deska se švem a čtvrtinovými uzly, prvky a/5: odchylka 1,0 %, bez
  čtvrtinových uzlů 4,8 %.
- CT vzorek W = 40, B = 10, a = 15 mm, 1000 N proti Abaqusu (konturový integrál, C3D20R): viz `vypocty/CT_vzorek`, K_I ve
  středu tloušťky 115,3 proti 115,2 MPa sqrt(mm), na povrchu 101,2 proti 98,7 (šev, čtvrtinové uzly, prvky 0,2 mm).

## Literatura
1. F. Z. Li, C. F. Shih, A. Needleman: A comparison of methods for calculating energy release rates. Eng. Fract. Mech. 21 (1985).
2. C. F. Shih, B. Moran, T. Nakamura: Energy release rate along a three-dimensional crack front in a thermally stressed body.
   Int. J. Fracture 30 (1986).
3. J. F. Yau, S. S. Wang, H. T. Corten: A mixed-mode crack analysis of isotropic solids using conservation laws of
   elasticity. J. Appl. Mech. 47 (1980).
4. H. Tada, P. C. Paris, G. R. Irwin: The Stress Analysis of Cracks Handbook, 3. vyd., ASME 2000.
