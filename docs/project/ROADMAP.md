# Roadmap

What is not done yet, and what was decided along the way. Everything here was
measured against the code rather than estimated.

## Completed

## Element completeness

On the README basalt over 1200–3000 K and fO2 = 1e-12, 1e-10, 1e-8, 1e-6,
1e-4, `complete` requires an internally computed parent-oxide activity (C1),
every source-listed neutral E–O gas included or screened below a maximum pressure
ratio of 1e-4 (C2), charged species modeled when their source-screened share
exceeds 1e-4 (C3), and 1-bar gas rows with source-defined parent-liquid rows
covering the domain (C4). A NASA condensed-phase parent retains its source
card's pure-liquid standard state; the caller activity is relative to that
standard. Validation is recorded separately: it is `validated` only when a
scoreable observation exists.

Default TiO2(l), Cr2O3(l), V2O3(l), SiO2(l), Al2O3(l), MgO(l), and CaO(l)
have labelled constant-Cp continuation rows that count as parent coverage
while preserving runtime domain flags.

The C3 ion-share grid includes only nodes where summed neutral partial pressure
is at most 1 bar, the validity ceiling used by the gas layer. Of 95 nodes, 69
meet that bound. `evaluate_gas(..., include_ions=True)` solves charge balance
on the full default neutral set, adds fitted Na+, K+, Ca+ and e−, and includes
every available JANAF-supported anion whose neutral is present. Caller-supplied
trace-parent activities enable Li+, Rb+, Pb+, Cs+, Cu+, Sn+, Cs2O+, Ga+, Ge+,
B+, Zn+, Cd+, Bi+, Mn+, Ba+, Sr+, Zr+, Zr−, Zn−, Ga−, B−, BO−, BO2−, and Cs−. Zn− and
Zr− use JANAF rows; BO−
uses a NASA CEA card because JANAF has no BO−
table. In+ remains in the source ledger but is declined after its fitted
Kion/Saha ratios (1.510e28 at 1500 K and 9.143e16 at 2500 K) fail the NIST
5.78636 eV ionisation-energy check. Flagged, derived NIST ASD La+, Ce+, Pr+,
Nd+, Sm+, Eu+, Gd+, Tb+, Dy+, Ho+, Er+, Tm+, Yb+, Lu+, Y+, U+, Ru+, Rh+, and
Ir+ channels are also opt-in. Their per-element C3 screens are recorded in the
element rows below; Ru/Rh/Ir use caller-supplied elemental metal activities.
The default result remains neutral-only.
Na and K remain `complete-except-ions` because their bounded shares exceed
1e-4 while ions are opt-in; Ca, Li, Rb, Pb, Ga, Ge, Zn, Cd, Bi, Mn, and Zr
remain below the C3 threshold on their recorded activity screens. Ba and Sr
are above the threshold. Mo and W are also
screened using their caller-supplied parent activities. Se's positive ion
source is unavailable, so its C3 screen is declined. B exceeds the threshold when
its cation and available anions are combined; Cs is also above the threshold.
The JANAF B2(g) and Cs2(g) dimers were screened against their sourced oxide
parents, with conservative maximum element shares of 3.836e-06 and 4.866e-23;
the JANAF species index has no Ba2(g) or Sr2(g) table. BaO(l), SrO(l),
B2O3(l), and Cs2O(l) parent rows are sourced, but their activities remain
caller supplied, so C1 remains pending for all four elements.
Positive molecular ions and nonthermal electrons remain outside this
calculation. Mn has a public but range-limited MnO(l) parent. Ni and Co now
have public TSIV liquid parents. P has a published P2O5(l) gas reference, but
its melt activity remains caller-supplied.

| Element | Status | C1 | C2 | C3 | C4 | Validation | Reason |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Sc | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | NASA Glenn Sc(g), ScO(g), ScO2(g), Sc+(g), and Sc2O3(l) cover 1200-3000 K; Sc2O3(l) uses its liquid card from 2762 K with a labelled constant-Cp continuation below; Sc2O3 is selected because it is the sourced liquid parent; a(Sc2O3) is caller-supplied; the joint C3 screen at a(Sc2O3)=1e-3 reached 1.929e-09 at 2300 K and fO2=1e-10 within the <=1-bar neutral-pressure domain, below the 1e-4 threshold. |
| U | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | NASA Glenn U(g), UO(g), UO2(g), UO3(g), and UO2(l) cover 1200-3000 K; the UO2(l) row is a labelled supercooled continuation from its 3123 K liquid card throughout this runtime range; UO2 is selected because it is the sourced liquid parent; a(UO2) is caller-supplied; UO3 formation consumes 1/2 O2 Constructed FLAGGED, DERIVED NIST ASD U+ is opt-in; with caller-supplied a(UO2)=1e-3 oxide activity, the C3 joint ion-share screen reached 4.59e-13 at 2300 K and fO2=1e-10, below the 1e-4 threshold. |
| Th | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Pankratz Bulletin 672 Th(g), ThO(g), ThO2(g), and ThO2(cr) cover source nodes through 2500 K; the ThO2(l) activity standard is a tier-4 liquid_from_solid construction from the sourced crystal using OECD/NEA fusion inputs, with crystal Cp continued above the Pankratz limit; ThO2 is selected as the sole sourced oxide parent; a(ThO2) is caller-supplied. Burcat's Gurvich-based Th+ card is adopted as an opt-in tier-3 ion; its card composition TH 1 E -1 and HF0/HF298 consistency resolve the conflicting header CAS label as singly ionized Th. The NIST ASD Saha audit is outside the 2% gate (ratios 4.496 at 1500 K and 2.558 at 2500 K); C3 remains available with a maximum joint ion fraction 1.653e-15 at 2300 K and fO2=1e-10. |
| Hf | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | JANAF Hf(g), Hf+, and Hf- are available; Pankratz Bulletin 672 supplies the HfO2(cr) elemental formation function through 1800 K. HfO2(l) is a tier-4 liquid_from_solid caller standard built from that crystal, with constant-Cp extension above the source limit; HfO2 is the selected parent because no lower oxide liquid is sourced. The source-scale comparison uses Pankratz Hf(g) over its shared range. The joint C3 screen at a(HfO2)=1e-3 reached 1.140e-06 at 2800 K and fO2=1e-4 within the <=1-bar neutral-pressure domain. NIST ASD Saha and NIST WebBook attachment audits are separate and disclose the JANAF source offsets. No HfO(g) or HfO2(g) function was found in JANAF, NASA Glenn/CEA, Pankratz Bulletins 672/677/696, TSIV, NIST WebBook, OECD/NEA, or Burcat. |
| Hg | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Burcat BU-2587 Hg(g) and BU-2586 Hg(l) provide one-compilation metal-vapour coverage; callers supply a(Hg) relative to liquid Hg. The liquid row is continued above its 629.839 K source limit and flagged. JANAF Hg-004 supplies opt-in Hg+(g); its NIST ASD Saha ratios are 196.284 at 1500 K and 196.161 at 2500 K, a source entropy offset retained without tuning. At a(Hg)=1e-3, the C3 screen reaches 2.020e-17 at 1700 K and fO2=1e-4, below the 1e-4 threshold. |
| Au | gas-partial | no | yes | no | yes | unvalidated | Burcat BU-0056 metal-gas and BU-0054/BU-0055 stable-metal rows provide one-compilation coverage over 1200-3000 K; callers supply a(Au) relative to the stable metal phase, with a crystal-to-liquid fit step at 1337 K. Opt-in Au+ and Au- source rows are included. NIST ASD Saha ratios are 0.527 at 1500 K and 0.681 at 2500 K. At a(Au)=1e-3, the C3 screen reaches 1.449e-03 at 2800 K and fO2=1e-04 within the <=1-bar neutral-pressure domain, above the 1e-4 threshold. |
| Pd | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Burcat BU-3112 metal-gas and BU-3110/BU-3111 stable-metal rows provide one-compilation coverage over 1200-3000 K; callers supply a(Pd) relative to the stable metal phase, with a crystal-to-liquid fit step at 1827 K. Opt-in Pd+ is sourced; no Pd- source was found. NIST ASD Saha ratios are 0.991986 at 1500 K and 0.975696 at 2500 K; the 2.43% deficit at 2500 K is retained as a source offset. At a(Pd)=1e-3, the C3 screen reaches 1.607e-08 at 2800 K and fO2=1e-04 within the <=1-bar neutral-pressure domain, below the 1e-4 threshold. |
| Pt | gas-partial | no | yes | no | yes | unvalidated | Burcat BU-3122/BU-3126 metal-gas and BU-3120/BU-3121 stable-metal rows provide one-compilation coverage over 1200-3000 K; callers supply a(Pt) relative to the stable metal phase, with a crystal-to-liquid fit step at 2042 K. Opt-in Pt+ and Pt- source rows are included. NIST ASD Saha ratios are 1.314 at 1500 K and 1.180 at 2500 K. At a(Pt)=1e-3, the C3 screen reaches 2.435e-04 at 2800 K and fO2=1e-04 within the <=1-bar neutral-pressure domain, above the 1e-4 threshold. |
| Ru | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Pankratz Bulletin 672 printed pp. 332-333 supplies paired Ru(g) and stable-metal phase functions over 1200-3000 K; callers supply a(Ru) relative to the stable metal phase, switching from crystal to liquid at 2607 K. Constructed FLAGGED, DERIVED NIST ASD Ru+ is opt-in; with caller-supplied a(Ru)=1e-3 metal activity, the C3 joint ion-share screen reached 1.5e-07 at 2800 K and fO2=0.0001, below the 1e-4 threshold. |
| Rh | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Pankratz Bulletin 672 printed pp. 330-331 supplies paired Rh(g) and stable-metal functions; Rh(g) uses a flagged held-Cp continuation above its 2000 K source limit. Callers supply a(Rh) relative to Rh(cr)/Rh(l), switching at 2237 K. Constructed FLAGGED, DERIVED NIST ASD Rh+ is opt-in; with caller-supplied a(Rh)=1e-3 metal activity, the C3 joint ion-share screen reached 8.66e-08 at 2800 K and fO2=0.0001, below the 1e-4 threshold. |
| Ir | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Burcat cards BU-2613, BU-2611, and BU-2612 provide paired Ir(g) and stable iridium phase functions on one elemental reference scale. Callers supply a(Ir) relative to Ir(cr)/Ir(l), switching at 2720 K. Constructed FLAGGED, DERIVED NIST ASD Ir+ is opt-in; with caller-supplied a(Ir)=1e-3 metal activity, the C3 joint ion-share screen reached 2.85e-10 at 2800 K and fO2=0.0001, below the 1e-4 threshold. |
| Os | gas-complete-melt-pending | no | yes | not computed: Os ion channels are outside this neutral gas change | yes | unvalidated | Burcat cards OS(g) and OS(cr) provide paired metal-gas and stable-phase functions on one elemental reference scale through 3000 K. Callers supply a(Os) relative to Os(cr); the OS(liq) branch starts at 3300 K, outside this runtime interval. |
| Re | gas-complete-melt-pending | no | yes | not computed: Re ion channels are outside this neutral gas change | yes | unvalidated | Pankratz Bulletin 677 supplies paired Re(g) and stable Re(cr) functions through 2000 K, with flagged held-Cp continuation to 3000 K; Re(cr) is fitted from 298 K to anchor the Smith range. Re2O7(g) is constructed from Smith's measured pressure at 503-633 K and Battles' measured equilibrium at 961-1087 K, with labelled intervals and propagated pressure uncertainty through the held-Cp continuation to 3000 K. Callers supply a(Re) relative to Re(cr). ReO3(g) is declined because only a <3-5% abundance upper bound is available, without a temperature-dependent pressure or equilibrium function. |
| H | gas-complete-melt-pending | no | yes | not computed: ionized channels are outside this neutral gas change | yes | unvalidated | JANAF H-001, H-038, and H-064 gas rows and JANAF H-050 H2(g) reference cover 1200-3000 K; callers supply a(H2)=f(H2)/p° on the 1-bar gas standard state. HCl, HF, HBr, and HI additionally require both H2 and X2. No dissolved-hydrogen budget or ion channel is modeled. |
| C | gas-complete-melt-pending | no | yes | not computed: ionized channels are outside this neutral gas change | yes | unvalidated | JANAF C-093 and C-095 gas rows use the JANAF C-002 graphite reference over 1200-3000 K; callers supply a(C) relative to graphite. No dissolved-carbon budget or activity model is provided. |
| N | gas-complete-melt-pending | no | yes | not computed: ionized channels are outside this neutral gas change | yes | unvalidated | JANAF N-002, N-005, and N-007 gas rows and JANAF N-023 N2(g) reference cover 1200-3000 K; callers supply a(N2)=f(N2)/p° on the 1-bar gas standard state. No dissolved-nitrogen budget or ion channel is modeled. |
| Y | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Pankratz Bulletin 672 printed p. 474 supplies Y(g), and printed p. 475 supplies the Y2O3(cr) elemental formation table; Pedley and Marshall (1983) supplies the selected YO(g) assessment and thermal functions. Y2O3(l) is the required tier-4 liquid_from_solid construction from the Pankratz crystal, using the measured 2712 +/- 12 K melting point. Kapush et al.'s 119 +/- 10 kJ/mol cubic-crystal-to-liquid step is used directly; the distinct 0.310 kcal/mol alpha-beta transition at 1330 K remains in the crystal function and is not subtracted from the melting-region step. Values above the Pankratz crystal range are flagged; activities are caller-supplied Constructed FLAGGED, DERIVED NIST ASD Y+ is opt-in; with caller-supplied a(Y2O3)=1e-3 oxide activity, the C3 joint ion-share screen reached 3.58e-09 at 2800 K and fO2=0.0001, below the 1e-4 threshold. |
| La | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Konings Part 1 Table 42 and Part 2 Tables 88–89 provide La(g), LaO(g), and the La2O3(l) phase chain through 3000 K. The table's constant-Cp liquid branch is supercooled below 2577 K, and La2O3 is the selected parent because it is the sourced liquid oxide; a(La2O3) is caller-supplied Constructed FLAGGED, DERIVED NIST ASD La+ is opt-in; with caller-supplied a(La2O3)=1e-3 oxide activity, the C3 joint ion-share screen reached 2.09e-09 at 2800 K and fO2=0.0001, below the 1e-4 threshold. |
| Ce | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Konings Part 1 Table 42 and Part 2 Tables 88–89 provide Ce(g), CeO(g), CeO2(g) and the Ce2O3 liquid parent through 3000 K. The Ce2O3 and CeO2 liquid branches are supercooled below 2512 K and 3083 K. CeO2(l) additionally supplies the same-state parent for CeO2(g) below its 3083 K fusion marker. Activities are caller-supplied Constructed FLAGGED, DERIVED NIST ASD Ce+ is opt-in; with caller-supplied a(Ce2O3)=1e-3 oxide activity, the C3 joint ion-share screen reached 1.44e-09 at 2800 K and fO2=0.0001, below the 1e-4 threshold. |
| Pr | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Konings Part 1 Table 42 and Part 2 Tables 88–89 provide Pr(g), PrO(g) and the Pr2O3 liquid parent through 3000 K. The Pr2O3 liquid branch is supercooled below 2583 K. PrO2 and PrO1.833 are crystal-only and decompose; neither supplies a liquid parent. Activities are caller-supplied Constructed FLAGGED, DERIVED NIST ASD Pr+ is opt-in; with caller-supplied a(Pr2O3)=1e-3 oxide activity, the C3 joint ion-share screen reached 1.39e-08 at 2800 K and fO2=0.0001, below the 1e-4 threshold. |
| Nd | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Konings Part 1 Table 42 and Part 2 Tables 88–89 provide Nd(g), NdO(g) and the Nd2O3 liquid parent through 3000 K. The Nd2O3 liquid branch is supercooled below 2577 K. Activities are caller-supplied Constructed FLAGGED, DERIVED NIST ASD Nd+ is opt-in; with caller-supplied a(Nd2O3)=1e-3 oxide activity, the C3 joint ion-share screen reached 6.96e-08 at 2300 K and fO2=1e-10, below the 1e-4 threshold. |
| Sm | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Konings Part 1 Table 42 and Part 2 Tables 88–89 provide Sm(g), SmO(g) and the Sm2O3 liquid parent through 3000 K. The Sm2O3 liquid branch is supercooled below 2613 K. The complete B-form 298.15 K anchor is used because the C-form entropy is not tabulated. Activities are caller-supplied Constructed FLAGGED, DERIVED NIST ASD Sm+ is opt-in; with caller-supplied a(Sm2O3)=1e-3 oxide activity, the C3 joint ion-share screen reached 1.33e-05 at 2300 K and fO2=1e-10, below the 1e-4 threshold. |
| Eu | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Konings Part 1 Table 42 and Part 2 Tables 88–89 provide Eu(g), EuO(g) and the Eu2O3 liquid parent through 3000 K. The Eu2O3 liquid branch is supercooled below 2622 K. EuO(cr) and Eu3O4(cr) are crystal-only; the Eu2O3 parent convention does not represent Eu2+ melt speciation. Activities are caller-supplied Constructed FLAGGED, DERIVED NIST ASD Eu+ is opt-in; with caller-supplied a(Eu2O3)=1e-3 oxide activity, the C3 joint ion-share screen reached 9.54e-05 at 2800 K and fO2=0.0001, below the 1e-4 threshold. |
| Gd | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Konings Part 1 Table 42 and Part 2 Tables 88–89 provide Gd(g), GdO(g) and the Gd2O3 liquid parent through 3000 K. The Gd2O3 liquid branch is supercooled below 2693 K. The C-form Cp range is cut at the 1473 K C→B transition; the B form has no separate 298.15 K anchor. Activities are caller-supplied Constructed FLAGGED, DERIVED NIST ASD Gd+ is opt-in; with caller-supplied a(Gd2O3)=1e-3 oxide activity, the C3 joint ion-share screen reached 2.55e-09 at 2800 K and fO2=0.0001, below the 1e-4 threshold. |
| Tb | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Konings Part 1 Table 42 and Part 2 Tables 88–89 provide Tb(g), TbO(g) and the Tb2O3 liquid parent through 3000 K. The Tb2O3 liquid branch is supercooled below 2682 K. The C→B→H liquid chain has no A phase; TbO2(cr) decomposes and is not offered as a parent. Activities are caller-supplied Constructed FLAGGED, DERIVED NIST ASD Tb+ is opt-in; with caller-supplied a(Tb2O3)=1e-3 oxide activity, the C3 joint ion-share screen reached 4.87e-09 at 2800 K and fO2=0.0001, below the 1e-4 threshold. |
| Dy | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Konings Part 1 Table 42 and Part 2 Tables 88–89 provide Dy(g), DyO(g) and the Dy2O3 liquid parent through 3000 K. The Dy2O3 liquid branch is supercooled below 2680 K. The C→B→H liquid chain has no A phase; DyO(g) retains its ±20 kJ/mol formation uncertainty. Activities are caller-supplied Constructed FLAGGED, DERIVED NIST ASD Dy+ is opt-in; with caller-supplied a(Dy2O3)=1e-3 oxide activity, the C3 joint ion-share screen reached 1.12e-06 at 2300 K and fO2=1e-10, below the 1e-4 threshold. |
| Ho | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Konings Part 1 Table 42 and Part 2 Tables 88–89 provide Ho(g), HoO(g) and the Ho2O3 liquid parent through 3000 K. The Ho2O3 liquid branch is supercooled below 2686 K. The C→B→H liquid chain has no A phase. Activities are caller-supplied Constructed FLAGGED, DERIVED NIST ASD Ho+ is opt-in; with caller-supplied a(Ho2O3)=1e-3 oxide activity, the C3 joint ion-share screen reached 1.03e-06 at 2800 K and fO2=0.0001, below the 1e-4 threshold. |
| Er | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Konings Part 1 Table 42 and Part 2 Tables 88–89 provide Er(g), ErO(g) and the Er2O3 liquid parent through 3000 K. The Er2O3 liquid branch is supercooled below 2690 K. The C→H liquid chain has no B phase. Activities are caller-supplied Constructed FLAGGED, DERIVED NIST ASD Er+ is opt-in; with caller-supplied a(Er2O3)=1e-3 oxide activity, the C3 joint ion-share screen reached 2.41e-07 at 2300 K and fO2=1e-10, below the 1e-4 threshold. |
| Tm | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Konings Part 1 Table 42 and Part 2 Tables 88–89 provide Tm(g), TmO(g) and the Tm2O3 liquid parent through 3000 K. The Tm2O3 liquid branch is supercooled below 2682 K. The C→H liquid chain has no B phase; 1680 K is a solid transition, not fusion. Activities are caller-supplied Constructed FLAGGED, DERIVED NIST ASD Tm+ is opt-in; with caller-supplied a(Tm2O3)=1e-3 oxide activity, the C3 joint ion-share screen reached 6.9e-06 at 2800 K and fO2=0.0001, below the 1e-4 threshold. |
| Yb | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Konings Part 1 Table 42 and Part 2 Tables 88–89 provide Yb(g), YbO(g) and the Yb2O3 liquid parent through 3000 K. The Yb2O3 liquid branch is supercooled below 2707 K. The C→H liquid chain has no B phase; 1365 K is a solid transition, not fusion. Reduced melts may contain Yb2+; this channel uses caller-supplied Yb2O3 activity without a speciation model. Activities are caller-supplied Constructed FLAGGED, DERIVED NIST ASD Yb+ is opt-in; with caller-supplied a(Yb2O3)=1e-3 oxide activity, the C3 joint ion-share screen reached 2.25e-05 at 2800 K and fO2=0.0001, below the 1e-4 threshold. |
| Lu | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Konings Part 1 Table 42 and Part 2 Tables 88–89 provide Lu(g), LuO(g) and the Lu2O3 liquid parent through 3000 K. The Lu2O3 liquid branch is supercooled below 2762 K. The selected source chain is crystal→liquid with no high polymorph. Activities are caller-supplied Constructed FLAGGED, DERIVED NIST ASD Lu+ is opt-in; with caller-supplied a(Lu2O3)=1e-3 oxide activity, the C3 joint ion-share screen reached 5.44e-08 at 2300 K and fO2=1e-10, below the 1e-4 threshold. |
| Zn | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Zn(g), ZnO(g), ZnO(l), and opt-in Zn ions cover 1200-3000 K; ZnO(l) is a flagged tier-4 construction from TSIV Table 1603; a(ZnO) is caller-supplied; the joint C3 screen used a(ZnO)=1e-3 and reached 1.477e-07 at 2600 K and fO2=1e-4 within the <=1-bar neutral-pressure domain. |
| Cd | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Cd(g), estimated CdO(g), CdO(l), and opt-in Cd+ cover 1200-3000 K; CdO(l) is a flagged tier-4 construction from Pankratz Bulletin 672 Table 102; a(CdO) is caller-supplied; the joint C3 screen used a(CdO)=1e-3 and reached 2.015e-13 at 2000 K and fO2=1e-4 within the <=1-bar neutral-pressure domain. |
| Bi | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Bi(g), Bi2(g), BiO(g), Bi2O3(l), and opt-in Bi+ cover 1200-3000 K; the measured Bi2O3(l) branch is selected as the Bi(III) parent; a(Bi2O3) is caller-supplied; the joint C3 screen used a(Bi2O3)=1e-3 and reached 4.195e-11 at 1800 K and fO2=1e-4 within the <=1-bar neutral-pressure domain. |
| Se | gas-partial | no | yes | declined | yes | unvalidated | Se(g), Se2(g), SeO(g), SeO2(g), and the tier-4 SeO2(l) liquid-from-solid parent cover 1200-3000 K; its Pankratz crystal Cp function is extended above 602 K and the construction is flagged in provenance; a(SeO2) is caller-supplied. Se+ remains declined after a second check: NIST WebBook provides gas-phase ionization and appearance data only, and no evaluated thermal function was located in JANAF, NASA Glenn/CEA, Pankratz 672/677/696, TSIV/IVTAN, OECD/NEA, or Burcat. The oxide-parent convention does not model selenide dissolution in reduced melts. |
| As | gas-partial | no | yes | declined | yes | unvalidated | As(g), As2(g), As4(g), As4O6(g), and a tier-4 As2O3(l) parent cover 1200-3000 K; As(g), As2(g), and As4(g) continue by constant Cp above 1200 K and As4O6(g) above 1000 K. As2O3(l) uses the Pankratz Table 53 crystal function with the flagged liquid-from-solid estimates because no standard liquid function was located; a(As2O3) is caller-supplied. AsO(g) is declined because the NBS tables provide only a 298.15 K anchor and no evaluated temperature-dependent function was located in JANAF, NASA Glenn/CEA, Pankratz 672/677/696, TSIV/IVTAN, NIST WebBook, OECD/NEA, or Burcat. As+ remains declined because no evaluated function was located in those same routes. |
| Sb | gas-partial | no | yes | declined | yes | unvalidated | Sb(g), Sb2(g), Sb4(g), SbO(g), Sb4O6(g), and a tier-4 Sb2O3(l) liquid-from-solid parent cover 1200-3000 K; SbO(g) uses Kelley Bulletin 584 Table 30 heat/entropy increments and the NBS Table 21 formation-enthalpy anchor, with S298 inferred from Sohn et al. Table V bridged through NUREG Table 12 Sb vaporization; the conflicting NUREG SbO Gibbs route is recorded as a source-disagreement band. SbO uses a labelled constant-Cp continuation above 2000 K; Sb4O6(g) continues above its 1000 K source limit and the other gas rows above 2000 K. Bulletin 672 reports a 928 K Sb2O3 melting marker but insufficient fusion-enthalpy data and no liquid function; a(Sb2O3) is caller-supplied. Sb+ remains declined because no evaluated function was located in JANAF, NASA Glenn/CEA, Pankratz 672/677/696, TSIV/IVTAN, NIST WebBook, OECD/NEA, or Burcat. |
| Ag | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Ag(g) and a tier-4 hypothetical Ag2O(l) caller-activity standard cover 1200-3000 K; NASA Glenn supplies opt-in Ag+(g) and Ag-(g). Ag2O decomposes near 500 K and has no measured liquid function; the Ag2O-parent convention does not represent reduced melts where silver dissolves largely as metal. |
| Mo | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | MoO3(l), JANAF Mo monomers and ions, and NASA Glenn Mo oxide clusters cover 1200-3000 K; MoO3(l) uses its JANAF liquid branch through 2000 K and a labelled constant-Cp continuation above it; a(MoO3) is caller-supplied; the C3 screen at a(MoO3)=1e-3 reached 1.192e-09 at 2600 K and fO2=1e-6 within the <=1-bar neutral-pressure domain. |
| W | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | WO3(l), JANAF W monomers, oxide clusters and ions, and NASA Glenn (WO3)5(g) cover 1200-3000 K; O-066 prints the liquid values below its 1745 K marker as supercooled source data; a(WO3) is caller-supplied; the C3 screen at a(WO3)=1e-3 reached 6.594e-13 at 2300 K and fO2=1e-10 within the <=1-bar neutral-pressure domain. |
| Ba | gas-partial | no | yes | no | yes | unvalidated | Ba(g), its JANAF oxide gas channels, and the printed BaO(l) liquid branch cover 1200-3000 K; BaO is the selected parent because JANAF prints its liquid function; caller supplies a(BaO); the C3 screen at a(BaO)=1e-3 reached 1.752e-04 at 2300 K and fO2=1e-10 within the <=1-bar neutral-pressure domain; above the 1e-4 C3 threshold. |
| Sr | gas-partial | no | yes | no | yes | unvalidated | Sr(g), its JANAF oxide gas channels, and the printed SrO(l) liquid branch cover 1200-3000 K; SrO is the selected parent because JANAF prints its liquid function; caller supplies a(SrO); the C3 screen at a(SrO)=1e-3 reached 3.100e-04 at 2800 K and fO2=1e-04 within the <=1-bar neutral-pressure domain; above the 1e-4 C3 threshold. |
| Zr | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Zr(g), its JANAF oxide gas channels, and the printed ZrO2(l) liquid branch cover 1200-3000 K; ZrO2 is the selected parent because JANAF prints its liquid function; caller supplies a(ZrO2); the C3 screen at a(ZrO2)=1e-3 reached 1.188e-11 at 2300 K and fO2=1e-10 within the <=1-bar neutral-pressure domain; below the 1e-4 C3 threshold. ZrO(g) JANAF is retained despite its documented NASA G_app difference. |
| Ta | gas-complete-melt-pending | no | yes | not computed: ionized tantalum channels are outside this neutral gas change | yes | unvalidated | JANAF Ta-005, O-017, O-041, and O-078 provide Ta(g), TaO(g), TaO2(g), and the Ta2O5(l) parent on the same elemental reference states over 1200-3000 K. Ta2O5 is the selected oxide parent and a(Ta2O5) is caller-supplied; fO2 is also an input. No ion channel or melt activity model is included. |
| Be | gas-complete-melt-pending | no | yes | not computed: ionized beryllium channels are outside this neutral gas change | yes | unvalidated | NASA Glenn cards NG-0185, NG-0200, NG-0205, NG-0208, NG-0210, NG-0211, and NG-0212 provide Be(g), BeO(g), Be2(g), Be2O(g), (BeO)2(g), (BeO)3(g), and (BeO)4(g); NG-1352 provides BeO(l). The liquid card's 2851 K source limit is extended downward by the labelled constant-Cp continuation. BeO is the selected oxide parent and a(BeO) is caller-supplied; fO2 is also an input. No ion channel or melt activity model is included. |
| Tl | gas-complete-melt-pending | no | yes | not computed: ionized thallium channels are outside this neutral gas change | yes | unvalidated | Pankratz Bulletin 672 printed pp. 439-441 provide Tl(g), Tl2O(g), and the Tl2O(l) parent on elemental 298.15 K formation enthalpy anchors. The parent table prints its liquid branch from its 852 K melting point through 1000 K; its labelled constant-Cp continuation supplies the 1200-3000 K runtime range. Tl2O is the selected parent and a(Tl2O) is caller-supplied; fO2 is also an input. No ion channel or melt activity model is included. |
| Mn | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Mn(g), MnO(g), MnO(l), and opt-in Mn+ are available; MnO(l) is a tier-4 liquid_from_solid construction fitted over 1200-3000 K and supercooled below measured Tm 2120 ± 20 K; a(MnO) is caller-supplied; the joint C3 screen used a(MnO)=1e-3 and reached 1.621e-07 at 2800 K and fO2=1e-4, within the fitted interval and the <=1-bar neutral-pressure domain. |
| O | input (fO2 pinned) | n/a | yes | n/a | n/a | unvalidated | O is input (fO2 pinned), so C1, C3 and C4 do not apply. |
| P | gas-complete-melt-pending | no | yes | not computed: ionized phosphorus channels are outside this neutral gas-only change | yes | unvalidated | Jung and Hudon (2012) supply the assessed P2O5(l) reaction function, fitted here to JANAF's 1-bar P2(g)/O2(g) references over 1200-3000 K. JANAF P, P2, P4, PO, PO2, P4O6, P4O10, and PS(g) channels are available; PS also uses caller-supplied a(S2). The default solver does not compute phosphorus melt activity; the opt-in dilute-solute P2O5 extension does. C1 stays no because that extension is opt-in and unvalidated. sp_extension P2O5 melt activity uses half-P4O10(cr), a different reference from this liquid standard. |
| S | gas-complete-melt-pending | no | yes | not computed: ionized sulfur channels are outside this neutral gas-only change | yes | unvalidated | JANAF sulfur gas rows and the S2(g) parent cover 500-3000 K; callers supply a(S2)=f(S2)/p° on the 1-bar gas reference. OpenIMCC provides no pyrolysis-temperature sulfur melt activity model. |
| Br | gas-complete-melt-pending | no | yes | not computed: ionized bromine channels are outside this neutral gas-only change | yes | unvalidated | JANAF Br2(g), Br(g), Na/K/Li and alkaline-earth bromides; NASA Glenn Rb/Cs bromides cover 1200-3000 K; callers supply a(Br2)=f(Br2)/p° on the 1-bar gas reference. No ion channel or halogen dissolution model is included. |
| I | gas-complete-melt-pending | no | yes | not computed: ionized iodine channels are outside this neutral gas-only change | yes | unvalidated | JANAF I2(g), I(g), KI, LiI, and alkaline-earth iodides; NASA Glenn NaI and Rb/Cs iodides cover 1200-3000 K; callers supply a(I2)=f(I2)/p° on the 1-bar gas reference. No ion channel or halogen dissolution model is included. |
| Cl | gas-complete-melt-pending | no | yes | not computed: ionized chlorine channels are outside this neutral gas-only change | yes | unvalidated | JANAF Cl2(g), Cl(g), Na/K/Li/Cs and alkaline-earth chlorides; NASA Glenn Rb chlorides cover 1200-3000 K; callers supply a(Cl2)=f(Cl2)/p° on the 1-bar gas reference. No ion channel or halogen dissolution model is included. |
| F | gas-complete-melt-pending | no | yes | not computed: ionized fluorine channels are outside this neutral gas-only change | yes | unvalidated | JANAF F2(g), F(g), Na/K/Li/Cs and alkaline-earth fluorides; NASA Glenn Rb fluorides cover 1200-3000 K; callers supply a(F2)=f(F2)/p° on the 1-bar gas reference. No ion channel or halogen dissolution model is included. |
| Si | complete | yes | yes | yes | yes | validated | The JANAF SiO2(l) parent covers 1200-3000 K with a labelled continuation below 1800 K; Si2(g) and Si3(g) now cover the 1200-1500 K interval; joint C3 closure-screen maximum 5.751e-14 at 2800 K and fO2=1e-4 within the <=1-bar neutral-pressure domain; unmodeled positive molecular ions and thermal electrons from walls or other sources remain outside the estimate. |
| Mg | complete | yes | yes | yes | yes | unvalidated | The JANAF MgO(l) row and Mg gas rows cover 1200-3000 K, including a labelled parent continuation below 2200 K; joint C3 closure-screen maximum 1.154e-07 at 2800 K and fO2=1e-4 within the <=1-bar neutral-pressure domain; unmodeled positive molecular ions and thermal electrons from walls or other sources remain outside the estimate. |
| Fe | complete | yes | yes | yes | yes | unvalidated | FeO and neutral gas rows cover the domain; joint C3 closure-screen maximum 3.453e-08 at 2800 K and fO2=1e-4 within the <=1-bar neutral-pressure domain; unmodeled positive molecular ions and thermal electrons from walls or other sources remain outside the estimate. |
| Ca | complete | yes | yes | yes | yes | unvalidated | The JANAF CaO(l) row and Ca gas rows cover 1200-3000 K, including a labelled parent continuation below 2200 K; fitted Ca+ channel maximum p(Ca+)/neutral Ca gas 6.519e-05 at 2800 K and fO2=1e-4 within the <=1-bar neutral-pressure domain, below the 1e-4 C3 threshold. |
| Al | gas-partial | yes | yes | yes | no | unvalidated | The JANAF Al2O3(l) parent covers 1200-3000 K with a labelled continuation below 2500 K; Al2(g) now covers the 1200-1500 K interval; AlSiO(g) has source-based coverage through 2200 K and is flagged when extrapolated; joint C3 closure-screen maximum 4.273e-06 at 2800 K and fO2=1e-4 within the <=1-bar neutral-pressure domain; unmodeled positive molecular ions and thermal electrons from walls or other sources remain outside the estimate. |
| Ti | complete | yes | yes | yes | yes | unvalidated | A labelled constant-Cp TiO2(l) continuation covers 1200-1500 K below the glass branch; Ti(g), TiO(g), and TiO2(g) now cover the lower gas interval; joint C3 closure-screen maximum 1.159e-09 at 2300 K and fO2=1e-10 within the <=1-bar neutral-pressure domain; unmodeled positive molecular ions and thermal electrons from walls or other sources remain outside the estimate. |
| Na | complete-except-ions | yes | yes | no | yes | unvalidated | Na2O(g) intervals cover 500-3000 K and JANAF Na-013 Na2O(l) intervals cover 1200-3000 K, including its supercooled-liquid branch; fitted Na+ channel maximum p(Na+)/neutral Na gas 9.568e-04 at 2800 K and fO2=1e-4 remains above 1e-4; ions are opt-in and omitted from default results. |
| K | complete-except-ions | yes | yes | no | yes | validated | K2O(g) intervals cover 500-3000 K and K2O(l) covers the C4 domain; fitted K+ channel maximum p(K+)/neutral K gas 4.789e-02 at 1200 K and fO2=1e-4 remains above 1e-4; ions are opt-in and omitted from default results. |
| Cr | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Cr(g) and its neutral oxide channels cover 1200-3000 K, and a labelled constant-Cp Cr2O3(l) continuation covers the parent interval; Cr2O3 activity is caller-supplied, so melt closure remains pending; joint C3 closure-screen maximum 1.099e-06 at 2800 K and fO2=1e-4 within the <=1-bar neutral-pressure domain; unmodeled positive molecular ions and thermal electrons from walls or other sources remain outside the estimate. |
| V | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | A labelled constant-Cp V2O3(l) continuation covers 1200-1700 K; V(g), VO(g), and VO2(g) now cover the lower gas interval; activity is caller-supplied; joint C3 closure-screen maximum 8.075e-09 at 2300 K and fO2=1e-10 within the <=1-bar neutral-pressure domain; unmodeled positive molecular ions and thermal electrons from walls or other sources remain outside the estimate. |
| Nb | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Nb-013 is liquid from 1000 K and its condensate intervals cover 1200-3000 K; Nb(g), NbO(g), and NbO2(g) now cover the lower gas interval; activity is caller-supplied; joint C3 closure-screen maximum 5.472e-13 at 2300 K and fO2=1e-10 within the <=1-bar neutral-pressure domain; unmodeled positive molecular ions and thermal electrons from walls or other sources remain outside the estimate. |
| Li | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Li2O(l) and neutral Li gas rows cover 1200-3000 K using the printed JANAF liquid-branch cells; a(Li2O) is caller-supplied; the joint C3 screen used a(Li2O)=1e-3 and reached 4.335e-08 at 2000 K and fO2=1e-4 within the <=1-bar neutral-pressure domain; unmodeled positive molecular ions and thermal electrons from walls or other sources remain outside the estimate. |
| Rb | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Rb2O(l) and neutral Rb gas rows cover 1200-3000 K; a(Rb2O) is caller-supplied; the joint C3 screen used a(Rb2O)=1e-3 and reached 5.472e-05 at 2000 K and fO2=1e-4 within the <=1-bar neutral-pressure domain; unmodeled positive molecular ions and thermal electrons from walls or other sources remain outside the estimate. |
| Pb | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | PbO(l) and neutral Pb gas rows cover 1200-3000 K; a(PbO) is caller-supplied; PbO(l) is the Pb(II) parent because no evaluated PbO2(l) parent row was found; the joint C3 screen used a(PbO)=1e-3 and reached 1.301e-12 at 2000 K and fO2=1e-4 within the <=1-bar neutral-pressure domain; unmodeled positive molecular ions and thermal electrons from walls or other sources remain outside the estimate. |
| Ga | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Ga2O3(l) uses its NASA liquid card from 2080 K with a labelled constant-Cp continuation to 1200 K; GaO(g) and Ga2O(g) are included; a(Ga2O3) is caller-supplied; the joint C3 screen used a(Ga2O3)=1e-3 and reached 5.443e-07 at 2600 K and fO2=1e-4 within the <=1-bar neutral-pressure domain. |
| Ge | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | GeO2(l) uses its NASA liquid card from 1388 K with a labelled constant-Cp continuation to 1200 K; GeO(g) and GeO2(g) are included; a(GeO2) is caller-supplied; the joint C3 screen used a(GeO2)=1e-3 and reached 3.495e-14 at 2300 K and fO2=1e-4 within the <=1-bar neutral-pressure domain. |
| B | gas-partial | no | yes | no | yes | unvalidated | JANAF B2O3(l) is fitted from its printed liquid branch after the 723 K marker; BO(g), BO2(g), B2O(g), B2O2(g), and B2O3(g) are included; B2(g) from JANAF B-083 has a conservative screened share of 3.836e-06; a(B2O3) is caller-supplied, so C1 remains pending; B+, B-, BO-, and BO2- are included on the opt-in ion path; their joint screen reaches 1.247e-02 at 2800 K and fO2=1e-4, above the 1e-4 C3 threshold. |
| Cs | gas-partial | no | yes | no | yes | unvalidated | Cs2O(l) and neutral Cs gas rows cover 1200-3000 K; Cs2(g) from JANAF Cs-018 has a conservative screened share of 4.866e-23; a(Cs2O) is caller-supplied, so C1 remains pending; Cs+, Cs2O+, and Cs- are included on the opt-in ion path; their joint screen reaches 1.389e-04 at 2000 K and fO2=1e-4 within the <=1-bar neutral-pressure domain, above the 1e-4 limit. |
| Cu | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Cu2O(l) is the Cu(I) parent because JANAF provides its liquid row; neutral Cu gas rows and the parent cover 1200-3000 K; a(Cu2O) is caller-supplied; Cu- is available on the opt-in ion path; its corrected attachment-Saha ratios against NIST EA 1.23578 eV are 0.941424 at 1500 K and 0.958988 at 2500 K; Cu+ is declined because JANAF Cu-006 gives fitted/Saha ratios 1666.15 and 1656.61. |
| Sn | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | SnO(l) is selected over the later-starting SnO2(l) card as the tin parent; neutral Sn gas rows and the parent cover 1200-3000 K; a(SnO) is caller-supplied; the C3 screen at a(SnO)=1e-3 reached 3.515e-08 at 2800 K and fO2=1e-4 within the <=1-bar neutral-pressure domain. |
| Te | gas-partial | no | yes | declined | yes | unvalidated | Te(g), Te2(g), TeO(g), TeO2(g), and TeO2(l) cover 1200-3000 K. TeO(g) uses NUREG/CR-4308 Table 30 Gibbs nodes with the primary 2005 measured formation enthalpy as its 298 K anchor; provenance records the +55.657 kJ/mol anchor adjustment and source citation gap. TeO2(l) has a measured Bulletin 672 branch through 1500 K and a labelled constant-Cp continuation to 3000 K; a(TeO2) is caller-supplied. Te+ remains declined because the Burcat/Gurvich candidate's NIST Saha ratios are 1.228 at 1200 K and 1.107 at 3000 K, outside the 2% screen. The oxide-parent convention does not model telluride dissolution in reduced melts. |
| In | gas-partial | no | yes | declined | yes | unvalidated | In2O3(l) uses its NASA liquid card from 2186 K with a labelled constant-Cp continuation to 1200 K; In(g), InO(g), and In2O(g) are included; a(In2O3) is caller-supplied. In+ is declined because its NASA card gives Kion/Saha ratios of 1.510e28 at 1500 K and 9.143e16 at 2500 K against NIST's 5.78636 eV ionisation energy. |
| Ni | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Ni(g), NiO(g), NiO(l), and opt-in Ni+/Ni− cover 1200-3000 K; NiO(g) uses the tier-2 NASA Glenn NG-0926 card selected over tier-3 Bulletin 672, with their measured G_app difference carried as a band; NiO(l) uses the estimated tier-3 liquid branch from TSIV Volume IV Table 2026, with a labelled continuation below its 2228 K source limit; a(NiO) is caller-supplied; the joint C3 screen used a(NiO)=1e-3 and reached 1.603e-05 at 2800 K and fO2=1e-4 within the <=1-bar neutral-pressure domain, below the 1e-4 C3 threshold. |
| Co | gas-complete-melt-pending | no | yes | yes | yes | unvalidated | Co(g), CoO(g), CoO(l), and opt-in Co+/Co− cover 1200-3000 K; CoO(g) uses TSIV Volume IV Table 1335 (accuracy class 4-F); CoO(l) uses the estimated tier-3 liquid branch from TSIV Volume IV Table 1334, with a labelled continuation below its 2090 K source limit; a(CoO) is caller-supplied; the joint C3 screen used a(CoO)=1e-3 and reached 3.027e-06 at 2800 K and fO2=1e-4 within the <=1-bar neutral-pressure domain, below the 1e-4 C3 threshold. |

The C3 maximum share is the fitted or estimated pressure in the modeled
charge states divided by total neutral gas pressure carrying that element,
evaluated only at nodes with summed neutral pressure <=1 bar. For B the
numerator includes B+, B−, BO− and BO2−. For the newly modeled elements, the
prior positive-only estimate and bounded fitted closure screen give:

| Element | Prior max share (T, fO2) | Fitted max share (T, fO2) |
| --- | --- | --- |
| Na | 1.169e-3 (3000 K, 1e-4) | 9.568e-4 (2800 K, 1e-4) |
| K | 3.979e-2 (1300 K, 1e-4) | 4.325e-2 (1200 K, 1e-4) |
| Ca | 1.052e-4 (3000 K, 1e-4) | 6.519e-5 (2800 K, 1e-4) |
| Li | — | 4.335e-8 (2000 K, 1e-4) |
| Rb | — | 5.472e-5 (2000 K, 1e-4) |
| Pb | — | 1.301e-12 (2000 K, 1e-4) |
| Ga | — | 5.443e-7 (2600 K, 1e-4) |
| Ge | — | 3.495e-14 (2300 K, 1e-4) |
| B | — | 1.247e-2 (2800 K, 1e-4) |
| Ba | — | 1.752e-4 (2300 K, 1e-10) |
| Sr | — | 3.100e-4 (2800 K, 1e-4) |
| Cs | — | 1.389e-4 (2000 K, 1e-4) |
| Zn | — | 1.484e-7 (2600 K, 1e-4) |
| Cd | — | 1.994e-13 (2000 K, 1e-4) |
| Bi | — | 4.129e-11 (1800 K, 1e-4) |
| Cu | — | 2.331e-5 (2800 K, 1e-4) |
| Sn | — | 3.515e-8 (2800 K, 1e-4) |
| Mn | — | 1.621e-7 (2800 K, 1e-4; within the 1200-3000 K fitted interval) |

The P/S channels are optional and stay out of default gas results unless their
caller-supplied parent activity is present. Sulfur uses the JANAF `S2(g)` gas
standard. Phosphorus uses the assessed `P2O5(l)` gas reference from Jung and
Hudon (2012); callers provide `a(P2O5)`, and `PS` additionally uses `a(S2)`.
The `sp_extension` melt pack's `P2O5` activity is on the half-`P4O10(cr)` basis
and must be converted to the pure-liquid standard before it can be passed to
the gas model.

The Hg, Au, and Pd metal-vapour channels are optional and use caller activities
relative to the stable condensed metal. Au and Pd switch from crystal to liquid
at 1337 K and 1827 K respectively; the fit step is retained. Hg uses its liquid
row above the 629.839 K source limit as a flagged continuation. Because the
metal gases contain no oxygen, supplying these keys adds pressure-map entries
without moving the melt-derived oxygen-balance root.

The default uses the JANAF major-oxide fits. The opt-in `sf04-published` pack
preserves the previous LAM1987 parent rows for comparison reproduction. The
former research pack is retired because it duplicated the new default. Sulfur
has C4=yes via its S2(g) parent. The 1200–3000 K default C4 criterion requires continuous
one-bar gas-table and parent-liquid coverage for oxide-parent channels. Na2O(g)
and K2O(g) cover the gas domain with NASA Glenn interval 2. The Na2O(l) row is
a JANAF Na-013 fit, replacing the corrected LH84 row. Its low runtime interval
covers 1200–1500 K from five complete 1000–1400 K supercooled-liquid nodes; its
high interval covers 1500–3000 K from complete 1600–3000 K nodes. The 1405.2 K
ALPHA ↔ LIQUID marker and parse-ambiguous 1500 K row are omitted from fitting.
Na therefore has C4=yes at 1200 K. The melt kernel computes the Na2O activity
from its unchanged published melt pack and does not read the gas-side
condensate row.
NbO2(l), TiO2(l), Cr2O3(l), V2O3(l), SiO2(l), Al2O3(l), MgO(l), and CaO(l)
have generated low-temperature continuation intervals. The major-oxide
continuations extend default parent coverage. The Si2/Si3 and Al2 rows also
cover the 1200–1500 K interval, closing the Si and Al gas C4 gaps there.

### Low-temperature gas interval (done)

The 22 JANAF-fit battery gas species and Na₂O(g)/K₂O(g) have interval 2 from
500–1500 K. The NASA rows use piecewise 300–1000 K and 1000–6000 K cards, with
H and S continuity checked at 1000 K. Existing 1500–3000 K interval 1 rows
remain byte-identical to base `52db3a9`; the runtime selects interval 1 at the
shared 1500 K node. The low-temperature KEMS impact calculation at 1300 K and
1400 K is domain-refused because the packaged K₂O–SiO₂ melt reactions begin at
1700 K.

The default SiO2(l) fit starts at 1800 K; below it, the labelled 1200–1800 K
constant-Cp liquid continuation is selected and reported in gas result flags.
JANAF O-038 has no source liquid branch below 1800 K; its lower source rows are
not used as liquid data. SiO2(cr) remains in the default and `sf04-published`
tables because the public `species_thermo(..., phase="cr")` query reads that
row. No gas reaction consumes it: the SF04 silica parent is SiO2(l), matching
the liquid melt-activity standard state.

### Major-oxide parent basis (done)

The default D066 v4 pack has 38 complex rows. `KCaAlSi2O7` is packaged but
inactive because it is outside the liquid domain, leaving 37 active complexes
plus the eight parent oxides: 45 active melt species (46 listed including the
inactive row).

The gas reaction table stores stoichiometry only; `evaluate_gas` calculates
each reaction Gibbs energy and pressure from the active gas and parent rows.
Oxygen balance is computed from those pressures and reaction stoichiometry.
The FC87/SF04 complex-species log K coefficients are in the separate melt
datapack and are not derived from these gas parent rows. No other default row,
fitted gas constant, or oxygen-balance constant tied to the old LAM parents
was found, so nothing was re-fit.

The table reports `G_JANAF - G_LAM` for each replaced liquid row. With other
gas Gibbs terms and fO2 fixed, the oxide-to-vapor reaction gives
`x log10(p_M) = constant + G_parent/(R T ln(10))`; subtracting the old-parent
equation from the new gives a per-metal-atom pressure shift of
`(G_JANAF - G_LAM)/(x R T ln(10))`. Here `x` is the oxide's metal count
(`SiO2`, `MgO`, `CaO`: 1; `Al2O3`: 2). The units are J/mol divided by J/mol,
so the result is dex; a positive parent Gibbs difference must raise vapor
pressure, matching every value below. No constant is fitted.

| T (K) | SiO2(l) | Al2O3(l) | MgO(l) | CaO(l) |
| ---: | ---: | ---: | ---: | ---: |
| 1400 | +2609.883 | +148626.283 | +17027.777 | +29905.243 |
| 1600 | +2782.161 | +85970.108 | +12937.805 | +25287.310 |
| 1933 | +2945.207 | +23096.714 | +7392.937 | +18652.675 |
| 2200 | +2967.851 | +3871.566 | +4176.937 | +14273.533 |
| 2600 | +2763.704 | +11.241 | +1292.342 | +9110.007 |

All Gibbs differences are J/mol. Every value is positive, so the new parent
rows raise the corresponding equilibrium vapor pressure. These are direct
row comparisons; published-SF04 pressure pins remain on `sf04-published`.

The fitted negative-ion rows include Na−, K−, O−, O2−, Al−, AlO2−, Fe−, Si−,
Ti−, KO−, AlO−, NaO−, Cr−, V−, Nb−, Cs− and Cu−. Every available listed anion whose
neutral channel is present enters charge balance, regardless of its individual
attachment term. Across the README-basalt temperature and fO2 grid,
O2− reaches `K_A p(O2) = 4.14e-4`, AlO2− reaches a 6.46 pressure ratio to its
neutral, and KO− reaches a 1.48e-3 pressure ratio to KO; each is included in
the charge closure. JANAF table K-009 supplies KO− thermochemistry; its
formation enthalpy is not marked estimated in that source table.

### 1. The gas layer is self-contained (done)

The packaged gas tables now load by default through `importlib.resources`.
The table contains 678 Shomate rows. JANAF-derived rows are fitted
deterministically from vendored NIST-JANAF records, with the exact source hash
and fit residual recorded per row. The
gas-row maximum fit residual is **1.9231 J/mol** (**3.7465e-5 log10 K**), well below the
0.01 log10 K gate. The eight transcribed condensate rows reproduce the current
published coefficient values exactly; TiO2(l), Cr2O3(l), V2O3(l) and NbO2(l)
are fitted from JANAF by the same generator, with maximum residuals of 6.88,
1.55, 1.30 and 1.41 J/mol respectively (TiO2(l), Cr2O3(l), V2O3(l) and
NbO2(l)); the Cr2O3(l) residual is 3.52e-5 log10 K. The caller-supplied Cr/V/Nb
parents remain outside the eight-oxide melt basis.
Mn(g), Ni(g) and Co(g) are also vendored and fitted. MnO(l) supplies the Mn
parent over 1673–2000 K. NiO(l) and CoO(l) use the published estimated liquid
branches in TSIV Volume IV Tables 2026 and 1334, with supercooled coverage below
their melt markers and opt-in Ni+/Ni− and Co+/Co− ion rows.
`OPENIMCC_VAPOROCK_ROOT` remains an explicit comparison override; its legacy
condensate table has none of these fitted parent rows, so a default call under
it omits the Ti, Cr, V and Nb channels.

### 2. The bench's `partial_pressure` observable is wired (done)

The runner now passes each point's parent-oxide activities, temperature and
independent fO2 pin to `openimcc.gas.evaluate_gas`, converts the returned bar
value to the bench's Pa units, and carries the gas channel's provenance class
into each result row. The datapack loads once per run. The tracked set with
`imcc-sf04-v1.0.2` produces these six Hastie 1981 KEMS outcomes:

| id | T (K) | fO2 (bar) | measured (Pa) | predicted (Pa) | log10 residual | domain flag | provenance class |
| --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| `hastie_k_1917_186` | 1917.186331 | 5.694375450e-6 | 2.820005790 | 0.177933046 | −1.199993595 | — | `estimated_systematic` |
| `hastie_k_1917_282` | 1917.281980 | 5.703622101e-6 | 3.210036717 | 0.178085193 | −1.255882397 | — | `estimated_systematic` |
| `hastie_k_1955_825` | 1955.824724 | 1.082207471e-5 | 4.530018754 | 0.249587423 | −1.258877655 | — | `estimated_systematic` |
| `hastie_sio_1907_796` | 1907.795668 | 4.851884054e-6 | 0.082727519 | 0.060040280 | −0.139207291 | — | `janaf_fitted` |
| `hastie_sio_1909_739` | 1909.739189 | 5.016024124e-6 | 0.116737396 | 0.062052444 | −0.274451105 | — | `janaf_fitted` |
| `hastie_sio_1948_149` | 1948.149056 | 9.545997137e-6 | 0.206709293 | 0.117379741 | −0.245766853 | — | `janaf_fitted` |

The three SiO points are inside the default JANAF SiO2(l) fit interval, so they
have no gas domain flag. The current full-set report has 402 rows, 398
  predictions, 94 flagged, 94 out-of-domain and 4 refused. Its arithmetic total
  across incompatible slices uses 304 residuals (median −0.5094 dex, mean
  −0.4708 dex, RMSE **0.8830 dex**, flagged RMSE **2.002 dex**); it is not an
accuracy figure. `per_slice` and `binary_slices` are the machine-readable
standard-state-separated aggregates. The 396 non-gas rows retain their
pre-rewire predictions, residuals, statuses and reasons exactly.

The gas wiring does not settle the alkali species-family residuals. The
published Table 9 K/Na and `sf04-published` Hastie K counterfactuals below are
the relevant diagnosis. With the default K-012 liquid reference, the three
Hastie K residuals are now −1.20 to −1.26 dex; SiO is unchanged.

Upstream this called the simulator's analytical vapour stack, which reads a
large catalogue through two further subsystems. **That is not worth porting.**
`openimcc.gas.evaluate_gas()` already covers every species the bench needs —
the six SF04 oxide families plus Ti, screened Al/Si dimers, CrO, and the
caller-supplied V/Nb channels are in `IMCC_GAS_CHANNEL_SPECIES` — and takes
parent-oxide activities, T and fO2, which is exactly what the bench holds. So
this is a rewire, not a transplant.

> ★ **Unit evidence for the completed rewire.** `evaluate_gas` returns **bar**;
> every `measured` value on a `partial_pressure` point is in **Pa**. The runner
> asserts `units: Pa` and applies the single named `1 bar = 1e5 Pa` conversion.
> A regression test compares a direct gas result against the Pa prediction, so
> dropping or doubling the factor fails instead of silently shifting the log
> residual by five orders of magnitude.

### 3. Test coverage (done)

Measured on the current tree: **93%** overall (1445 statements). `kernel.py`
99%, `model.py` 99%, `gas.py` 90%, `cli.py` 86%, `bench.py` 85%. The ≥85% target
on kernel and model is met. Line coverage shows the physics executes, not that
a test notices when it changes; the published-reference and conformance tests
are what pin the numbers.

### 4. The independent SF04 reference is tracked (done; workbook remains local)

`tests/test_rung3_fixture.py` may compare against
`tests/fixtures/imcc_sf04_magma_workbook.csv`, a 327 KB derivative of
`Schaefer2004-MAGMA-valid.xlsx` from the VapoRock data directory. The source
material has the same redistribution problem as the gas-source material, and
the workbook is MAGMA output whose own redistribution terms are unestablished;
it is not a public reference and the test skips when the file is absent.

An independent, public partial reference now ships at
`benchmarks/references/schaefer-fegley-2004/`: 5 Table 5 composition rows
(`transcribed`), 13 Table 9 flux rows (`transcribed`) with 13 Eq. 11 pressures
(`derived_eq11`), and 350 Fig. 10 points (`digitized_figure`) with 350 Table 7
pressure derivations (`derived_table7`). It is covered by
`tests/test_sf04_published_reference.py` against `sf04-published` for the
published-parent reproduction checks and does **not** replace the workbook
fixture. Bishop Tuff, Type B CAI, the Al/Ca/Ti/K2/Zn channels, and 1500, 1625,
and 2500 K remain unavailable from the published paper.

The default JANAF-parent comparison was remeasured against the same anchors and
digitized points. These are reported figures, not default acceptance gates;
the pack above owns the published-parent regression pins. Residuals are
`log10(predicted / measured)` in dex, with O2 excluded as the fO2 pin.

| Source | Species | n | Signed median | Abs max |
| --- | --- | ---: | ---: | ---: |
| Table 9 | Mg | 1 | +0.115 | 0.115 |
| Table 9 | SiO | 1 | +0.072 | 0.072 |
| Table 9 | SiO2 | 1 | +0.060 | 0.060 |
| Fig. 10 | Mg | 24 | +0.192 | 0.867 |
| Fig. 10 | MgO | 8 | +0.063 | 1.012 |
| Fig. 10 | SiO | 30 | +0.244 | 1.139 |
| Fig. 10 | SiO2 | 24 | +0.184 | 1.121 |

At the published Table 9 tholeiite anchor, K is **+0.14 dex** with
`KCaAlSi2O7`; removing that complex moves K to **+2.31 dex**. It must stay:
the **−2.3 dex K cliff** in the old MAGMA workbook baseline is not the paper's
Table 9 result. Switching the corrected LH84 Na2O(l) row to JANAF Na-013 moves
the same anchor's Na residual from **+0.168 dex** to **−0.151 dex**. Removing
the four `nu(Na2O) = 0.5` complexes moves that residual to about
**+0.737 dex**; removing
all seven Na-bearing complexes moves it to **+3.794 dex**. The sum of the
single-family shifts predicts about **+0.746 dex**, still well below the joint
deletion result. The shifts do not add because the complexes compete for one
Na inventory. The published-reference and species-set tests record these
diagnostics; they do not tune the model.

The K errors have opposite signs in different complex families. In Hastie case
4, the preserved `sf04-published` reference gives K **−0.89 dex**; the default
K-012 liquid reference gives **−1.20 to −1.26 dex**. Removing the
`nu(K2O) = 0.5` K-aluminosilicates
overshoots to **+1.45 dex**. In the Tsaplin K2O–SiO2 binary, the `nu = 1`
silicates under-bind K and the measured activity residual is high (median
**+0.69 dex** in the 11-row evidence summary; the tracked transcript's 10
explicit rows have median **+0.61 dex**). The same K2O–SiO2 binary is reproduced
more closely through pressures in Plante 1979 (NBS SP561): the P_K residual has
median **+0.09 dex**, RMSE **0.20 dex**, and 98/162 points fall inside the
authors' ±0.15-dex temperature error. This is a pressure comparison, not an
activity comparison; the roughly **0.5-dex disagreement** between the two rails
stays as data and is not reconciled. The sodium and potassium ladders both end
at the metasilicate: there is no Na4SiO4 or K4SiO4 sink above that edge. At the
edge, the model's sodium residuals expose that coverage collapse: Tsaplin is
**+4.20 dex** (X ≥ 0.523, median) and Tsukihashi & Sano is **+2.08 dex**
(X = 0.50, mean). Below it, Tsaplin's Na residual is about **+0.06 dex** while
Tsukihashi & Sano's is about **−0.39 dex**;
the roughly **0.4-dex disagreement stays as data**.

The continuous edge metric is `acid_sink_ratio = x*(SiO2) / x(SiO2)`. Its
predict-and-flag cut is **1.910055e-3**, the geometric mean of the largest
1473 K edge-shoulder ratio below the validated floor that must be flagged,
**1.864382e-3** (K2O-SiO2, X = 0.494, +1.40 dex against the linear anchor
bridge), and the nearest strict-path validated composition at
**1.956846e-3** (`kume2000_s145`, 1823 K). A 0.001 scan from X = 0.450 to
0.500 with both overrides found the adjacent K points X = 0.495 and 0.496
and Na X = 0.498 below the floor as well; 1373/1573 K sanity scans remain
below the selected cut.

This is an irreducible limitation: above the validated floor, the alkali
shoulder **cannot** be separated from a validated composition by this ratio
alone. K2O-SiO2 at X = 0.493 has ratio **2.183642e-3** and misses by +1.33
dex; at X = 0.48 it is **6.588448e-3** and +0.87 dex; at X = 0.457 it is
**1.587897e-2** and +0.52 dex. No edge flag does not mean accurate. A narrow band also remains between the cut and the validated floor
(K2O-SiO2 X = 0.49372 at 1473 K: ratio 1.953518e-3, +1.38 dex, unflagged); closing it would
mean a zero-margin cut on a single bench point, so it is documented rather than closed. Use
`acid_sink_ratio` where it is informative—near the lower edge as an
acid-sink-exhaustion indicator—and consult `acid_sink_ratio` with the
activity/residual diagnostics above the validated floor.

The equimolar eight-oxide control is flagged at ratio **8.988617e-4** from
the solved partition: 72.5% of bound silica is in K–Ca–Al complexes, so its
family is **K–Ca–Al silicate**, not generic mixed basic oxide.

The non-tuning fix routes are an **inactive primary re-derivation** of the
`nu = 0.5` rows as a separate coefficient set, and **MD free energies**. The
published rows remain unchanged until either route supplies independent
evidence.

### 5. Documentation (done)

`docs/data/datapack-format.md`, `docs/project/contributing.md`, and `CHANGELOG.md` document the
shipped format, contribution path, and extracted history.

Neutral halide gases are available for Ca, Mg, Sr, and Ba through their
existing MO(l) parents, and for Li, Rb, and Cs through existing M2O(l)
parents. Each channel requires its diatomic halogen gas activity. No additional
oxide parents are introduced; halide dissolution remains out of scope.
Li trimers (JANAF Cl-139 and F-114; NASA Glenn NG-0796 through NG-0799) are
deferred because this fill is limited to monomers and dimers.

## Known gaps

### 6. Primary provenance for the retained K2O(l) compatibility row

The LH84 primary is online: Lamoreaux and Hildenbrand (1984), *J. Phys. Chem.
Ref. Data* 13(1), 151-173, DOI 10.1063/1.555706. Its Table 2 (p. 154) gives
the K2O(l) Gibbs function over 1190-3000 K. The legacy compatibility row
matches the printed coefficients: dH298/R = -43.58 kK and (A, 10^3B, 10^6C,
10^9D) = (0.80, 18.889, -4.532, 0.467). It is therefore primary-verified,
not `secondary_transcription_unverified_primary`.

The default condensate table now uses the distinct K-012 crystal-based
liquid-from-solid estimate over 1200-3000 K. The primary check certifies the
retained LH84 compatibility row only; it does not replace or recertify the
default estimate. The old unresolved-provenance flag is removed from results
using an LH84 row.

The NIST-JANAF potassium index lists K2O(cr) but no K2O(l) table
([K tables](https://janaf.nist.gov/tables/K-index.html)); the vendored K-012
record is the crystalline phase. A future liquid-row switch would need a
public liquid Gibbs-energy function or other source-rated thermochemistry,
then a fitted row with source provenance and updated K/K2/KO comparisons.
K2O(cr) cannot be substituted because the gas reaction and melt activity use
the liquid standard state. This switch leaves the existing LH84 row untouched.

### 7. Provenance vocabulary is shared across the shipped core

The frozen 38-row SF04 core in `imcc-sf04-v1.0.2.json` and
`imcc-sf04-ext-v4.json` uses `authority_by_publication` (28),
`janaf_direct_liquid` (9), and `partial_non_janaf_direct_liquid` (1).
`imcc-sf04-ext-v4.json` adds five `extension-compound-thermo` rows in its
separate S/P extension vocabulary; those are not a different level of detail
for the published core. The ext-v1, ext-v2, and ext-v3 records are retired and
no longer shipped; see `docs/data/datapack-format.md` for the retirement record. A
reader should consult each row's provenance class to distinguish FC87-table-
derived from JANAF-derived rows.

An audit of the frozen SF04 published core found **zero reverse-engineered
rows**.

### 8. Model specification (done)

[`docs/model/spec.md`](../model/spec.md) documents the shipped association model, numerical
balance certification and cold-start continuation, redox and gas layers,
oxygen-balance contract, datapack identity checks, and thermochemical band
schema. Its equations and runtime contracts were checked against the shipped
implementation and [datapack format](../data/datapack-format.md).

### 9. Identity

The repository includes citation metadata and release automation groundwork. The
owner still needs to create the Zenodo link, create the PyPI project, and make
the first release tag.

### 10. Validation decks

Public LAMMPS validation decks, cell builder, driver, and analyzer are in
`docs/validation/md-decks/`. The SiO2 calibration produced a liquid Cp about
20–25% higher than the calorimetric liquid Cp; Al2O3 passed; CaO density was
low; TiO2 and MgO remain exploratory;
Cr2O3 did not converge to a usable Cp. MD is an independent check and never
an anchor for fitted thermochemistry.

### 11. Rhenium and osmium oxide gas channels

The 2026-10-17 source re-check found primary evidence for Re2O7(g), OsO4(g),
and OsO3(g), but no complete, independently sourced temperature-dependent gas
functions suitable for fitted rows over the runtime domain. Smith, Line, and
Bell measured Re2O7 vapor pressure, and Battles, Gundersen, and Edwards
measured gaseous rhenium oxides; the later Bureau of Mines review explicitly
notes that high-temperature Re2O7(g) heat-capacity data were unavailable and
that earlier work used W2O6(g) heat content as a proxy. The 1991 osmium-oxide
study reports the OsO4(g) ⇌ OsO3(g) + 1/2 O2(g) reaction enthalpy and an
estimated OsO3 formation enthalpy, but the accessible results do not provide
the gas heat-capacity/Gibbs functions needed for a fit. [Smith et al. (1952)](https://doi.org/10.1021/ja01139a522),
[Battles et al. (1968)](https://doi.org/10.1021/j100858a005),
[Bureau of Mines RI 8199](https://stacks.cdc.gov/view/cdc/237634),

Re2O7(g) is exposed as a flagged construction. Smith, Line, and Bell's
measured vapor pressures give constructed solid and liquid rows over the
observed windows 503.15-598.15 K and 613.15-633.15 K. Battles, Gundersen, and
Edwards' measured equilibrium gives a separate constructed row over 961-1087 K; its
pressure relation combines with the B677 ReO2(s), Re(s), and Re2O7(l) functions
to derive dG_sub(T) and reconstruct G_f(Re2O7,g). The derived gas Cp is held
from 1087 K through 3000 K with the Battles regression uncertainty propagated
as its accuracy band. Re2O7(l) Cp is held above the B677 700 K limit when used
in the high-temperature condensed-function reconstruction. The Re(cr) parent
function is also fitted from 298 K so the measured Smith rows use an in-domain
metal reference. These are
thermochemical estimates, not a published gas heat-capacity function.
[Smith et al. (1952)](https://doi.org/10.1021/ja01139a522),
[Battles et al. (1968)](https://doi.org/10.1021/j100858a005),
[Pankratz Bulletin 677](https://digital.library.unt.edu/ark:/67531/metadc12819/).

ReO3(g) remains declined: Battles reports only a `<3-5%` upper bound on its
abundance, not a temperature-dependent partial pressure or equilibrium
function. Grimley et al. (1960) detected OsO3(g) and OsO4(g), but interference
from MoO2 dimers prevented a systematic temperature-dependent van't Hoff
relation. The 1991 osmium-oxide study measured the OsO4(g) ⇌ OsO3(g) + 1/2 O2(g)
reaction enthalpy over 1139-1471 K and estimated an OsO3 formation enthalpy;
it does not supply temperature-dependent Cp(T), S(T), or G(T) functions for
either gas. The earlier study also provides no usable temperature-dependent
equilibrium log K for Os(cr)+2O2(g) ⇌ OsO4(g). Those missing functions prevent
fitted OsO4(g) and OsO3(g) rows. [Grimley et al. (1960)](https://doi.org/10.1063/1.1731120),
[Thermochemical Properties of the Osmium Oxides (1991)](https://doi.org/10.1021/j100175a095).

The re-check covered JANAF, NASA Glenn/CEA, Burcat, Pankratz Bulletins 672
and 674, Barin, Kubaschewski, non-TKV Gurvich sources, Lamoreaux & Hildenbrand,
and primary vapor-pressure/mass-spectrometry papers. The local JANAF and NASA
records contain no Re/Os oxide gas rows; Burcat contains an Os elemental gas
and stable-phase set derived from Gurvich, but no Re/Os oxide gas set. The
Pankratz 672 scan could not be opened for direct transcription, and no
qualifying oxide-gas function was found in its searchable records; Bulletin
674 is the halide volume. Barin and Kubaschewski searches produced no usable
high-temperature gas functions. Lamoreaux & Hildenbrand's reviewed oxide
families do not include Re or Os. Separate Re and Os metal-vapor evidence was
found, but it does not supply oxide gas functions or justify substituting
metal vapor for these oxide channels. The flagged Re2O7(g) estimate is the
only oxide-gas row shipped; ReO3(g), OsO4(g), and OsO3(g) remain declined
because no temperature-dependent pressure/equilibrium and gas Gibbs functions
are available for them.

## Running the checks

```bash
scripts/ci-local.sh            # all gates, across every interpreter uv can supply
scripts/ci-local.sh --quick    # current interpreter only
```

Three gates, and two of them are things `pytest` alone cannot catch:

- **datapack drift** — a pack edited under an unchanged version string moves
  every activity the engine reports;
- **test matrix** — across 3.12 through 3.14;
- **core-only install** — `pip install openimcc` must need numpy and scipy
  alone. A developer machine has the extras installed, so one convenience
  import in a core module breaks users while every local test still passes.
  The gate refuses to report success if pandas or pyyaml turn out to be
  present, because then it would be proving nothing.

`.github/workflows/ci.yml` runs the same set. The two are mirrors and must be
changed together.

## Decisions taken

- **Apache-2.0 for code; CC-BY-4.0 for the project's own arrangement, provenance
  text, and derived tables.** NIST-JANAF records are public data, and published
  coefficients and digitized values are cited facts, not a grant of rights to
  publishers' tables or figures. Split because the halves have different origins;
  `NOTICE` carries the attribution chain.
- **`adapter.py` became `model.py`.** "Adapter" only ever meant "adapter to the
  host simulator's backend ABC"; standalone it is the public API.
- **The `MeltBackend` glue did not travel.** It is host policy and stays
  upstream, importing this package rather than the reverse.
- **Gas is exported lazily** through a module `__getattr__`. Eager import would
  put pandas on the core path and make the dependency tiering — and the CI job
  guarding it — fiction.
- **`ImccRefusal` is exported as the catchable base**, so `except ImccRefusal`
  works and the exit-2 contract is usable from Python, not just a shell.
- **Two console scripts, not one.** `openimcc-bench` is separate because
  `bench.py` carries the only pyyaml dependency.

## Traps fixed during extraction, recorded so they are not reintroduced

- **`Path(__file__).resolve().parents[3]`** anchored pack paths on a repository
  root. Correct in the source tree it was written for; from `src/openimcc/` it
  lands on the repo's parent, and from site-packages inside the Python
  installation. Neither raises — it yields a plausible path holding no data. Now
  `importlib.resources`.
- **`gas.py` searched the filesystem** for a VapoRock checkout (a sibling
  directory, a vendored copy, two paths under `$HOME`). That binds results to
  whatever happens to sit next to the checkout, so two users can get different
  numbers with no diagnostic. Now configuration only.
- **The bench resolved relative paths against a derived repo root.** Installed,
  that produced a path inside site-packages' parent instead of reporting the
  file missing. Now resolves against the CWD.
