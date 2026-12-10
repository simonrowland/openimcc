"""Static thermochemical and gas-channel data for :mod:`openimcc.gas`."""

from __future__ import annotations

from openimcc._constants import ATOMIC_MASS_G_MOL as _ATOMIC_MASS_G_MOL


# --------------------------------------------------------------------------- #
# SF04 vaporization reaction set
# --------------------------------------------------------------------------- #

# Map retained gas species to a vaporization reaction. Condensed-parent rows use
#     parent_oxide(l) -> n_gas * gas(g) + n_O2 * O2(g).
# Sulfur rows use n_S2*S2(g) + n_O2*O2(g) -> gas(g), as documented below.
#
# Derivation: for a parent E_a O_b and target gas E_c O_d, element balance gives
# n_gas = a/c and n_O2 = (b - n_gas*d)/2.  A negative n_O2 puts O2 on the
# reactant side.  O(g) is the oxide-free dissociation 1/2 O2(g) -> O(g), encoded
# with an empty parent and n_O2 = -1/2.  All G degrees use elements in their
# 298 K standard states and ideal gas at 1 bar, so the elemental references
# cancel in Delta G degrees.  Unit check: stoichiometric coefficients multiply
# J/mol values, hence -Delta G degrees/(R*T) is dimensionless.  Sanity checks:
# Al2O3 -> 2 AlO + 1/2 O2 balances Al2O3, while
# Na2O + 1/2 O2 -> 2 NaO balances Na2O2.  For the TiO2 parent (a=1, b=2):
# Ti (c=1, d=0) gives n_gas=1, n_O2=(2-0)/2=1; TiO gives n_gas=1,
# n_O2=(2-1)/2=1/2; TiO2 gives n_gas=1, n_O2=0.
# For the retained association channels, the same balance gives Al2 from Al2O3
# as n_gas=2/2=1, n_O2=(3-1*0)/2=3/2.  The Si2 and Si3 equations are written
# per one SiO2 formula unit: Si2 uses n_gas=1/2 and n_O2=1, so multiplying by
# 2 gives 2 SiO2 = Si2 + 2 O2; Si3 uses n_gas=1/3 and n_O2=1, so multiplying
# by 3 gives 3 SiO2 = Si3 + 3 O2.  Unit check: these are dimensionless
# stoichiometric coefficients.
# For the caller-supplied Cr2O3 parent (a=2, b=3), Cr, CrO, CrO2 and CrO3 use
# n_gas=2 and n_O2=3/2, 1/2, -1/2 and -3/2 (Cr2O3(l) = 2 Cr(g) + 3/2 O2). The parent activity remains an input
# because Cr2O3 is outside the eight-parent melt basis; the same balance and
# mass-action equation apply without an internal phase-selection rule.
# For the caller-supplied V2O3 parent (a=2, b=3), V, VO and VO2 use
# n_gas=2 and n_O2=3/2, 1/2 and -1/2. For the caller-supplied NbO2 parent
# (a=1, b=2), Nb, NbO and NbO2 use n_gas=1 and n_O2=1, 1/2 and 0.
# For caller-supplied MnO, NiO and CoO parents (a=1, b=1), the atomic and
# monoxide channels use n_gas=1 and n_O2=1/2 and 0. MnO(l) and its gas products
# use the public tables, including the directly fitted TSIV liquid parents.
# For caller-supplied P2O5(l) (a=2, b=5), n_gas=2/n_P and
# n_O2=(5-n_gas*n_O)/2: P, P2, P4, PO, PO2, P4O6 and P4O10 use
# (2, 5/2), (1, 5/2), (1/2, 5/2), (2, 3/2), (2, 1/2),
# (1/2, 1) and (1/2, 0), respectively. Each tuple balances one P2O5(l).
# PS uses P2O5(l) + S2(g) = 2 PS(g) + 5/2 O2(g), so its parent tuple is
# (2, 5/2) and it consumes one mole of the separate S2 gas parent.
# Sulfur tuples use the caller's gas parent directly: n_S2 S2(g) + n_O2 O2(g)
# = species(g), with n_S2=n_S/2 and n_O2=n_O/2. Thus S, S2, S3, S4, S5,
# S6, S7, S8, SO, SO2, SO3 and SSO use (1/2, 0), (1, 0), (3/2, 0),
# (2, 0), (5/2, 0), (3, 0), (7/2, 0), (4, 0), (1/2, 1/2),
# (1/2, 1), (1/2, 3/2) and (1, 1/2), respectively. Each equation balances
# sulfur and oxygen; positive n_O2 is consumed on the reactant side.
# Premise: one mole of E_aO_b(l) is the reactant. For
# E_aO_b(l) -> n_g E_cO_d(g) + n_O2 O2(g), element balance gives n_g=a/c;
# oxygen balance gives n_O2=(b-n_g*d)/2. Unit check: these are dimensionless
# stoichiometric coefficients, and O2 contributes two O atoms per mole.
# This yields Li2O(l) -> 2Li(g)+1/2O2, 2LiO(g)-1/2O2, Li2O(g), and
# Li2O2(g)-1/2O2; Rb2O(l) -> 2Rb(g)+1/2O2, 2RbO(g)-1/2O2, and Rb2O(g);
# PbO(l) -> Pb(g)+1/2O2, PbO(g), and PbO2(g)-1/2O2. Sanity: the balance
# test checks every trace atom count against these tuples.
# PbO(l) is the caller-supplied Pb(II) parent because it has a source-rated
# liquid standard state; PbO2 is retained as a gas product, with no evaluated
# PbO2(l) parent row in the source set used here.
# For these parent oxides, E_aO_b(l) balances with n_g=a/c and
# n_O2=(b-n_g*d)/2 for E_cO_d(g). Cs2O(l) and Cu2O(l) therefore give (2,1/2)
# for E, (2,-1/2) for EO, and (1,0) for E2 or E2O; SnO(l) gives (1,1/2),
# (1,0), and (1,-1/2) for Sn, SnO, and SnO2. Coefficients are dimensionless;
# the O2 term contributes two O atoms. Sanity: the tuples balance parent atoms.
_SF04_REACTIONS: dict[str, tuple[str, float, float]] = {
    "Na": ("Na2O", 2, 0.5),
    "K": ("K2O", 2, 0.5),
    "SiO": ("SiO2", 1, 0.5),
    "Fe": ("FeO", 1, 0.5),
    "FeO": ("FeO", 1, 0.0),
    "Mg": ("MgO", 1, 0.5),
    "MgO": ("MgO", 1, 0.0),
    "SiO2": ("SiO2", 1, 0.0),
    "O": ("", 1, -0.5),
    "AlO": ("Al2O3", 2, 0.5),
    "AlO2": ("Al2O3", 2, -0.5),
    "Al2O": ("Al2O3", 1, 1.0),
    "Al2O2": ("Al2O3", 1, 0.5),
    "Na2": ("Na2O", 1, 0.5),
    "NaO": ("Na2O", 2, -0.5),
    "K2": ("K2O", 1, 0.5),
    "KO": ("K2O", 2, -0.5),
    "Si": ("SiO2", 1, 1.0),
    "Al": ("Al2O3", 2, 1.5),
    "CaO": ("CaO", 1, 0.0),
    "Ca": ("CaO", 1, 0.5),
    "O2": ("", 1, 0.0),  # special: p_O2 = fO2
    # Appended after O2 so every earlier channel keeps its position.
    "Ti": ("TiO2", 1, 1.0),
    "TiO": ("TiO2", 1, 0.5),
    "TiO2": ("TiO2", 1, 0.0),
    "Al2": ("Al2O3", 1, 1.5),
    "Si2": ("SiO2", 0.5, 1.0),
    "Si3": ("SiO2", 1 / 3, 1.0),
    "Cr": ("Cr2O3", 2, 1.5),
    "CrO": ("Cr2O3", 2, 0.5),
    "CrO2": ("Cr2O3", 2, -0.5),
    "CrO3": ("Cr2O3", 2, -1.5),
    "V": ("V2O3", 2, 1.5),
    "VO": ("V2O3", 2, 0.5),
    "VO2": ("V2O3", 2, -0.5),
    "Nb": ("NbO2", 1, 1.0),
    "NbO": ("NbO2", 1, 0.5),
    "NbO2": ("NbO2", 1, 0.0),
    "Ta": ("Ta2O5", 2, 2.5),
    "TaO": ("Ta2O5", 2, 1.5),
    "TaO2": ("Ta2O5", 2, 0.5),
    "Be": ("BeO", 1, 0.5),
    "BeO": ("BeO", 1, 0.0),
    "Be2O": ("BeO", 0.5, 0.25),
    "(BeO)2": ("BeO", 0.5, 0.0),
    "(BeO)3": ("BeO", 1 / 3, 0.0),
    "(BeO)4": ("BeO", 0.25, 0.0),
    "Be2": ("BeO", 0.5, 0.5),
    "Tl": ("Tl2O", 2, 0.5),
    "Tl2O": ("Tl2O", 1, 0.0),
    # Appended after the existing channels so every pre-existing mapping and
    # output position stays unchanged.
    "Na2O": ("Na2O", 1, 0.0),
    "K2O": ("K2O", 1, 0.0),
    "Mn": ("MnO", 1, 0.5),
    "MnO": ("MnO", 1, 0.0),
    "Ni": ("NiO", 1, 0.5),
    "NiO": ("NiO", 1, 0.0),
    "Co": ("CoO", 1, 0.5),
    "CoO": ("CoO", 1, 0.0),
    # Appended after every existing channel to preserve legacy output order.
    "P": ("P2O5", 2, 2.5),
    "P2": ("P2O5", 1, 2.5),
    "P4": ("P2O5", 0.5, 2.5),
    "PO": ("P2O5", 2, 1.5),
    "PO2": ("P2O5", 2, 0.5),
    "P4O6": ("P2O5", 0.5, 1.0),
    "P4O10": ("P2O5", 0.5, 0.0),
    "PS": ("P2O5", 2, 2.5),
    "S": ("S2", 0.5, 0.0),
    "S2": ("S2", 1, 0.0),
    "S3": ("S2", 1.5, 0.0),
    "S4": ("S2", 2.0, 0.0),
    "S5": ("S2", 2.5, 0.0),
    "S6": ("S2", 3.0, 0.0),
    "S7": ("S2", 3.5, 0.0),
    "S8": ("S2", 4.0, 0.0),
    "SO": ("S2", 0.5, 0.5),
    "SO2": ("S2", 0.5, 1.0),
    "SO3": ("S2", 0.5, 1.5),
    "SSO": ("S2", 1.0, 0.5),
    "Li": ("Li2O", 2, 0.5),
    "LiO": ("Li2O", 2, -0.5),
    "Li2O": ("Li2O", 1, 0.0),
    "Li2O2": ("Li2O", 1, -0.5),
    "Rb": ("Rb2O", 2, 0.5),
    "RbO": ("Rb2O", 2, -0.5),
    "Rb2O": ("Rb2O", 1, 0.0),
    "Pb": ("PbO", 1, 0.5),
    "PbO": ("PbO", 1, 0.0),
    "PbO2": ("PbO", 1, -0.5),
    # For a source liquid E_aO_b, n_gas=a/c and n_O2=(b-n_gas*d)/2.
    # This gives Ga2O3 -> 2Ga + 3/2O2, GeO2 -> GeO2, B2O3 -> 2BO2-1/2O2,
    # and In2O3 -> In2O + O2; the test checks every element balance.
    "Ga": ("Ga2O3", 2, 1.5),
    "GaO": ("Ga2O3", 2, 0.5),
    "Ga2O": ("Ga2O3", 1, 1.0),
    "Ge": ("GeO2", 1, 1.0),
    "GeO": ("GeO2", 1, 0.5),
    "GeO2": ("GeO2", 1, 0.0),
    "B": ("B2O3", 2, 1.5),
    "BO": ("B2O3", 2, 0.5),
    "BO2": ("B2O3", 2, -0.5),
    "B2O": ("B2O3", 1, 1.0),
    "B2O2": ("B2O3", 1, 0.5),
    "B2O3": ("B2O3", 1, 0.0),
    "In": ("In2O3", 2, 1.5),
    "InO": ("In2O3", 2, 0.5),
    "In2O": ("In2O3", 1, 1.0),
    "Cs": ("Cs2O", 2, 0.5),
    "CsO": ("Cs2O", 2, -0.5),
    "Cs2O": ("Cs2O", 1, 0.0),
    "Cu": ("Cu2O", 2, 0.5),
    "CuO": ("Cu2O", 2, -0.5),
    "Cu2": ("Cu2O", 1, 0.5),
    "Sn": ("SnO", 1, 0.5),
    "SnO": ("SnO", 1, 0.0),
    "SnO2": ("SnO", 1, -0.5),
    # E_aO_b(l) -> E_cO_d(g) + n_O2 O2(g), with n_gas=a/c and
    # n_O2=(b-n_gas*d)/2. ZnO and CdO parents give (1, 1/2) for E and (1, 0)
    # for EO. Bi2O3 gives (2, 3/2), (1, 3/2), and (2, 1/2) for Bi, Bi2, BiO.
    # These are dimensionless; the oxygen atoms balance explicitly.
    "Zn": ("ZnO", 1, 0.5),
    "ZnO": ("ZnO", 1, 0.0),
    "Cd": ("CdO", 1, 0.5),
    "CdO": ("CdO", 1, 0.0),
    "Bi": ("Bi2O3", 2, 1.5),
    "Bi2": ("Bi2O3", 1, 1.5),
    "BiO": ("Bi2O3", 2, 0.5),
    # Premise: TeO2(l) supplies one Te atom and two O atoms. Algebra: its
    # Te/Te2/TeO/TeO2 gas coefficients are 1, 1/2, 1, and 1; the O2
    # coefficients are (2 - n_gas*oxy_num)/2 = 1, 1, 1/2, and 0. These are
    # dimensionless; the reaction-balance test checks Te and O independently.
    "Te": ("TeO2", 1, 1.0),
    "Te2": ("TeO2", 0.5, 1.0),
    "TeO": ("TeO2", 1, 0.5),
    "TeO2": ("TeO2", 1, 0.0),
    # SeO2(l) supplies one Se atom and two O atoms, so Se and Se2 release
    # one O2 each while SeO2(g) releases none.
    "Se": ("SeO2", 1, 1.0),
    "Se2": ("SeO2", 0.5, 1.0),
    "SeO": ("SeO2", 1, 0.5),
    "SeO2": ("SeO2", 1, 0.0),
    # As2O3(l) supplies two As and three O atoms; the selected gas rows balance
    # at n_gas=(2,1,1/2,1/2) and n_O2=(3/2,3/2,3/2,0).
    "As": ("As2O3", 2, 1.5),
    "As2": ("As2O3", 1, 1.5),
    "As4": ("As2O3", 0.5, 1.5),
    "As4O6": ("As2O3", 0.5, 0.0),
    # Sb2O3(l) is a tier-4 hypothetical activity standard constructed from
    # its crystal; atom and oxygen balances give (2,3/2), (1,3/2),
    # (1/2,3/2), and (1/2,0) for Sb, Sb2, Sb4, and Sb4O6 respectively.
    "Sb": ("Sb2O3", 2, 1.5),
    "Sb2": ("Sb2O3", 1, 1.5),
    "Sb4": ("Sb2O3", 0.5, 1.5),
    "SbO": ("Sb2O3", 2, 0.5),
    "Sb4O6": ("Sb2O3", 0.5, 0.0),
    # The source reports decomposition near 500 K, not a bulk liquid row;
    # Ag2O(l) is only the flagged caller-activity construction convention.
    "Ag": ("Ag2O", 2, 0.5),
    # For MoO3(l), balance gases per oxide parent unit: n_gas=1/cation_count
    # and n_O2=(3-n_gas*oxygen_count)/2. The dimensionless stoichiometry
    # closes Mo and O independently for monomers and oxide clusters.
    "Mo": ("MoO3", 1, 1.5),
    "MoO": ("MoO3", 1, 1.0),
    "MoO2": ("MoO3", 1, 0.5),
    "MoO3": ("MoO3", 1, 0.0),
    "(MoO3)2": ("MoO3", 0.5, 0.0),
    "(MoO3)3": ("MoO3", 1 / 3, 0.0),
    "(MoO3)4": ("MoO3", 0.25, 0.0),
    "(MoO3)5": ("MoO3", 0.2, 0.0),
    # WO3(l) supplies one W and three O atoms. The W3O8 row therefore needs
    # 1/3 mol gas and 1/6 mol O2 per WO3 parent unit; each (WO3)n is a
    # stoichiometric multiple of the parent and releases no O2.
    "W": ("WO3", 1, 1.5),
    "WO": ("WO3", 1, 1.0),
    "WO2": ("WO3", 1, 0.5),
    "WO3": ("WO3", 1, 0.0),
    "(WO3)2": ("WO3", 0.5, 0.0),
    "(WO3)3": ("WO3", 1 / 3, 0.0),
    "(WO3)4": ("WO3", 0.25, 0.0),
    "(WO3)5": ("WO3", 0.2, 0.0),
    "W3O8": ("WO3", 1 / 3, 1 / 6),
    # JANAF BaO, SrO and ZrO2 liquid parents. Premise: balance one mole of
    # parent oxide; n_gas=a/c and n_O2=(b-n_gas*d)/2. The dimensionless
    # tuples close metal and oxygen atoms independently.
    "Ba": ("BaO", 1, 0.5),
    "BaO": ("BaO", 1, 0.0),
    "Sr": ("SrO", 1, 0.5),
    "SrO": ("SrO", 1, 0.0),
    "Zr": ("ZrO2", 1, 1.0),
    "ZrO": ("ZrO2", 1, 0.5),
    "ZrO2": ("ZrO2", 1, 0.0),
    # NASA/Gurvich single-family channels. For Sc2O3, (n_g,n_O2) is
    # (2, 3/2), (2, 1/2), and (2, -1/2) for Sc, ScO, ScO2. For UO2 it is
    # (1, 1), (1, 1/2), (1, 0), and (1, -1/2) for U, UO, UO2, UO3.
    # Negative n_O2 means oxygen is a reactant; UO2(l)+1/2 O2(g)=UO3(g),
    # so the UO3 pressure rises with fO2.
    "Sc": ("Sc2O3", 2, 1.5),
    "ScO": ("Sc2O3", 2, 0.5),
    "ScO2": ("Sc2O3", 2, -0.5),
    "U": ("UO2", 1, 1.0),
    "UO": ("UO2", 1, 0.5),
    "UO2": ("UO2", 1, 0.0),
    "UO3": ("UO2", 1, -0.5),
    # ThO2(l) provides one Th and two O atoms: Th, ThO, and ThO2 balance
    # with 1, 1/2, and 0 O2 respectively. Coefficients are per parent mole.
    "Th": ("ThO2", 1, 1.0),
    "ThO": ("ThO2", 1, 0.5),
    "ThO2": ("ThO2", 1, 0.0),
    # HfO2(l) is the caller-supplied parent: Hf(g) balances with one O2.
    "Hf": ("HfO2", 1, 1.0),
    # Y2O3(l) -> 2Y(g)+3/2O2(g), and -> 2YO(g)+1/2O2(g).
    "Y": ("Y2O3", 2, 1.5),
    "YO": ("Y2O3", 2, 0.5),
    # La2O3(l) -> 2La(g)+3/2O2 and -> 2LaO(g)+1/2O2; atom balance
    # fixes the per-La2O3 gas coefficient at 2 and the O2 coefficients above.
    "La": ("La2O3", 2, 1.5),
    "LaO": ("La2O3", 2, 0.5),
    # Cerium's monoxide shares the sesquioxide parent; CeO2(g) uses the
    # source-paired CeO2(l) parent and therefore has no oxygen term.
    "Ce": ("Ce2O3", 2, 1.5),
    "CeO": ("Ce2O3", 2, 0.5),
    "CeO2": ("CeO2", 1, 0.0),
    "Pr": ("Pr2O3", 2, 1.5),
    "PrO": ("Pr2O3", 2, 0.5),
    "Nd": ("Nd2O3", 2, 1.5),
    "NdO": ("Nd2O3", 2, 0.5),
    # Premise: one mole of Sm2O3 supplies 2 Sm and 3 O atoms. Algebra: 2 Sm
    # leaves 3/2 O2; 2 SmO leaves 2 O atoms, or 1/2 O2. Unit check: reaction
    # coefficients are mol/mol parent. Sanity: both sides have 2 Sm and 3 O.
    "Sm": ("Sm2O3", 2, 1.5),
    "SmO": ("Sm2O3", 2, 0.5),
    # Premise: Eu2O3 and Gd2O3 each supply 2 metal and 3 oxygen atoms. The
    # 2 E(g) and 2 EO(g) products leave 3/2 and 1/2 O2 respectively; these
    # dimensionless per-formula coefficients close both atom balances.
    "Eu": ("Eu2O3", 2, 1.5),
    "EuO": ("Eu2O3", 2, 0.5),
    "Gd": ("Gd2O3", 2, 1.5),
    "GdO": ("Gd2O3", 2, 0.5),
    # Premise: E2O3 supplies two E and three O atoms. The monoxide leaves
    # one O atom per parent for 1/2 O2; the element leaves 3/2 O2. Coefficients
    # are mol/mol parent and independently balance both atom counts.
    "Tb": ("Tb2O3", 2, 1.5),
    "TbO": ("Tb2O3", 2, 0.5),
    "Dy": ("Dy2O3", 2, 1.5),
    "DyO": ("Dy2O3", 2, 0.5),
    "Ho": ("Ho2O3", 2, 1.5),
    "HoO": ("Ho2O3", 2, 0.5),
    "Er": ("Er2O3", 2, 1.5),
    "ErO": ("Er2O3", 2, 0.5),
    "Tm": ("Tm2O3", 2, 1.5),
    "TmO": ("Tm2O3", 2, 0.5),
    "Yb": ("Yb2O3", 2, 1.5),
    "YbO": ("Yb2O3", 2, 0.5),
    "Lu": ("Lu2O3", 2, 1.5),
    "LuO": ("Lu2O3", 2, 0.5),
    # Appended halogen families use X2(g) as their gas-parent activity.
    "Br2": ("Br2", 1, 0.0),
    "Br": ("Br2", 0.5, 0.0),
    "I2": ("I2", 1, 0.0),
    "I": ("I2", 0.5, 0.0),
    "NaBr": ("Br2", 0.5, 0.25),
    "(NaBr)2": ("Br2", 1.0, 0.5),
    "KBr": ("Br2", 0.5, 0.25),
    "(KBr)2": ("Br2", 1.0, 0.5),
    "NaI": ("I2", 0.5, 0.25),
    "(NaI)2": ("I2", 1.0, 0.5),
    "KI": ("I2", 0.5, 0.25),
    "(KI)2": ("I2", 1.0, 0.5),
    "Cl2": ("Cl2", 1, 0.0),
    "Cl": ("Cl2", 0.5, 0.0),
    "NaCl": ("Cl2", 0.5, 0.25),
    "(NaCl)2": ("Cl2", 1.0, 0.5),
    "KCl": ("Cl2", 0.5, 0.25),
    "(KCl)2": ("Cl2", 1.0, 0.5),
    "F2": ("F2", 1, 0.0),
    "F": ("F2", 0.5, 0.0),
    "NaF": ("F2", 0.5, 0.25),
    "(NaF)2": ("F2", 1.0, 0.5),
    "KF": ("F2", 0.5, 0.25),
    "(KF)2": ("F2", 1.0, 0.5),
    "HCl": ("H2", 0.5, 0.0),
    "HF": ("H2", 0.5, 0.0),
    "HBr": ("H2", 0.5, 0.0),
    "HI": ("H2", 0.5, 0.0),
    "H2": ("H2", 1, 0.0),
    "H": ("H2", 0.5, 0.0),
    "OH": ("H2", 0.5, 0.5),
    "H2O": ("H2", 1, 0.5),
    "CO": ("C", 1, -0.5),
    "CO2": ("C", 1, -1.0),
    "N2": ("N2", 1, 0.0),
    "N": ("N2", 0.5, 0.0),
    "NO": ("N2", 0.5, 0.5),
    "NO2": ("N2", 0.5, 1.0),
    "Hg": ("Hg", 1.0, 0.0),
    "Au": ("Au", 1.0, 0.0),
    "Pd": ("Pd", 1.0, 0.0),
    "Pt": ("Pt", 1.0, 0.0),
    "Ru": ("Ru", 1.0, 0.0),
    "Rh": ("Rh", 1.0, 0.0),
    "Ir": ("Ir", 1.0, 0.0),
    "PtO2": ("Pt", 1.0, -1.0),
}

# Append oxide + halogen reactions after every pre-existing channel. The map
# records each additional oxide reactant and the product-side O2 coefficient.
_HALIDE_REACTIONS: dict[str, tuple[str, float, float]] = {
    "BaBr": ("Br2", 0.5, 0.0),
    "BaBr2": ("Br2", 1, 0.0),
    "BaCl": ("Cl2", 0.5, 0.0),
    "BaCl2": ("Cl2", 1, 0.0),
    "BaF": ("F2", 0.5, 0.0),
    "BaF2": ("F2", 1, 0.0),
    "BaI": ("I2", 0.5, 0.0),
    "BaI2": ("I2", 1, 0.0),
    "CaBr": ("Br2", 0.5, 0.0),
    "CaBr2": ("Br2", 1, 0.0),
    "CaCl": ("Cl2", 0.5, 0.0),
    "CaCl2": ("Cl2", 1, 0.0),
    "CaF": ("F2", 0.5, 0.0),
    "CaF2": ("F2", 1, 0.0),
    "CaI": ("I2", 0.5, 0.0),
    "CaI2": ("I2", 1, 0.0),
    "MgF": ("F2", 0.5, 0.0),
    "MgF2": ("F2", 1, 0.0),
    "(MgF2)2": ("F2", 2, 0.0),
    "MgCl": ("Cl2", 0.5, 0.0),
    "MgCl2": ("Cl2", 1, 0.0),
    "(MgCl2)2": ("Cl2", 2, 0.0),
    "MgBr": ("Br2", 0.5, 0.0),
    "MgBr2": ("Br2", 1, 0.0),
    "(MgBr2)2": ("Br2", 2, 0.0),
    "MgI": ("I2", 0.5, 0.0),
    "MgI2": ("I2", 1, 0.0),
    "SrBr": ("Br2", 0.5, 0.0),
    "SrBr2": ("Br2", 1, 0.0),
    "SrCl": ("Cl2", 0.5, 0.0),
    "SrCl2": ("Cl2", 1, 0.0),
    "SrF": ("F2", 0.5, 0.0),
    "SrF2": ("F2", 1, 0.0),
    "SrI": ("I2", 0.5, 0.0),
    "SrI2": ("I2", 1, 0.0),
    "LiF": ("F2", 0.5, 0.0),
    "(LiF)2": ("F2", 1, 0.0),
    "LiCl": ("Cl2", 0.5, 0.0),
    "(LiCl)2": ("Cl2", 1, 0.0),
    "LiBr": ("Br2", 0.5, 0.0),
    "(LiBr)2": ("Br2", 1, 0.0),
    "LiI": ("I2", 0.5, 0.0),
    "(LiI)2": ("I2", 1, 0.0),
    "RbF": ("F2", 0.5, 0.0),
    "(RbF)2": ("F2", 1, 0.0),
    "RbCl": ("Cl2", 0.5, 0.0),
    "(RbCl)2": ("Cl2", 1, 0.0),
    "RbBr": ("Br2", 0.5, 0.0),
    "(RbBr)2": ("Br2", 1, 0.0),
    "RbI": ("I2", 0.5, 0.0),
    "(RbI)2": ("I2", 1, 0.0),
    "CsF": ("F2", 0.5, 0.0),
    "(CsF)2": ("F2", 1, 0.0),
    "CsCl": ("Cl2", 0.5, 0.0),
    "(CsCl)2": ("Cl2", 1, 0.0),
    "CsBr": ("Br2", 0.5, 0.0),
    "(CsBr)2": ("Br2", 1, 0.0),
    "CsI": ("I2", 0.5, 0.0),
    "(CsI)2": ("I2", 1, 0.0),
}
_SF04_REACTIONS.update(_HALIDE_REACTIONS)
_SF04_REACTIONS.update(
    {
        "Os": ("Os", 1.0, 0.0),
        "Re": ("Re", 1.0, 0.0),
        # Per Re atom: Re(cr) + 7/4 O2(g) = 1/2 Re2O7(g).
        "Re2O7": ("Re", 0.5, -1.75),
    }
)
_OPT_IN_GAS_REACTIONS: dict[str, tuple[str, float, float]] = {
    "Si2O2": ("SiO2", 0.5, 0.5),
    "AlSiO": ("Al2O3", 0.5, 1.25),
}
_GAS_REACTIONS = {**_SF04_REACTIONS, **_OPT_IN_GAS_REACTIONS}


# Parent activity keys omit phase suffixes. A gas-phase parent's G° is read
# from the JANAF gas table; condensed parent rows use their resolved phase.
_GAS_PHASE_PARENT_ROWS = {
    "S2": "S2(g)", "Br2": "Br2(g)", "I2": "I2(g)",
    "Cl2": "Cl2(g)", "F2": "F2(g)", "H2": "H2(g)", "N2": "N2(g)",
}
_CONDENSED_PARENT_ROWS = {
    "C": "C(cr)", "Hg": "Hg(l)", "Os": "Os(cr)", "Re": "Re(cr)"
}
# Parents whose stable condensed reference changes phase inside the runtime
# domain. The tuple is (transition K, crystal row, liquid row); below the
# marker the crystal is selected, and at/above it the liquid is selected.
# Keep the phase rule beside the condensed-parent registry so new metal
# parents use the same selection path as existing condensed references.
_CONDENSED_PARENT_PHASE_ROWS: dict[str, tuple[float, str, str]] = {
    "Au": (1337.0, "Au(cr)", "Au(l)"),
    "Pd": (1827.0, "Pd(cr)", "Pd(l)"),
    "Pt": (2042.0, "Pt(cr)", "Pt(l)"),
    "Ru": (2607.0, "Ru(cr)", "Ru(l)"),
    "Rh": (2237.0, "Rh(cr)", "Rh(l)"),
    "Ir": (2720.0, "Ir(cr)", "Ir(l)"),
}
_SIDE_REACTION_OXIDES = {
    "NaBr": ("Na2O", 0.5, 0.25),
    "(NaBr)2": ("Na2O", 1.0, 0.5),
    "KBr": ("K2O", 0.5, 0.25),
    "(KBr)2": ("K2O", 1.0, 0.5),
    "NaI": ("Na2O", 0.5, 0.25),
    "(NaI)2": ("Na2O", 1.0, 0.5),
    "KI": ("K2O", 0.5, 0.25),
    "(KI)2": ("K2O", 1.0, 0.5),
    "NaCl": ("Na2O", 0.5, 0.25),
    "(NaCl)2": ("Na2O", 1.0, 0.5),
    "KCl": ("K2O", 0.5, 0.25),
    "(KCl)2": ("K2O", 1.0, 0.5),
    "NaF": ("Na2O", 0.5, 0.25),
    "(NaF)2": ("Na2O", 1.0, 0.5),
    "KF": ("K2O", 0.5, 0.25),
    "(KF)2": ("K2O", 1.0, 0.5),
    # Each oxide parent in this table contains one O atom, so explicit oxygen
    # demand equals n_oxide. MO supplies one O per M2+; M2O supplies one O
    # per two M+ ions. With one product gas, the fugacity
    # exponent is -n_O2, giving matching signs and a monotone root.
    "BaBr": ("BaO", 1, 0.5),
    "BaBr2": ("BaO", 1, 0.5),
    "BaCl": ("BaO", 1, 0.5),
    "BaCl2": ("BaO", 1, 0.5),
    "BaF": ("BaO", 1, 0.5),
    "BaF2": ("BaO", 1, 0.5),
    "BaI": ("BaO", 1, 0.5),
    "BaI2": ("BaO", 1, 0.5),
    "CaBr": ("CaO", 1, 0.5),
    "CaBr2": ("CaO", 1, 0.5),
    "CaCl": ("CaO", 1, 0.5),
    "CaCl2": ("CaO", 1, 0.5),
    "CaF": ("CaO", 1, 0.5),
    "CaF2": ("CaO", 1, 0.5),
    "CaI": ("CaO", 1, 0.5),
    "CaI2": ("CaO", 1, 0.5),
    "MgF": ("MgO", 1, 0.5),
    "MgF2": ("MgO", 1, 0.5),
    "(MgF2)2": ("MgO", 2, 1),
    "MgCl": ("MgO", 1, 0.5),
    "MgCl2": ("MgO", 1, 0.5),
    "(MgCl2)2": ("MgO", 2, 1),
    "MgBr": ("MgO", 1, 0.5),
    "MgBr2": ("MgO", 1, 0.5),
    "(MgBr2)2": ("MgO", 2, 1),
    "MgI": ("MgO", 1, 0.5),
    "MgI2": ("MgO", 1, 0.5),
    "SrBr": ("SrO", 1, 0.5),
    "SrBr2": ("SrO", 1, 0.5),
    "SrCl": ("SrO", 1, 0.5),
    "SrCl2": ("SrO", 1, 0.5),
    "SrF": ("SrO", 1, 0.5),
    "SrF2": ("SrO", 1, 0.5),
    "SrI": ("SrO", 1, 0.5),
    "SrI2": ("SrO", 1, 0.5),
    "LiF": ("Li2O", 0.5, 0.25),
    "(LiF)2": ("Li2O", 1, 0.5),
    "LiCl": ("Li2O", 0.5, 0.25),
    "(LiCl)2": ("Li2O", 1, 0.5),
    "LiBr": ("Li2O", 0.5, 0.25),
    "(LiBr)2": ("Li2O", 1, 0.5),
    "LiI": ("Li2O", 0.5, 0.25),
    "(LiI)2": ("Li2O", 1, 0.5),
    "RbF": ("Rb2O", 0.5, 0.25),
    "(RbF)2": ("Rb2O", 1, 0.5),
    "RbCl": ("Rb2O", 0.5, 0.25),
    "(RbCl)2": ("Rb2O", 1, 0.5),
    "RbBr": ("Rb2O", 0.5, 0.25),
    "(RbBr)2": ("Rb2O", 1, 0.5),
    "RbI": ("Rb2O", 0.5, 0.25),
    "(RbI)2": ("Rb2O", 1, 0.5),
    "CsF": ("Cs2O", 0.5, 0.25),
    "(CsF)2": ("Cs2O", 1, 0.5),
    "CsCl": ("Cs2O", 0.5, 0.25),
    "(CsCl)2": ("Cs2O", 1, 0.5),
    "CsBr": ("Cs2O", 0.5, 0.25),
    "(CsBr)2": ("Cs2O", 1, 0.5),
    "CsI": ("Cs2O", 0.5, 0.25),
    "(CsI)2": ("Cs2O", 1, 0.5),
    # 1/2 Al2O3(l) + SiO2(l) = AlSiO(g) + 5/4 O2(g).
    "AlSiO": ("SiO2", 1, 1.25),
}
_HYDROGEN_HALIDE_PARENTS = {
    "HCl": "Cl2", "HF": "F2", "HBr": "Br2", "HI": "I2",
}
_MIXED_GAS_REACTION_SIDE_PARENTS = {"PS": ("S2", 1.0)}


# These reactions belong to the opt-in oxide-molecule table and are available
# only when that table is explicitly selected.
_OPT_IN_GAS_TABLE_CHANNELS = frozenset(_OPT_IN_GAS_REACTIONS)
IMCC_GAS_CHANNEL_SPECIES = tuple(_SF04_REACTIONS)

# Channels that a default evaluate_gas call includes only when the active
# datapack carries their gas row and their parent's standard-state row. The legacy
# tables selected by OPENIMCC_VAPOROCK_ROOT have Ti gas rows but no TiO2(l)
# row. Optional channels
# stay absent from a default call until an active pack supplies the parent
# activity and both table rows. Original SF04 channels stay strict: a table
# missing one of their rows is broken and the default call keeps refusing on it
# rather than silently omitting it.
# The Na2O and K2O channels use the optional rule for alternate tables that
# predate their gas rows.
_DATAPACK_OPTIONAL_CHANNELS = frozenset(
    {
        "Na2O",
        "K2O",
        "Ti",
        "TiO",
        "TiO2",
        "Al2",
        "Si2",
        "Si3",
        "Si2O2",
        "AlSiO",
        "Cr",
        "CrO",
        "CrO2",
        "CrO3",
        "Mo", "MoO", "MoO2", "MoO3",
        "(MoO3)2", "(MoO3)3", "(MoO3)4", "(MoO3)5",
        "W", "WO", "WO2", "WO3",
        "(WO3)2", "(WO3)3", "(WO3)4", "(WO3)5", "W3O8",
        "Ba", "BaO", "Sr", "SrO", "Zr", "ZrO", "ZrO2",
        "V",
        "VO",
        *_HALIDE_REACTIONS,
        "VO2",
        "Nb",
        "NbO",
        "NbO2",
        "Ta",
        "TaO",
        "TaO2",
        "Be",
        "BeO",
        "Be2O",
        "(BeO)2",
        "(BeO)3",
        "(BeO)4",
        "Be2",
        "Tl",
        "Tl2O",
        "Mn",
        "MnO",
        "Ni",
        "NiO",
        "Co",
        "CoO",
        "Zn",
        "ZnO",
        "Cd",
        "CdO",
        "Bi",
        "Bi2",
        "BiO",
        "Te",
        "Te2",
        "TeO",
        "TeO2",
        "Se",
        "Se2",
        "SeO",
        "SeO2",
        "As",
        "As2",
        "As4",
        "As4O6",
        "Sb",
        "Sb2",
        "Sb4",
        "SbO",
        "Sb4O6",
        "Ag",
        "P",
        "P2",
        "P4",
        "PO",
        "PO2",
        "P4O6",
        "P4O10",
        "PS",
        "S",
        "S2",
        "S3",
        "S4",
        "S5",
        "S6",
        "S7",
        "S8",
        "SO",
        "SO2",
        "SO3",
        "SSO",
        "Li",
        "LiO",
        "Li2O",
        "Li2O2",
        "Rb",
        "RbO",
        "Rb2O",
        "Pb",
        "PbO",
        "PbO2",
        "Ga",
        "GaO",
        "Ga2O",
        "Ge",
        "GeO",
        "GeO2",
        "B",
        "BO",
        "BO2",
        "B2O",
        "B2O2",
        "B2O3",
        "In",
        "InO",
        "In2O",
        "Cs",
        "CsO",
        "Cs2O",
        "Cu",
        "CuO",
        "Cu2",
        "Sn",
        "SnO",
        "SnO2",
        "Sc", "ScO", "ScO2",
        "U", "UO", "UO2", "UO3",
        "Th", "ThO", "ThO2",
        "Hf",
        "Y", "YO",
        "La", "LaO", "Ce", "CeO", "CeO2", "Pr", "PrO", "Nd", "NdO",
        "Sm", "SmO", "Eu", "EuO", "Gd", "GdO",
        "Tb", "TbO", "Dy", "DyO", "Ho", "HoO", "Er", "ErO",
        "Tm", "TmO", "Yb", "YbO", "Lu", "LuO",
        "Br2", "Br", "I2", "I", "NaBr", "(NaBr)2", "KBr", "(KBr)2",
        "NaI", "(NaI)2", "KI", "(KI)2",
        "Cl2", "Cl", "NaCl", "(NaCl)2", "KCl", "(KCl)2",
        "F2", "F", "NaF", "(NaF)2", "KF", "(KF)2",
        "BaBr",
        "BaBr2",
        "BaCl",
        "BaCl2",
        "BaF",
        "BaF2",
        "BaI",
        "BaI2",
        "CaBr",
        "CaBr2",
        "CaCl",
        "CaCl2",
        "CaF",
        "CaF2",
        "CaI",
        "CaI2",
        "MgF",
        "MgF2",
        "(MgF2)2",
        "MgCl",
        "MgCl2",
        "MgBr",
        "MgBr2",
        "(MgBr2)2",
        "MgI",
        "MgI2",
        "SrBr",
        "SrBr2",
        "SrCl",
        "SrCl2",
        "SrF",
        "SrF2",
        "SrI",
        "SrI2",
        "LiF",
        "(LiF)2",
        "LiCl",
        "(LiCl)2",
        "LiBr",
        "(LiBr)2",
        "LiI",
        "(LiI)2",
        "RbF",
        "(RbF)2",
        "RbCl",
        "(RbCl)2",
        "RbBr",
        "(RbBr)2",
        "RbI",
        "(RbI)2",
        "CsF",
        "(CsF)2",
        "CsCl",
        "(CsCl)2",
        "CsBr",
        "(CsBr)2",
        "CsI",
        "(CsI)2",
        "HCl", "HF", "HBr", "HI", "H2", "H", "OH", "H2O",
        "CO", "CO2", "N2", "N", "NO", "NO2",
        "Hg",
        "Au",
        "Pd",
        "Pt",
        "Ru",
        "Rh",
        "Ir",
        "PtO2",
    }
)

_REACTION_PARENT_OXIDES = frozenset(
    reaction[0] for reaction in _GAS_REACTIONS.values() if reaction[0]
)


# These authority labels mirror the row-level classes in PROVENANCE.yaml. A
# reaction is only as authoritative as its least-authoritative input row, so a
# potassium channel inherits the K2O(l) estimated-systematic class while the
# other retained channels retain their source row classes. The Na2O/K2O gas
# rows are NASA/Gurvich fits; MnO and CoO(g) use published IVTAN tables.
_GAS_PROVENANCE_AUTHORITY = {
    species: "janaf_fitted"
    for species in (*IMCC_GAS_CHANNEL_SPECIES, "Mn", "Ni", "Co")
    if species not in {"NiO", "CoO"}
}

# Source uncertainty bands from the packaged thermochemistry provenance. The
# SiO band is printed as ±8.4 kJ/mol and is not a 1σ value, so consumers keep
# it as a systematic interval rather than a random standard deviation.
_GAS_FORMATION_ENTHALPY_BANDS_J_MOL = {
    "SiO": (8400.0, "janaf_o012_sio_formation_enthalpy"),
}
_GAS_PROVENANCE_AUTHORITY.update(
    {"Si2O2": "published_fitted", "AlSiO": "published_fitted"}
)
_GAS_PROVENANCE_AUTHORITY.update(
    {
        species: "janaf_fitted"
        for species in (
            "AlBr", "AlCl", "AlCl3", "AlF", "AlH", "AlI", "Ar", "B10H14",
            "B2", "B2H6", "B3N3H6", "B5H9", "BBr", "BBr3", "BCl", "BCl3",
            "BF", "BF3", "BH", "BN", "BS", "BeC2", "BeCl", "BeF",
            "BeH", "BrCl", "BrF", "BrF3", "BrF5", "C", "C2", "C2N2",
            "C3O2", "CBr4", "CCl", "CCl4", "CF", "CF4", "CH", "CH4",
            "CN", "CNBr", "CNCl", "CNF", "CNI", "COCl2", "COClF", "COF2",
            "COS", "CP", "CS", "CS2", "Cl2O", "ClF", "ClF3", "ClO2",
            "ClO3F", "Cs2", "CuCl", "CuF", "D", "D2O", "D2S", "DCl",
            "DClO", "DF", "DO", "DS", "F2O", "Fe2Cl6", "FeCl", "FeCl2",
            "FeCl3", "H2O2", "H2S", "HCN", "HClO", "HD", "HDO", "HNCO",
            "HNO3", "HS", "He", "HgBr", "HgBr2", "HgCl", "HgCl2", "HgF",
            "HgF2", "HgH", "HgI", "HgI2", "HgO", "IBr", "ICl", "IF",
            "IF5", "IF7", "KH", "Kr", "Li2", "LiH", "MgH", "MoF6",
            "N2O", "N2O4", "N2O5", "ND", "ND3", "NF3", "NH", "NH3",
            "NO2Cl", "NOBr", "NOCl", "NOF", "NOI", "NS", "NaH", "Ne",
            "Ni(CO)4", "O3", "PBr3", "PCl3", "PCl5", "PF3", "PH", "PH3",
            "PN", "POBr3", "POCl3", "POF3", "PSBr3", "PSCl3", "PSF3", "Pb2",
            "PbBr", "PbCl", "PbCl4", "PbF", "PbH", "PbI", "PbS", "Rb2",
            "Rn", "S2Cl2", "SCl2", "SF6", "SO2Cl2", "SO2F2", "SOF2", "SiBr",
            "SiBr4", "SiCl", "SiCl2", "SiCl4", "SiF", "SiF4", "SiH", "SiH4",
            "SiI4", "SiN", "SiS", "TiBr4", "TiCl4", "TiF4", "TiI4", "WF6",
            "Xe", "ZrBr4", "ZrCl4", "ZrF4", "ZrI4",
        )
    }
)
_GAS_PROVENANCE_AUTHORITY["Hg"] = "published_fitted"
_GAS_PROVENANCE_AUTHORITY["Au"] = "published_fitted"
_GAS_PROVENANCE_AUTHORITY["Pd"] = "published_fitted"
_GAS_PROVENANCE_AUTHORITY.update(
    {
        species: "published_fitted"
        for species in ("Pt", "PtO2", "Ru", "Rh", "Ir", "Os", "Re", "Re2O7")
    }
)
_GAS_PROVENANCE_AUTHORITY.update(
    {
        "(MoO3)2": "nasa_glenn_fitted",
        "(MoO3)3": "nasa_glenn_fitted",
        "(MoO3)4": "nasa_glenn_fitted",
        "(MoO3)5": "nasa_glenn_fitted",
        "(WO3)2": "janaf_fitted",
        "(WO3)3": "janaf_fitted",
        "(WO3)4": "janaf_fitted",
        "(WO3)5": "nasa_glenn_fitted",
        "Na2O": "nasa_glenn_fitted",
        "K2O": "nasa_glenn_fitted",
        "NaI": "nasa_glenn_fitted",
        "(NaI)2": "nasa_glenn_fitted",
        "RbF": "nasa_glenn_fitted",
        "(RbF)2": "nasa_glenn_fitted",
        "RbCl": "nasa_glenn_fitted",
        "(RbCl)2": "nasa_glenn_fitted",
        "RbBr": "nasa_glenn_fitted",
        "(RbBr)2": "nasa_glenn_fitted",
        "RbI": "nasa_glenn_fitted",
        "(RbI)2": "nasa_glenn_fitted",
        "CsBr": "nasa_glenn_fitted",
        "(CsBr)2": "nasa_glenn_fitted",
        "CsI": "nasa_glenn_fitted",
        "(CsI)2": "nasa_glenn_fitted",
        "RbO": "nasa_glenn_fitted",
        "Rb2O": "nasa_glenn_fitted",
        "Be": "nasa_glenn_fitted",
        "BeO": "nasa_glenn_fitted",
        "Be2O": "nasa_glenn_fitted",
        "(BeO)2": "nasa_glenn_fitted",
        "(BeO)3": "nasa_glenn_fitted",
        "(BeO)4": "nasa_glenn_fitted",
        "Be2": "nasa_glenn_fitted",
        "Tl": "published_fitted",
        "Tl2O": "published_fitted",
        "PbO2": "nasa_glenn_fitted",
        "BO-": "nasa_glenn_fitted",
        "GaO": "nasa_glenn_fitted",
        "Ga2O": "nasa_glenn_fitted",
        "Ge": "nasa_glenn_fitted",
        "GeO": "nasa_glenn_fitted",
        "GeO2": "nasa_glenn_fitted",
        "In": "nasa_glenn_fitted",
        "InO": "nasa_glenn_fitted",
        "In2O": "nasa_glenn_fitted",
        "Sn": "nasa_glenn_fitted",
        "SnO": "nasa_glenn_fitted",
        "SnO2": "nasa_glenn_fitted",
        "Cd": "nasa_glenn_fitted",
        "ZnO": "published_fitted",
        "CdO": "published_fitted",
        "Bi": "published_fitted",
        "Bi2": "published_fitted",
        "BiO": "published_fitted",
        "Te": "published_fitted",
        "Te2": "published_fitted",
        "TeO": "published_fitted",
        "TeO2": "published_fitted",
        "Se": "published_fitted",
        "Se2": "published_fitted",
        "SeO": "published_fitted",
        "SeO2": "published_fitted",
        "As": "published_fitted",
        "As2": "published_fitted",
        "As4": "published_fitted",
        "As4O6": "published_fitted",
        "Sb": "published_fitted",
        "Sb2": "published_fitted",
        "Sb4": "published_fitted",
        "SbO": "published_fitted",
        "Sb4O6": "published_fitted",
        "Ag": "nasa_glenn_fitted",
        "MnO": "published_fitted",
        "NiO": "nasa_glenn_fitted",
        "CoO": "published_fitted",
        "Sc": "nasa_glenn_fitted",
        "ScO": "nasa_glenn_fitted",
        "ScO2": "nasa_glenn_fitted",
        "U": "nasa_glenn_fitted",
        "UO": "nasa_glenn_fitted",
        "UO2": "nasa_glenn_fitted",
        "UO3": "nasa_glenn_fitted",
        "Th": "published_fitted",
        "ThO": "published_fitted",
        "ThO2": "published_fitted",
        "Hf": "janaf_fitted",
        "Y": "published_fitted",
        "YO": "published_fitted",
    }
)
_GAS_PROVENANCE_AUTHORITY.update(
    {
        species: "published_fitted"
        for species in (
            "La", "LaO", "Ce", "CeO", "CeO2", "Pr", "PrO", "Nd", "NdO",
            "Sm", "SmO", "Eu", "EuO", "Gd", "GdO",
            "Tb", "TbO", "Dy", "DyO", "Ho", "HoO", "Er", "ErO",
            "Tm", "TmO", "Yb", "YbO", "Lu", "LuO",
        )
    }
)
_ION_GAS_SPECIES = (
    "Na+", "K+", "Ca+", "e-",
    "Al+", "Fe+", "Mg+", "Si+", "Ti+", "Cr+",
    "Na-", "K-", "O-", "Al-", "Fe-", "Si-", "Ti-", "O2-", "AlO-", "AlO2-", "KO-", "NaO-",
    "Cr-", "V-", "Nb-", "Li-", "LiO-", "Rb-", "Pb-",
    "Li+", "Rb+", "Pb+", "Hf+", "Hf-", "Th+",
    "Ga+", "Ge+", "B+", "Ga-", "B-", "BO-", "BO2-",
    "Cs-", "Cu-", "Cs+", "Sn+", "Cs2O+",
    "Zn+", "Zn-", "Cd+", "Bi+",
    "Mn+", "Ni+", "Ni-", "Co+", "Co-", "Ag+", "Ag-", "Mo+", "Mo-", "W+", "W-",
    "Ba+", "Sr+", "Zr+", "Zr-", "Sc+",
    "Hg+", "Au+", "Au-", "Pd+", "Pt+", "Pt-",
    "La+", "Ce+", "Pr+", "Nd+", "Sm+", "Eu+", "Gd+", "Tb+", "Dy+",
    "Ho+", "Er+", "Tm+", "Yb+", "Lu+", "Y+", "U+", "Ru+", "Rh+", "Ir+",
)
_GAS_PROVENANCE_AUTHORITY.update(
    {
        species: (
            "nasa_glenn_fitted"
            if species in {"Sn+", "Cs2O+"}
            else "janaf_fitted_ionisation"
        )
        for species in _ION_GAS_SPECIES
    }
)
_GAS_PROVENANCE_AUTHORITY.update(
    {
        species: "published_fitted_ionisation"
        for species in ("Th+", "Au+", "Au-", "Pd+", "Pt+", "Pt-")
    }
)
_NASA_ION_GAS_SPECIES = frozenset({"Ge+", "BO-"})
_GAS_PROVENANCE_AUTHORITY.update(
    {
        **{
            species: "nasa_glenn_fitted_ionisation"
            for species in (*_NASA_ION_GAS_SPECIES, "Cd+")
        },
        "Bi+": "nist_partition_fitted_ionisation",
        "Ag+": "nasa_glenn_fitted_ionisation",
        "Ag-": "nasa_glenn_fitted_ionisation",
        "Sc+": "nasa_glenn_fitted_ionisation",
        **{
            f"{element}+": "nist_partition_fitted_ionisation"
            for element in (
                "La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd", "Tb",
                "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Y", "U",
                "Ru", "Rh", "Ir",
            )
        },
    }
)
_OXIDE_PROVENANCE_AUTHORITY = {
    "C(cr)": "janaf_fitted",
    "Hg": "published_fitted",
    "Au": "published_fitted",
    "Pd": "published_fitted",
    "Pt(cr)": "published_fitted",
    "Pt": "published_fitted",
    "Ru(cr)": "published_fitted",
    "Ru": "published_fitted",
    "Rh(cr)": "published_fitted",
    "Rh": "published_fitted",
    "Ir(cr)": "published_fitted",
    "Ir": "published_fitted",
    "Os(cr)": "published_fitted",
    "Os": "published_fitted",
    "Re(cr)": "published_fitted",
    "Re": "published_fitted",
    "MnO": "liquid_from_solid_estimate",
    "NiO": "published_fitted",
    "CoO": "published_fitted",
    "P2O5": "published_fitted",
    "MgO": "janaf_fitted",
    "CaO": "janaf_fitted",
    "Al2O3": "janaf_fitted",
    "SiO2": "janaf_fitted",
    "SiO2(cr)": "janaf_fitted",
    "Na2O": "janaf_fitted",
    "K2O": "estimated_systematic",
    "FeO": "primary_measurement_reanchored",
    "TiO2": "janaf_fitted",
    "Cr2O3": "janaf_fitted",
    "V2O3": "janaf_fitted",
    "NbO2": "janaf_fitted",
    "Ta2O5": "janaf_fitted",
    "BeO": "nasa_glenn_fitted",
    "Tl2O": "published_fitted",
    "Li2O": "janaf_fitted",
    "Rb2O": "nasa_glenn_fitted",
    "PbO": "janaf_fitted",
    "BaO": "janaf_fitted",
    "SrO": "janaf_fitted",
    "ZrO2": "janaf_fitted",
    "B2O3": "janaf_fitted",
    "Ga2O3": "nasa_glenn_fitted",
    "GeO2": "nasa_glenn_fitted",
    "In2O3": "nasa_glenn_fitted",
    "Cs2O": "nasa_glenn_fitted",
    "Cu2O": "janaf_fitted",
    "SnO": "nasa_glenn_fitted",
    "ZnO": "liquid_from_solid_estimate",
    "CdO": "liquid_from_solid_estimate",
    "Bi2O3": "published_fitted",
    "TeO2": "published_fitted",
    "SeO2": "liquid_from_solid_estimate",
    "As2O3": "liquid_from_solid_estimate",
    "Sb2O3": "liquid_from_solid_estimate",
    "Ag2O": "liquid_from_solid_estimate",
    "MoO3": "janaf_fitted",
    "WO3": "janaf_fitted",
    "Sc2O3": "nasa_glenn_fitted",
    "UO2": "nasa_glenn_fitted",
    "ThO2": "liquid_from_solid_estimate",
    "HfO2": "liquid_from_solid_estimate",
    "Y2O3": "liquid_from_solid_estimate",
    "La2O3": "published_fitted",
    "Ce2O3": "published_fitted",
    "CeO2": "published_fitted",
    "Pr2O3": "published_fitted",
    "Nd2O3": "published_fitted",
    "Sm2O3": "published_fitted",
    "Eu2O3": "published_fitted",
    "Gd2O3": "published_fitted",
    "Tb2O3": "published_fitted",
    "Dy2O3": "published_fitted",
    "Ho2O3": "published_fitted",
    "Er2O3": "published_fitted",
    "Tm2O3": "published_fitted",
    "Yb2O3": "published_fitted",
    "Lu2O3": "published_fitted",
}
# Mirrors the source table identifiers recorded for packaged rows in
# data/gas/PROVENANCE.yaml. K2O is resolved from the active row because its
# table is K-012 by default and LAM1984 in sf04-published.
_OXIDE_SOURCE_TABLE_IDS = {
    "C": "C-002",
    "Hg": "BU-2586",
    "Au": "BU-0055",
    "Pd": "BU-3111",
    "Pt": "BU-3121",
    "Ru": "P672-Ru-l",
    "Rh": "P672-Rh-l",
    "Ir": "BU-2612",
    "Os": "BURCAT-OS-CR",
    "Re": "P677-Re-cr",
    "P2O5": "Jung-Hudon-2012",
    "Na2O": "Na-013",
    "MgO": "Mg-009",
    "CaO": "Ca-028",
    "Al2O3": "Al-100",
    "SiO2": "O-038",
    "FeO": "DG46-MASSON65",
    "TiO2": "O-044",
    "Cr2O3": "Cr-015",
    "V2O3": "O-063",
    "NbO2": "Nb-013",
    "Ta2O5": "O-078",
    "BeO": "NG-BeO-L-1352",
    "Tl2O": "P672-Tl2O-l",
    "Li2O": "Li-015",
    "MoO3": "Mo-015",
    "WO3": "O-066",
    "Rb2O": "NG-1841",
    "PbO": "O-007",
    "B2O3": "B-096",
    "Ga2O3": "NG-12403",
    "GeO2": "NG-12434",
    "In2O3": "NG-12662",
    "Cs2O": "NG-1842",
    "Cu2O": "Cu-020",
    "SnO": "NG-1848",
    "ZnO": "TSIV-1603",
    "NiO": "TSIV-2026",
    "CoO": "TSIV-1334",
    "CdO": "P672-T102",
    "Bi2O3": "P672-T82",
    "TeO2": "P672-TeO2-l",
    "SeO2": "P672-SeO2",
    "Sc2O3": "NG-1857",
    "UO2": "NG-1977",
    "As2O3": "P672-As2O3",
    "Sb2O3": "P672-Sb2O3-c",
    "Ag2O": "P672-Ag2O-c",
    "ThO2": "P672-ThO2-c",
    "HfO2": "P672-HfO2-c",
    "Y2O3": "P672-Y2O3-c",
    "MnO": "MnO-liquid-construction",
    "La2O3": "Konings-Table88-Tf2577",
    "Ce2O3": "Konings-Table88-Tf2512",
    "CeO2": "Konings-Table88-Tf3083",
    "Pr2O3": "Konings-Table88-Tf2583",
    "Nd2O3": "Konings-Table88-Tf2577",
    "Sm2O3": "Konings-Table88-Tf2613",
    "Eu2O3": "Konings-Table88-Tf2622",
    "Gd2O3": "Konings-Table88-Tf2693",
    "Tb2O3": "Konings-Table88-Tf2682",
    "Dy2O3": "Konings-Table88-Tf2680",
    "Ho2O3": "Konings-Table88-Tf2686",
    "Er2O3": "Konings-Table88-Tf2690",
    "Tm2O3": "Konings-Table88-Tf2682",
    "Yb2O3": "Konings-Table88-Tf2707",
    "Lu2O3": "Konings-Table88-Tf2762",
}
_LAM1987_SOURCE_TABLE_IDS = {
    "MgO": "LH87 Table 2",
    "CaO": "LH87 Table 2",
    "Al2O3": "LH87 Table 2 / Table 3",
    "SiO2": "LH87 Table 2",
    "SiO2(cr)": "LH87 Table 2",
}
_PROVENANCE_AUTHORITY_RANK = {
    "secondary_transcription_unverified_primary": 0,
    "estimated_systematic": 1,
    "lam1984_transcribed": 1,
    "lam1987_transcribed": 1,
    "janaf_transcribed": 2,
    "published_transcribed": 2,
    "primary_measurement_reanchored": 4,
    "janaf_fitted": 3,
    "janaf_fitted_ionisation": 3,
    "nasa_glenn_fitted": 3,
    "nasa_glenn_fitted_ionisation": 3,
    "external_datapack": 2,
    "published_fitted": 2,
    "compilation_assessed": 2,
    "published_fitted_ionisation": 2,
    "liquid_from_solid_estimate": 1,
    "nist_partition_fitted_ionisation": 3,
}


IMCC_SF04_WORKBOOK_GRID_K = (
    1500.0,
    1625.0,
    1750.0,
    1875.0,
    1900.0,
    2000.0,
    2125.0,
    2250.0,
    2375.0,
    2500.0,
)

# No default channel misses the workbook temperature grid. Results using the
# generated supercooled-liquid rows still carry their row-specific notice.
IMCC_GAS_WORKBOOK_EXTRAPOLATION_LABELS: dict[str, str] = {}

IMCC_GAS_WORKBOOK_IN_DOMAIN_SPECIES = (
    "Na",
    "K",
    "Fe",
    "FeO",
    "O",
    "Na2",
    "NaO",
    "K2",
    "KO",
    "Na2O",
    "K2O",
    "O2",
    "Cr",
    "CrO",
    "CrO2",
    "CrO3",
    "Ti",
    "TiO",
    "TiO2",
    "V",
    "VO",
    "VO2",
    "Nb",
    "NbO",
    "NbO2",
    "Mn",
    "MnO",
    "Ni",
    "Co",
    "S",
    "S2",
    "S3",
    "S4",
    "S5",
    "S6",
    "S7",
    "S8",
    "SO",
    "SO2",
    "SO3",
    "SSO",
    "SiO",
    "Mg",
    "MgO",
    "SiO2",
    "AlO",
    "AlO2",
    "Al2O",
    "Al2O2",
    "Al2",
    "Si",
    "Si2",
    "Si3",
    "Al",
    "CaO",
    "Ca",
)

# Closure ledger for species outside the retained channel set. These entries
# still lack a gas G(T) row in the vendored source set or require a model
# convention not present in the layer. Na2O/K2O left this ledger when their
# NASA/Gurvich gas rows joined the package. Mn/Ni/Co have retained optional
# channels activated by caller-supplied parent activities.
IMCC_GAS_NO_JANAF_ROWS: dict[str, str] = {
    "AsO": "needs a temperature-dependent thermochemical function; the NBS Tables provide only a 298.15 K anchor and no evaluated function was located in JANAF, NASA Glenn/CEA, Pankratz 672/677/696, TSIV/IVTAN, NIST WebBook, OECD/NEA, or Burcat",
}

_GAS_IONIZATION_PAIRS = (
    ("Na", "Na+"),
    ("K", "K+"),
    ("Ca", "Ca+"),
    ("Al", "Al+"),
    ("Fe", "Fe+"),
    ("Mg", "Mg+"),
    ("Si", "Si+"),
    ("Ti", "Ti+"),
    ("Cr", "Cr+"),
    ("Li", "Li+"),
    ("Rb", "Rb+"),
    ("Pb", "Pb+"),
    ("Ga", "Ga+"),
    ("Ge", "Ge+"),
    ("B", "B+"),
    ("Cs", "Cs+"),
    ("Sn", "Sn+"),
    ("Cs2O", "Cs2O+"),
    ("Zn", "Zn+"),
    ("Cd", "Cd+"),
    ("Bi", "Bi+"),
    ("Mn", "Mn+"),
    ("Ni", "Ni+"),
    ("Co", "Co+"),
    ("Ag", "Ag+"),
    ("Mo", "Mo+"),
    ("W", "W+"),
    ("Ba", "Ba+"),
    ("Sr", "Sr+"),
    ("Zr", "Zr+"),
    ("Sc", "Sc+"),
    ("Hf", "Hf+"),
    ("Th", "Th+"),
    ("Hg", "Hg+"),
    ("Au", "Au+"),
    ("Pd", "Pd+"),
    ("Pt", "Pt+"),
    ("La", "La+"),
    ("Ce", "Ce+"),
    ("Pr", "Pr+"),
    ("Nd", "Nd+"),
    ("Sm", "Sm+"),
    ("Eu", "Eu+"),
    ("Gd", "Gd+"),
    ("Tb", "Tb+"),
    ("Dy", "Dy+"),
    ("Ho", "Ho+"),
    ("Er", "Er+"),
    ("Tm", "Tm+"),
    ("Yb", "Yb+"),
    ("Lu", "Lu+"),
    ("Y", "Y+"),
    ("U", "U+"),
    ("Ru", "Ru+"),
    ("Rh", "Rh+"),
    ("Ir", "Ir+"),
)
_GAS_ELECTRON_ATTACHMENTS = (
    ("Na", "Na-"),
    ("K", "K-"),
    ("O", "O-"),
    ("Al", "Al-"),
    ("Fe", "Fe-"),
    ("Si", "Si-"),
    ("Ti", "Ti-"),
    ("O2", "O2-"),
    ("AlO", "AlO-"),
    ("AlO2", "AlO2-"),
    ("KO", "KO-"),
    ("NaO", "NaO-"),
    ("Cr", "Cr-"),
    ("V", "V-"),
    ("Nb", "Nb-"),
    ("Li", "Li-"),
    ("LiO", "LiO-"),
    ("Rb", "Rb-"),
    ("Pb", "Pb-"),
    ("Ga", "Ga-"),
    ("B", "B-"),
    ("BO", "BO-"),
    ("BO2", "BO2-"),
    ("Cs", "Cs-"),
    ("Cu", "Cu-"),
    ("Zn", "Zn-"),
    ("Ag", "Ag-"),
    ("Mo", "Mo-"),
    ("W", "W-"),
    ("Zr", "Zr-"),
    ("Ni", "Ni-"),
    ("Co", "Co-"),
    ("Hf", "Hf-"),
    ("Au", "Au-"),
    ("Pt", "Pt-"),
)


_ION_PROVENANCE_CLASS = "janaf_fitted_ionisation"

IMCC_GAS_INCOMPLETE_PARENT_SPECIES: dict[str, str] = {}

IMCC_GAS_UNAVAILABLE_SPECIES = {
    **IMCC_GAS_NO_JANAF_ROWS,
    **IMCC_GAS_INCOMPLETE_PARENT_SPECIES,
}

IMCC_PARENT_OXIDES = (
    "SiO2",
    "MgO",
    "FeO",
    "CaO",
    "Al2O3",
    "TiO2",
    "Na2O",
    "K2O",
)

# The default major parents cover 1200-3000 K using labelled continuations
# below their fits. Added low-temperature gas intervals close the lower C4 gaps
# for Si, Al, Ti, V and Nb; Mg and Ca also have full C4 coverage.
ELEMENT_STATUS: dict[str, dict[str, object]] = {   'O': {   'status': 'input (fO2 pinned)',
             'criteria': {'C1': False, 'C2': True, 'C3': False, 'C4': False},
             'validation': 'unvalidated',
             'reason': 'O is input (fO2 pinned), so C1, C3 and C4 do not apply.',
             'c2_candidates': ()},
    'P': {   'status': 'gas-complete-melt-pending',
             'criteria': {'C1': False, 'C2': True, 'C3': False, 'C4': True},
             'validation': 'unvalidated',
             'reason': 'Jung and Hudon (2012) supply the assessed P2O5(l) reaction function, fitted '
                       'here to JANAF\'s 1-bar P2(g)/O2(g) references over 1200-3000 K. JANAF P, P2, '
                       'P4, PO, PO2, P4O6, P4O10, and PS(g) channels are available; PS also uses '
                       'caller-supplied a(S2). The default solver does not compute phosphorus melt '
                       'activity; the opt-in dilute-solute P2O5 extension does. C1 stays no because '
                       'that extension is opt-in and unvalidated. sp_extension P2O5 melt activity '
                       'uses half-P4O10(cr), a different '
                       'reference from this liquid standard.',
             'c3_ion_bound': {   'status': 'not computed',
                                 'reason': 'not computed: ionized phosphorus channels are outside '
                                           'this neutral gas-only change'},
             'c2_candidates': (   ('O-004', 'PO'),
                                  ('O-032', 'PO2'),
                                  ('O-087', 'P4O6'),
                                  ('O-095', 'P4O10'))},
    'S': {   'status': 'gas-complete-melt-pending',
             'criteria': {'C1': False, 'C2': True, 'C3': False, 'C4': True},
             'validation': 'unvalidated',
             'reason': 'JANAF sulfur gas rows and the S2(g) parent cover 500-3000 K; callers '
                       'supply a(S2)=f(S2)/p° on the 1-bar gas reference. OpenIMCC provides no '
                       'pyrolysis-temperature sulfur melt activity model.',
             'c3_ion_bound': {   'status': 'not computed',
                                 'reason': 'not computed: ionized sulfur channels are outside this '
                                           'neutral gas-only change'},
             'c2_candidates': (   ('O-010', 'SO'),
                                  ('O-034', 'SO2'),
                                  ('O-058', 'SO3'),
                                  ('O-011', 'SSO'))},
    'Si': {   'status': 'complete',
              'criteria': {'C1': True, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'validated',
              'reason': 'The JANAF SiO2(l) parent covers 1200-3000 K with a labelled continuation '
                        'below 1800 K; Si2(g) and Si3(g) now cover the 1200-1500 K interval; joint '
                        'C3 closure-screen maximum 5.751e-14 at 2800 K and fO2=1e-4 '
                        'within the <=1-bar neutral-pressure domain; unmodeled positive molecular '
                        'ions and thermal electrons from walls or other sources remain outside the '
                        'estimate.',
              'c2_candidates': (('O-012', 'SiO'), ('O-040', 'SiO2')),
              'c3_ion_bound': {   'max_ratio': 5.751418163355344e-14,
                                  'isolated_bound': 635.7763242249316,
                                  'temperature_K': 2800.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 4.084347446935807e-06,
                                  'element_total_pressure_bar': 0.3279038790674117,
                                  'joint_ion_pressure_bar': 1.8859123259029857e-14,
                                  'electron_pressure_bar': 8.131918297556063e-05,
                                  'K_ion': 3.754843374576903e-13,
                                  'parent_oxide': 'SiO2',
                                  'source_tables': {   'cation': 'Si-006',
                                                       'neutral': 'Si-005',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Si-006': '6d81642518890fb4c67840b3bb103582ad037e800e312cd2fb5cf227cb7ffd58',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'openimcc-janaf-vendor/1.0'}},
    'Mg': {   'status': 'complete',
              'criteria': {'C1': True, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'The JANAF MgO(l) row and Mg gas rows cover 1200-3000 K, including a '
                        'labelled parent continuation below 2200 K; joint C3 closure-screen '
                        'maximum 1.154e-07 at 2800 K and fO2=1e-4 within the <=1-bar '
                        'neutral-pressure domain; unmodeled positive molecular ions and thermal '
                        'electrons from walls or other sources remain outside the estimate.',
              'c2_candidates': (('Mg-011', 'MgO'),),
              'c3_ion_bound': {   'max_ratio': 1.1586699317439662e-07,
                                  'isolated_bound': 7.252407205236703e-05,
                                  'temperature_K': 2800.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 0.00181649489678667,
                                  'element_total_pressure_bar': 0.0018419590980059209,
                                  'joint_ion_pressure_bar': 2.1342226223616978e-10,
                                  'electron_pressure_bar': 8.131918297556063e-05,
                                  'K_ion': 9.55429273406838e-12,
                                  'parent_oxide': 'MgO',
                                  'source_tables': {   'cation': 'Mg-006',
                                                       'neutral': 'Mg-005',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Mg-006': '1525bdbc6926d9fab8c79ee002d1968c4d5597ca446049149886d79119787c3e',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'openimcc-janaf-vendor/1.0'}},
    'Fe': {   'status': 'complete',
              'criteria': {'C1': True, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'FeO and neutral gas rows cover the domain; joint C3 closure-screen '
                        'maximum 3.453e-08 at 2800 K and fO2=1e-4 within the <=1-bar '
                        'neutral-pressure domain; unmodeled positive molecular ions and thermal '
                        'electrons from walls or other sources remain outside the estimate.',
              'c2_candidates': (('Fe-021', 'FeO'),),
              'c3_ion_bound': {   'max_ratio': 3.466796710777515e-08,
                                  'isolated_bound': 9.173417801218811e-06,
                                  'temperature_K': 2800.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 0.03469013387223466,
                                  'element_total_pressure_bar': 0.035921372070209914,
                                  'joint_ion_pressure_bar': 1.2453209453961903e-09,
                                  'electron_pressure_bar': 8.131918297556063e-05,
                                  'K_ion': 2.9192300668238232e-12,
                                  'parent_oxide': 'FeO',
                                  'source_tables': {   'cation': 'Fe-009',
                                                       'neutral': 'Fe-008',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Fe-009': 'd4979c41394748f0ffea48163a8a792e5e4f763989426f6cd4ba198ee3e532ab',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'openimcc-janaf-vendor/1.0'}},
    'Ca': {   'status': 'complete',
              'criteria': {'C1': True, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'The JANAF CaO(l) row and Ca gas rows cover 1200-3000 K, including a '
                        'labelled parent continuation below 2200 K; fitted Ca+ channel maximum '
                        'p(Ca+)/neutral Ca gas 6.519e-05 at 2800 K and fO2=1e-4 within the <=1-bar '
                        'neutral-pressure domain, below the 1e-4 C3 threshold.',
              'c2_candidates': (('Ca-030', 'CaO'),),
              'c3_ion_bound': {   'max_ratio': 6.545116516753366e-05,
                                  'isolated_bound': 12.158492899242367,
                                  'temperature_K': 2800.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 2.264778232371995e-06,
                                  'element_total_pressure_bar': 2.337482675997695e-06,
                                  'joint_ion_pressure_bar': 1.529909647029737e-10,
                                  'electron_pressure_bar': 8.131918297556063e-05,
                                  'K_ion': 5.493297345611885e-09,
                                  'parent_oxide': 'CaO',
                                  'source_tables': {   'cation': 'Ca-007',
                                                       'neutral': 'Ca-006',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Ca-007': 'ddd7d08df4aaf34beeaead89af83e7281f850eb453e859483f16520d61e98724',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'openimcc-janaf-vendor/1.0'}},
    'Al': {   'status': 'gas-partial',
              'criteria': {'C1': True, 'C2': True, 'C3': True, 'C4': False},
              'validation': 'unvalidated',
              'reason': 'The JANAF Al2O3(l) parent covers 1200-3000 K with a labelled continuation '
                        'below 2500 K; Al2(g) now covers the 1200-1500 K interval; AlSiO(g) '
                        'has source-based coverage through 2200 K and is flagged when extrapolated; joint C3 '
                        'closure-screen maximum 4.273e-06 at 2800 K and fO2=1e-4 within the '
                        '<=1-bar neutral-pressure domain; unmodeled positive molecular ions and '
                        'thermal electrons from walls or other sources remain outside the '
                        'estimate.',
              'c2_candidates': (   ('Al-074', 'AlO'),
                                   ('Al-077', 'AlO2'),
                                   ('Al-092', 'Al2O'),
                                   ('Al-094', 'Al2O2')),
              'c3_ion_bound': {   'max_ratio': 4.2893592427988056e-06,
                                  'isolated_bound': 30254.332603706058,
                                  'temperature_K': 2800.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 4.796743677946487e-06,
                                  'element_total_pressure_bar': 1.361630128354986e-05,
                                  'joint_ion_pressure_bar': 5.840520776332784e-11,
                                  'electron_pressure_bar': 8.131918297556063e-05,
                                  'K_ion': 9.90143333834541e-10,
                                  'parent_oxide': 'Al2O3',
                                  'source_tables': {   'cation': 'Al-006',
                                                       'neutral': 'Al-005',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Al-006': '7e4e45bc108863c4baed5ca1bffe6b931a78a050af86d50a2fcbbe7b9251c6dd',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'openimcc-janaf-vendor/1.0'}},
    'Ti': {   'status': 'complete',
              'criteria': {'C1': True, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'A labelled constant-Cp TiO2(l) continuation covers 1200-1500 K below the '
                        'glass branch; Ti(g), TiO(g), and TiO2(g) now cover the lower gas interval; '
                        'joint C3 closure-screen maximum 1.159e-09 at 2300 K and '
                        'fO2=1e-10 within the <=1-bar neutral-pressure domain; unmodeled positive '
                        'molecular ions and thermal electrons from walls or other sources remain '
                        'outside the estimate.',
              'c2_candidates': (('O-022', 'TiO'), ('O-046', 'TiO2')),
              'c3_ion_bound': {   'max_ratio': 1.1666156582137518e-09,
                                  'isolated_bound': 143071725.0540575,
                                  'temperature_K': 2300.0,
                                  'fO2': 1e-10,
                                  'neutral_pressure_bar': 1.2935073554674915e-08,
                                  'element_total_pressure_bar': 8.992727075586376e-07,
                                  'joint_ion_pressure_bar': 1.0491056216421828e-15,
                                  'electron_pressure_bar': 4.936435921736709e-06,
                                  'K_ion': 4.0037210878469924e-13,
                                  'parent_oxide': 'TiO2',
                                  'source_tables': {   'cation': 'Ti-007',
                                                       'neutral': 'Ti-006',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Ti-007': 'ea066f88e882e8f102f5499c5bc6b58ffdeb8a0d9f50295afe60af0236eb5c1e',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'openimcc-janaf-vendor/1.0'}},
    'Na': {   'status': 'complete-except-ions',
              'criteria': {'C1': True, 'C2': True, 'C3': False, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'Na2O(g) intervals cover 500-3000 K and JANAF Na-013 Na2O(l) intervals '
                        'cover 1200-3000 K, including its supercooled-liquid branch; fitted Na+ '
                        'channel maximum p(Na+)/neutral Na gas 9.568e-04 at 2800 K and fO2=1e-4 '
                        'remains above 1e-4; ions are opt-in and omitted from default results.',
              'c2_candidates': (('Na-008', 'NaO'),),
              'c3_ion_bound': {   'max_ratio': 0.0009606048487295785,
                                  'isolated_bound': 0.0009246795237533943,
                                  'temperature_K': 2800.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 0.09147636791694617,
                                  'element_total_pressure_bar': 0.091593050916442,
                                  'joint_ion_pressure_bar': 8.798472882026934e-05,
                                  'electron_pressure_bar': 8.131918297556063e-05,
                                  'K_ion': 7.821524208838987e-08,
                                  'parent_oxide': 'Na2O',
                                  'source_tables': {   'cation': 'Na-006',
                                                       'neutral': 'Na-005',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Na-006': '1324311c226aaef128378768ce75d1f45c15949219359b3388efda2822db1159',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'openimcc-janaf-vendor/1.0'}},
    'K': {   'status': 'complete-except-ions',
             'criteria': {'C1': True, 'C2': True, 'C3': False, 'C4': True},
             'validation': 'validated',
             'reason': 'K2O(g) intervals cover 500-3000 K and K2O(l) covers the C4 domain; fitted '
                       'K+ channel maximum p(K+)/neutral K gas 4.789e-02 at 1200 K and fO2=1e-4 '
                       'remains above 1e-4; ions are opt-in and omitted from default results.',
             'c2_candidates': (('K-008', 'KO'),),
             'c3_ion_bound': {   'max_ratio': 0.0478888444208189,
                                 'isolated_bound': 0.25763804724726724,
                                 'temperature_K': 1200.0,
                                 'fO2': 0.0001,
                                 'neutral_pressure_bar': 7.886384578486423e-16,
                                 'element_total_pressure_bar': 7.911369224223339e-16,
                                 'joint_ion_pressure_bar': 3.788663299344862e-17,
                                 'electron_pressure_bar': 2.0385758000179216e-16,
                                 'K_ion': 9.7934322623952e-18,
                                 'parent_oxide': 'K2O',
                                 'source_tables': {   'cation': 'K-006',
                                                      'neutral': 'K-005',
                                                      'electron': 'D-020'},
                                 'upstream_sha256': {   'K-006': '27cd2083096e8faf6281a319dfb74e27c90ac472a965fb9366cdc43242e963b4',
                                                        'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                 'user_agent': 'openimcc-janaf-vendor/1.0'}},
    'Cr': {   'status': 'gas-complete-melt-pending',
              'criteria': {'C1': False, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'Cr(g) and its neutral oxide channels cover 1200-3000 K, and a labelled '
                        'constant-Cp Cr2O3(l) continuation covers the parent interval; Cr2O3 '
                        'activity is caller-supplied, so melt closure remains pending; joint C3 '
                        'closure-screen maximum 1.099e-06 at 2800 K and fO2=1e-4 within the '
                        '<=1-bar neutral-pressure domain; unmodeled positive molecular ions and '
                        'thermal electrons from walls or other sources remain outside the estimate.',
              'c2_candidates': (('Cr-010', 'CrO'), ('Cr-011', 'CrO2'), ('Cr-012', 'CrO3')),
              'c3_ion_bound': {   'max_ratio': 1.1031143725390193e-06,
                                  'isolated_bound': 0.06758146540897847,
                                  'temperature_K': 2800.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 0.0023340712785132655,
                                  'element_total_pressure_bar': 0.0038602212380423116,
                                  'joint_ion_pressure_bar': 4.258265528864841e-09,
                                  'electron_pressure_bar': 8.131918297556063e-05,
                                  'K_ion': 1.4835822576971673e-10,
                                  'parent_oxide': 'Cr2O3',
                                  'source_tables': {   'cation': 'Cr-006',
                                                       'neutral': 'Cr-005',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Cr-006': '3767ef70fb010220ba12abb9131d157617d5466b8aac2c384734f2acbada8fa3',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'openimcc-janaf-vendor/1.0'},
              'c2_screen_maxima': {   'Cr': {   'max_ratio': 1.0,
                                                'temperature_K': 1400.0,
                                                'fO2': 1e-12,
                                                'dominant': 'Cr'},
                                      'CrO': {   'max_ratio': 1.0,
                                                 'temperature_K': 2100.0,
                                                 'fO2': 1e-06,
                                                 'dominant': 'CrO'},
                                      'CrO2': {   'max_ratio': 1.0,
                                                  'temperature_K': 1200.0,
                                                  'fO2': 1e-12,
                                                  'dominant': 'CrO2'},
                                      'CrO3': {   'max_ratio': 1.0,
                                                  'temperature_K': 1200.0,
                                                  'fO2': 1e-08,
                                                  'dominant': 'CrO3'}}},
    'V': {   'status': 'gas-complete-melt-pending',
             'criteria': {'C1': False, 'C2': True, 'C3': True, 'C4': True},
             'validation': 'unvalidated',
             'reason': 'A labelled constant-Cp V2O3(l) continuation covers 1200-1700 K; V(g), '
                       'VO(g), and VO2(g) now cover the lower gas interval; activity '
                       'is caller-supplied; joint C3 closure-screen maximum 8.075e-09 at 2300 K '
                       'and fO2=1e-10 within the <=1-bar neutral-pressure domain; unmodeled '
                       'positive molecular ions and thermal electrons from walls or other sources '
                       'remain outside the estimate.',
             'c2_candidates': (('O-026', 'VO'), ('O-076', 'VO2')),
              'c3_ion_bound': {   'max_ratio': 8.075439186141633e-09,
                                 'isolated_bound': 244.34435051353705,
                                 'temperature_K': 2300.0,
                                 'fO2': 1e-10,
                                 'neutral_pressure_bar': 3.4351923423806106e-06,
                                 'element_total_pressure_bar': 2.27125875296377e-05,
                                  'joint_ion_pressure_bar': 1.8341411935550805e-13,
                                  'electron_pressure_bar': 4.936435921736709e-06,
                                 'K_ion': 2.635695347157119e-13,
                                 'parent_oxide': 'V2O3',
                                 'source_tables': {   'cation': 'V-006',
                                                      'neutral': 'V-005',
                                                      'electron': 'D-020'},
                                 'upstream_sha256': {   'V-006': 'c37e63246365b3335b5c2efdabf501741249c50357b6514a1a94e96f14ca2e1c',
                                                        'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                 'user_agent': 'openimcc-janaf-vendor/1.0'},
             'c2_screen_maxima': {   'V': {   'max_ratio': 1.0,
                                              'temperature_K': 2200.0,
                                              'fO2': 1e-12,
                                              'dominant': 'V'},
                                     'VO': {   'max_ratio': 1.0,
                                               'temperature_K': 2000.0,
                                               'fO2': 1e-12,
                                               'dominant': 'VO'},
                                     'VO2': {   'max_ratio': 1.0,
                                                'temperature_K': 1200.0,
                                                'fO2': 1e-12,
                                                'dominant': 'VO2'}}},
    'Nb': {   'status': 'gas-complete-melt-pending',
              'criteria': {'C1': False, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'Nb-013 is liquid from 1000 K and its condensate intervals cover 1200-3000 '
                        'K; Nb(g), NbO(g), and NbO2(g) now cover the lower gas interval; '
                        'activity is caller-supplied; joint C3 closure-screen maximum 5.472e-13 at '
                        '2300 K and fO2=1e-10 within the <=1-bar neutral-pressure domain; unmodeled '
                        'positive molecular ions and thermal electrons from walls or other sources '
                        'remain outside the estimate.',
              'c2_candidates': (('Nb-011', 'NbO'), ('Nb-015', 'NbO2')),
              'c3_ion_bound': {   'max_ratio': 5.471967247843897e-13,
                                  'isolated_bound': 3202842466.7393823,
                                  'temperature_K': 2300.0,
                                  'fO2': 1e-10,
                                  'neutral_pressure_bar': 7.762722088387908e-12,
                                  'element_total_pressure_bar': 3.011854169854695e-07,
                                  'joint_ion_pressure_bar': 1.648076737272696e-19,
                                  'electron_pressure_bar': 4.936435921736709e-06,
                                  'K_ion': 1.0480376748024353e-13,
                                  'parent_oxide': 'NbO2',
                                  'source_tables': {   'cation': 'Nb-006',
                                                       'neutral': 'Nb-005',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Nb-006': 'afc5e0d57e2be188eaae3d111ac71adb7df586121c51a0a1c1d67206d9473380',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'openimcc-janaf-vendor/1.0'},
              'c2_screen_maxima': {   'Nb': {   'max_ratio': 0.9601526712104451,
                                                'temperature_K': 3000.0,
                                                'fO2': 1e-12,
                                                'dominant': 'NbO'},
                                      'NbO': {   'max_ratio': 1.0,
                                                 'temperature_K': 2200.0,
                                                 'fO2': 1e-12,
                                                 'dominant': 'NbO'},
                                      'NbO2': {   'max_ratio': 1.0,
                                                  'temperature_K': 1200.0,
                                                  'fO2': 1e-12,
                                                  'dominant': 'NbO2'}}},
    'Li': {   'status': 'gas-complete-melt-pending',
              'criteria': {'C1': False, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'Li2O(l) and neutral Li gas rows cover 1200-3000 K using the printed JANAF '
                        'liquid-branch cells; a(Li2O) is caller-supplied; the joint C3 screen used '
                        'a(Li2O)=1e-3 and reached 4.335e-08 at 2000 K and fO2=1e-4 within the '
                        '<=1-bar neutral-pressure domain; unmodeled positive molecular ions and '
                        'thermal electrons from walls or other sources remain outside the '
                        'estimate.',
              'c2_candidates': (('Li-011', 'LiO'), ('Li-017', 'Li2O'), ('Li-019', 'Li2O2')),
              'c3_ion_bound': {   'max_ratio': 4.3352280218193695e-08,
                                  'isolated_bound': 1.3108056133035962e-06,
                                  'temperature_K': 2000.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 8.799549257542035e-05,
                                  'element_total_pressure_bar': 9.797445398743609e-05,
                                  'joint_ion_pressure_bar': 4.247415983487854e-12,
                                  'electron_pressure_bar': 3.200750919870934e-05,
                                  'K_ion': 9.070786665087108e-17,
                                  'parent_oxide': 'Li2O',
                                  'parent_activity': 0.001,
                                  'source_tables': {   'cation': 'Li-006',
                                                       'neutral': 'Li-005',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Li-006': 'aa03b9472bee061c1d19234bd345ccecd8d9c46e6266f036ed3791b6984f955c',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'neutral-source-vendor/1.0'}},
    'Rb': {   'status': 'gas-complete-melt-pending',
              'criteria': {'C1': False, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'Rb2O(l) and neutral Rb gas rows cover 1200-3000 K; a(Rb2O) is '
                        'caller-supplied; the joint C3 screen used a(Rb2O)=1e-3 and reached '
                        '5.472e-05 at 2000 K and fO2=1e-4 within the <=1-bar neutral-pressure '
                        'domain; unmodeled positive molecular ions and thermal electrons from '
                        'walls or other sources remain outside the estimate.',
              'c2_candidates': (('NG-1329', 'RbO'), ('NG-1352', 'Rb2O')),
              'c3_ion_bound': {   'max_ratio': 5.4723619154054596e-05,
                                  'isolated_bound': 5.984483877676217e-09,
                                  'temperature_K': 2000.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 0.6038298312313632,
                                  'element_total_pressure_bar': 0.6122864465341201,
                                  'joint_ion_pressure_bar': 3.35065303133226e-05,
                                  'electron_pressure_bar': 3.200750919870934e-05,
                                  'K_ion': 2.1625590126102705e-17,
                                  'parent_oxide': 'Rb2O',
                                  'parent_activity': 0.001,
                                  'source_tables': {   'cation': 'Rb-006',
                                                       'neutral': 'Rb-005',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Rb-006': '8a106cf972c8c553591083d28d9371b71e6d12451d69afcc6e7a2e565b31cf0f',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'neutral-source-vendor/1.0'}},
    'Pb': {   'status': 'gas-complete-melt-pending',
              'criteria': {'C1': False, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'PbO(l) and neutral Pb gas rows cover 1200-3000 K; a(PbO) is '
                        'caller-supplied; PbO(l) is the Pb(II) parent because no evaluated PbO2(l) '
                        'parent row was found; the joint C3 screen used a(PbO)=1e-3 and reached '
                        '1.301e-12 at 2000 K and fO2=1e-4 within the <=1-bar neutral-pressure '
                        'domain; unmodeled positive molecular ions and thermal electrons from '
                        'walls or other sources remain outside the estimate.',
              'c2_candidates': (('O-009', 'PbO'), ('NG-1276', 'PbO2')),
              'c3_ion_bound': {   'max_ratio': 1.30057936574058e-12,
                                  'isolated_bound': 2.1364358284992778e-10,
                                  'temperature_K': 2000.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 0.005873793697948581,
                                  'element_total_pressure_bar': 0.006796718061234779,
                                  'joint_ion_pressure_bar': 8.839671265198272e-15,
                                  'electron_pressure_bar': 3.200750919870934e-05,
                                  'K_ion': 2.6810097545132173e-22,
                                  'parent_oxide': 'PbO',
                                  'parent_activity': 0.001,
                                  'source_tables': {   'cation': 'Pb-006',
                                                       'neutral': 'Pb-005',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Pb-006': '74f62dbb997ac98d8822dab2082d7076f483e0d0b411d221a431907e518043f9',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'neutral-source-vendor/1.0'}},
    'Ga': {   'status': 'gas-complete-melt-pending',
              'criteria': {'C1': False, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'Ga2O3(l) uses its NASA liquid card from 2080 K with a labelled '
                        'constant-Cp continuation to 1200 K; GaO(g) and Ga2O(g) are included; '
                        'a(Ga2O3) is caller-supplied; the joint C3 screen used a(Ga2O3)=1e-3 and '
                        'reached 5.443e-07 at 2600 K and fO2=1e-4 within the <=1-bar '
                        'neutral-pressure domain.',
              'c2_candidates': (('NG-5066', 'GaO'), ('NG-5178', 'Ga2O')),
              'c3_ion_bound': {   'max_ratio': 5.464827352943218e-07,
                                  'isolated_bound': 0.0019556067814251966,
                                  'temperature_K': 2600.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 0.06901669135121752,
                                  'element_total_pressure_bar': 0.9111730876016879,
                                  'joint_ion_pressure_bar': 4.979403612391431e-07,
                                  'electron_pressure_bar': 1.772964956813381e-05,
                                  'K_ion': 1.1917341342969695e-10,
                                  'parent_oxide': 'Ga2O3',
                                  'parent_activity': 0.001,
                                  'source_tables': {   'cation': 'Ga-006',
                                                       'neutral': 'Ga-005',
                                                       'electron': 'D-020',
                                                       'anions': ['Ga-007']},
                                  'upstream_sha256': {   'Ga-006': 'c340f61a42cc79773a6dede7a6acd92aa91c2ce2383f97716ab24c69ffcac9b6',
                                                         'Ga-005': '460c1c6f62d2f90ebd727c631597c891f7ffe4aa442998947ea4c45eaf3c9b51',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd',
                                                         'Ga-007': 'bf28d3d3e0813faba6c4bd4e75d2dad96ca60d50d890c31f237170cf1273facd'},
                                  'user_agent': 'neutral-source-vendor/1.0'}},
    'Ge': {   'status': 'gas-complete-melt-pending',
              'criteria': {'C1': False, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'GeO2(l) uses its NASA liquid card from 1388 K with a labelled constant-Cp '
                        'continuation to 1200 K; GeO(g) and GeO2(g) are included; a(GeO2) is '
                        'caller-supplied; the joint C3 screen used a(GeO2)=1e-3 and reached '
                        '3.495e-14 at 2300 K and fO2=1e-4 within the <=1-bar neutral-pressure '
                        'domain.',
              'c2_candidates': (('NG-5331', 'GeO'), ('NG-5339', 'GeO2')),
              'c3_ion_bound': {   'max_ratio': 3.5185590726846686e-14,
                                  'isolated_bound': 3.1175936847503646e-05,
                                  'temperature_K': 2300.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 6.299906093799099e-05,
                                  'element_total_pressure_bar': 0.9117923620819806,
                                  'joint_ion_pressure_bar': 3.208195288008137e-14,
                                  'electron_pressure_bar': 1.0331344666223452e-06,
                                  'K_ion': 5.261184973787174e-16,
                                  'parent_oxide': 'GeO2',
                                  'parent_activity': 0.001,
                                  'source_tables': {   'cation': 'NG-5197',
                                                       'neutral': 'NG-5186',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'NG-5197': 'a93d69f7eb19303878437467b22d46a986ac80723b79d1bd041aa9e312b1f24f',
                                                         'NG-5186': '8999ac1a39bbf761a895d5b383dbb3d6145af8f07ca06d5fe574e3d78a2130eb',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'neutral-source-vendor/1.0'}},
    'B': {   'status': 'gas-partial',
             'criteria': {'C1': False, 'C2': True, 'C3': False, 'C4': True},
             'validation': 'unvalidated',
             'reason': 'JANAF B2O3(l) is fitted from its printed liquid branch after the 723 K '
                       'marker; BO(g), BO2(g), B2O(g), B2O2(g), and B2O3(g) are included; B2(g) '
                       'from JANAF B-083 has a conservative screened share of 3.836e-06; a(B2O3) '
                       'is caller-supplied, so C1 remains pending; B+, B-, BO-, and BO2- are '
                       'included on the opt-in ion path; their joint screen reaches 1.247e-02 '
                       'at 2800 K and fO2=1e-4, above the 1e-4 C3 threshold.',
             'c2_candidates': (   ('B-078', 'BO'),
                                  ('B-079', 'BO2'),
                                  ('B-093', 'B2O'),
                                  ('B-094', 'B2O2'),
                                  ('B-098', 'B2O3')),
             'c3_ion_bound': {   'max_ratio': 0.012465326750121826,
                                 'isolated_bound': 12.62462443412053,
                                 'temperature_K': 2800.0,
                                 'fO2': 0.0001,
                                 'neutral_pressure_bar': 4.930887772848873e-08,
                                 'element_total_pressure_bar': 0.05744465797179012,
                                 'joint_ion_pressure_bar': 0.0007160664316673543,
                                 'electron_pressure_bar': 9.936197465694869e-06,
                                 'K_ion': 5.372147880884125e-14,
                                 'parent_oxide': 'B2O3',
                                 'parent_activity': 0.001,
                                 'source_tables': {   'cation': 'B-006',
                                                      'neutral': 'B-005',
                                                      'electron': 'D-020',
                                                      'anions': ['B-007', 'NG-1074', 'B-080']},
                                 'upstream_sha256': {   'B-006': '9bcc9635f7886aab1b35db7a3e2cebcf626c498107f1939409937093f28ed031',
                                                        'B-005': 'a8bfb752b6ffc96b8a139cfd63c10b96d12afaaa5f8b14d03fca57c25410e154',
                                                        'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd',
                                                        'B-007': 'aaaf2d1ba2c953bd90ce7ae5547403a1be873c53d69d4f12cd9afbee356a808c',
                                                        'NG-1074': '373f73ffc5c9a5b5778e608d3037f71a8866f02fe7b40789afa24a56cebe6b94',
                                                        'B-080': 'fa44f68b4415ca45cb3a8cfd62febcb04ff0c2ca8bd92ddffc4b7b1d90d05947'},
                                 'user_agent': 'neutral-source-vendor/1.0'}},
    'In': {   'status': 'gas-partial',
              'criteria': {'C1': False, 'C2': True, 'C3': False, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'In2O3(l) uses its NASA liquid card from 2186 K with a labelled '
                        'constant-Cp continuation to 1200 K; In(g), InO(g), and In2O(g) are included; '
                        'a(In2O3) is caller-supplied. In+ is declined because its NASA card gives '
                        'Kion/Saha ratios of 1.510e28 at 1500 K and 9.143e16 at 2500 K against '
                        "NIST's 5.78636 eV ionisation energy.",
              'c2_candidates': (('NG-6131', 'InO'), ('NG-6243', 'In2O')),
              'c3_ion_bound': {   'status': 'declined',
                                  'reason': "The NASA In+ card's dfH298 is 6996.425 J/mol versus "
                                            '240700 J/mol for neutral In. Its fitted Kion is '
                                            '5.293e9 at 1500 K and 6.870e6 at 2500 K, while the '
                                            'NIST ground-term Saha values are 3.505e-19 and '
                                            '7.514e-11, respectively; the source card is retained '
                                            'without adjustment and In+ is not emitted.',
                                  'parent_oxide': 'In2O3',
                                  'parent_activity': 0.001,
                                  'ionisation_energy_eV': 5.78636,
                                  'saha_checks': (   {   'temperature_K': 1500.0,
                                                         'fitted_K_ion': 5293385888.0,
                                                         'saha_K_ion': 3.505390251e-19,
                                                         'ratio': 1.510070351e+28},
                                                     {   'temperature_K': 2500.0,
                                                         'fitted_K_ion': 6870174.263,
                                                         'saha_K_ion': 7.514218545e-11,
                                                         'ratio': 9.142899187e+16}),
                                  'source_tables': {   'cation': 'NG-6016',
                                                       'neutral': 'NG-6005',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'NG-6016': '2ca1ace033413d51c8f2bcb88d3c05c37bf39d107b46442b671e5896ca237784',
                                                         'NG-6005': 'a826485a5b317bc65da051086db82c8b15798ceb1ce68bf65319b2abdc08312a',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'neutral-source-vendor/1.0'}},
    'Zn': {   'status': 'gas-complete-melt-pending',
              'criteria': {'C1': False, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'Zn(g), ZnO(g), ZnO(l), and opt-in Zn ions cover 1200-3000 K; ZnO(l) is a flagged tier-4 construction from TSIV Table 1603; a(ZnO) is caller-supplied; the joint C3 screen used a(ZnO)=1e-3 and reached 1.477e-07 at 2600 K and fO2=1e-4 within the <=1-bar neutral-pressure domain.',
              'c2_candidates': (('IVTAN-264', 'ZnO'),),
              'c3_ion_bound': {   'max_ratio': 1.4769144959847074e-07,
                                  'isolated_bound': 2.3389782956636257e-08,
                                  'temperature_K': 2600.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 0.6745489754527197,
                                  'element_total_pressure_bar': 0.674655289851053,
                                  'joint_ion_pressure_bar': 9.964081773737847e-08,
                                  'electron_pressure_bar': 1.7475154021858237e-05,
                                  'K_ion': 3.690335666746606e-16,
                                  'parent_oxide': 'ZnO',
                                  'parent_activity': 0.001,
                                  'source_tables': {   'cation': 'Zn-006',
                                                       'anion': 'Zn-007',
                                                       'neutral': 'Zn-005',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Zn-006': '83272492a0be9e530ee03bfb5d0f88dcf59436b8d4862711cd29039cc1a2c9d6',
                                                         'Zn-007': '01eb728c6cc7adefbca5e04eca489ab2901be44a20b86303951497e4799c8ddf',
                                                         'Zn-005': 'b67dd110d66081622c01e120d71e6d2f181f50c22b157d8f3a6aa6f9732cd060',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'neutral-source-vendor/1.0'}},
    'Cd': {   'status': 'gas-complete-melt-pending',
              'criteria': {'C1': False, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'Cd(g), estimated CdO(g), CdO(l), and opt-in Cd+ cover 1200-3000 K; CdO(l) is a flagged tier-4 construction from Pankratz Bulletin 672 Table 102; a(CdO) is caller-supplied; the joint C3 screen used a(CdO)=1e-3 and reached 2.015e-13 at 2000 K and fO2=1e-4 within the <=1-bar neutral-pressure domain.',
              'c2_candidates': (('P696-T191', 'CdO'),),
              'c3_ion_bound': {   'max_ratio': 2.0152804930300285e-13,
                                  'isolated_bound': 8.84567357848587e-11,
                                  'temperature_K': 2000.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 0.6622932830927509,
                                  'element_total_pressure_bar': 0.6623219592622981,
                                  'joint_ion_pressure_bar': 1.3347645246067385e-13,
                                  'electron_pressure_bar': 2.5713302775420583e-08,
                                  'K_ion': 5.1821761191403885e-21,
                                  'parent_oxide': 'CdO',
                                  'parent_activity': 0.001,
                                  'source_tables': {   'cation': 'NG-4071',
                                                       'neutral': 'NG-4060',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'NG-4071': 'a08a8a7386eb929042f3ce341771856ed22394892471756f0d146cb6c17837ec',
                                                         'NG-4060': '957b120d215dfa3fd2be09efb1d8940cc6a230c71738b06f2b45b9502c8f9535',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'neutral-source-vendor/1.0'}},
    'Bi': {   'status': 'gas-complete-melt-pending',
              'criteria': {'C1': False, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'Bi(g), Bi2(g), BiO(g), Bi2O3(l), and opt-in Bi+ cover 1200-3000 K; the measured Bi2O3(l) branch is selected as the Bi(III) parent; a(Bi2O3) is caller-supplied; the joint C3 screen used a(Bi2O3)=1e-3 and reached 4.195e-11 at 1800 K and fO2=1e-4 within the <=1-bar neutral-pressure domain.',
              'c2_candidates': (('P696-T115', 'BiO'),),
              'c3_ion_bound': {   'max_ratio': 4.194503498117912e-11,
                                  'isolated_bound': 5.538606009067558e-10,
                                  'temperature_K': 1800.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 0.29343683327902464,
                                  'element_total_pressure_bar': 0.560370299790646,
                                  'joint_ion_pressure_bar': 2.3504751827132477e-11,
                                  'electron_pressure_bar': 1.1237624838815826e-09,
                                  'K_ion': 9.001514227480133e-20,
                                  'parent_oxide': 'Bi2O3',
                                  'parent_activity': 0.001,
                                  'source_tables': {   'cation': 'NBS-T22-ASD-BiII',
                                                       'neutral': 'P672-T80',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'NBS-T22-ASD-BiII': '1a6b0de572c176af13c402d531277781122dc837006092960bb6925eb3f56792',
                                                         'P672-T80': '368475919ca53f62ad8e4579ddaf7c6832cc38a1ca75e46f891c7b569d181ded',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'neutral-source-vendor/1.0'}},
    'Mn': {   'status': 'gas-complete-melt-pending',
              'criteria': {'C1': False, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'Mn(g), MnO(g), MnO(l), and opt-in Mn+ are available; MnO(l) is a tier-4 '
                        'liquid_from_solid construction fitted over 1200-3000 K and supercooled '
                        'below measured Tm 2120 ± 20 K; a(MnO) is caller-supplied; the joint C3 '
                        'screen used a(MnO)=1e-3 and reached 1.621e-07 at 2800 K and fO2=1e-4, '
                        'within the fitted interval and the <=1-bar neutral-pressure domain.',
              'c2_candidates': (('TSIV-1436', 'MnO'),),
              'c3_ion_bound': {   'max_ratio': 1.620672857055429e-07,
                                  'isolated_bound': 0.00017627805425014713,
                                  'temperature_K': 2800.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 0.0004302784156911511,
                                  'element_total_pressure_bar': 0.0004365229483361597,
                                  'joint_ion_pressure_bar': 7.074608938502233e-11,
                                  'electron_pressure_bar': 8.13192153611786e-05,
                                  'K_ion': 1.3370451012330749e-11,
                                  'parent_oxide': 'MnO',
                                  'parent_activity': 0.001,
                                  'source_tables': {   'cation': 'Mn-006',
                                                       'neutral': 'Mn-005',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Mn-006': 'e90269050c0e94dae563a80fcb120b812af5382fada2c54aa6b951264fa56542',
                                                         'Mn-005': '6e2b4c4f4fee21fa925c34e7aac461d5a8d709f06159bd70c626c621596faa19',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'openimcc-janaf-vendor/1.0'}},
    'Cs': {   'status': 'gas-partial',
              'criteria': {'C1': False, 'C2': True, 'C3': False, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'Cs2O(l) and neutral Cs gas rows cover 1200-3000 K; Cs2(g) from JANAF '
                        'Cs-018 has a conservative screened share of 4.866e-23; a(Cs2O) is '
                        'caller-supplied, so C1 remains pending; Cs+, Cs2O+, and Cs- are included '
                        'on the opt-in ion path; their joint screen reaches 1.389e-04 at 2000 K '
                        'and fO2=1e-4 within the <=1-bar neutral-pressure domain, above the 1e-4 '
                        'limit.',
              'c2_candidates': (('Cs-017', 'CsO'), ('Cs-021', 'Cs2O')),
              'c3_ion_bound': {   'max_ratio': 0.00013890161417627636,
                                  'isolated_bound': 8.941347274295214e-09,
                                  'temperature_K': 2000.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 0.5532225165613757,
                                  'element_total_pressure_bar': 0.555286783386415,
                                  'joint_ion_pressure_bar': 7.713023054312536e-05,
                                  'electron_pressure_bar': 7.057228567930648e-05,
                                  'K_ion': 4.422886285229813e-17,
                                  'parent_oxide': 'Cs2O',
                                  'parent_activity': 0.001,
                                  'source_tables': {   'cation': 'Cs-006',
                                                       'neutral': 'Cs-005',
                                                       'molecular_cation': 'NG-1843',
                                                       'anions': ['Cs-007'],
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Cs-006': 'b2705d424836ca9fd585303e923b54ad1fca54d81f4db8c4e37c7a198595da3c',
                                                         'Cs-005': '5872ade6306f453d12dc6380c58a693117f5020ba1bcaad6f3c016a5211412a5',
                                                         'NG-1843': 'b6bc19299621afada6708b0c109c4215c91ab7521b8ec5c6b48250e24e133948',
                                                         'Cs-007': '6c574457a4addcc5518d4c42cb0cdfdac61da9c998afd7b52c4b934f8c7afd4a',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'neutral-source-vendor/1.0'}},
    'Cu': {   'status': 'gas-complete-melt-pending',
              'criteria': {'C1': False, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'Cu2O(l) is the Cu(I) parent because JANAF provides its liquid row; '
                        'neutral Cu gas rows and the parent cover 1200-3000 K; a(Cu2O) is '
                        'caller-supplied; Cu- is available on the opt-in ion path; its corrected '
                        'attachment-Saha ratios against NIST EA 1.23578 eV are 0.941424 at '
                        '1500 K and 0.958988 at 2500 K; Cu+ is declined because JANAF Cu-006 '
                        'gives fitted/Saha ratios 1666.15 and 1656.61.',
              'c2_candidates': (('Cu-016', 'CuO'),),
              'c3_ion_bound': {   'max_ratio': 2.3214302396801737e-05,
                                  'isolated_bound': 0.0,
                                  'temperature_K': 2800.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 0.237902187073942,
                                  'element_total_pressure_bar': 0.24164119310651624,
                                  'joint_ion_pressure_bar': 5.609531728298631e-06,
                                  'electron_pressure_bar': 8.131918297556063e-05,
                                  'K_ion': 0.0,
                                  'parent_oxide': 'Cu2O',
                                  'parent_activity': 0.001,
                                  'source_tables': {   'cation': 'Cu-006',
                                                       'anion': 'Cu-007',
                                                       'neutral': 'Cu-005',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'Cu-006': '7699877b974780f89a88b8328d50996e4ab227c0f61c567daabe185fa8a8f9bf',
                                                         'Cu-007': '2e45a80821a53dcd1f581910e0d2e109c3fb7be0f6026498e45a1460755b2cd6',
                                                         'Cu-005': 'f7a575e44a41d314cc6532ca84b063e05201f7f7076e77d1e2dd80ad817e817d',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'neutral-source-vendor/1.0'}},
    'Te': {   'status': 'gas-partial',
              'criteria': {'C1': False, 'C2': True, 'C3': False, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'Te(g), Te2(g), TeO(g), TeO2(g), and TeO2(l) cover 1200-3000 K. TeO(g) uses NUREG/CR-4308 Table 30 Gibbs nodes with the primary 2005 measured formation enthalpy as its 298 K anchor; provenance records the +55.657 kJ/mol anchor adjustment and source citation gap. TeO2(l) has a measured Bulletin 672 branch through 1500 K and a labelled constant-Cp continuation to 3000 K; a(TeO2) is caller-supplied. Te+ remains declined because the Burcat/Gurvich candidate\'s NIST Saha ratios are 1.228 at 1200 K and 1.107 at 3000 K, outside the 2% screen. The oxide-parent convention does not model telluride dissolution in reduced melts.',
              'c2_candidates': (('P672-TeO2-g', 'TeO2'), ('NUREG-4308-TeO', 'TeO')),
              'c3_ion_bound': {   'status': 'declined',
                                  'reason': 'Burcat’s Gurvich-based Te+(g) function gives Kion/Saha ratios 1.227584, 1.181322, 1.138855, 1.116688, and 1.107070 at 1200, 1500, 2000, 2500, and 3000 K against NIST ASD’s 9.009808 eV ionisation energy; each exceeds the 2% source-screen gate.'}},
    'Se': {   'status': 'gas-partial',
              'criteria': {'C1': False, 'C2': True, 'C3': False, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'Se(g), Se2(g), SeO(g), SeO2(g), and the tier-4 SeO2(l) liquid-from-solid parent cover 1200-3000 K; its Pankratz crystal Cp function is extended above 602 K and the construction is flagged in provenance; a(SeO2) is caller-supplied. Se+ remains declined after a second check: NIST WebBook provides gas-phase ionization and appearance data only, and no evaluated thermal function was located in JANAF, NASA Glenn/CEA, Pankratz 672/677/696, TSIV/IVTAN, OECD/NEA, or Burcat. The oxide-parent convention does not model selenide dissolution in reduced melts.',
              'c2_candidates': (('P672-SeO-g', 'SeO'), ('P672-SeO2-g', 'SeO2')),
              'c3_ion_bound': {   'status': 'declined',
                                  'reason': 'No evaluated Se+(g) thermochemical function was located in JANAF, NASA Glenn/CEA, Pankratz Bulletins 672/677/696, TSIV/IVTAN, NIST WebBook, OECD/NEA, or Burcat.'}},
    'As': {   'status': 'gas-partial',
              'criteria': {'C1': False, 'C2': True, 'C3': False, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'As(g), As2(g), As4(g), As4O6(g), and a tier-4 As2O3(l) parent cover 1200-3000 K; As(g), As2(g), and As4(g) continue by constant Cp above 1200 K and As4O6(g) above 1000 K. As2O3(l) uses the Pankratz Table 53 crystal function with the flagged liquid-from-solid estimates because no standard liquid function was located; a(As2O3) is caller-supplied. AsO(g) is declined because the NBS tables provide only a 298.15 K anchor and no evaluated temperature-dependent function was located in JANAF, NASA Glenn/CEA, Pankratz 672/677/696, TSIV/IVTAN, NIST WebBook, OECD/NEA, or Burcat. As+ remains declined because no evaluated function was located in those same routes.',
              'c2_candidates': (('P672-As4O6-g', 'As4O6'),),
              'c3_ion_bound': {   'status': 'declined',
                                  'reason': 'No evaluated As+(g) thermochemical function was located in JANAF, NASA Glenn/CEA, Pankratz Bulletins 672/677/696, TSIV/IVTAN, NIST WebBook, OECD/NEA, or Burcat.'}},
    'Sn': {   'status': 'gas-complete-melt-pending',
              'criteria': {'C1': False, 'C2': True, 'C3': True, 'C4': True},
              'validation': 'unvalidated',
              'reason': 'SnO(l) is selected over the later-starting SnO2(l) card as the tin '
                        'parent; neutral Sn gas rows and the parent cover 1200-3000 K; a(SnO) is '
                        'caller-supplied; the C3 screen at a(SnO)=1e-3 reached 3.515e-08 at 2800 K '
                        'and fO2=1e-4 within the <=1-bar neutral-pressure domain.',
              'c2_candidates': (('NG-1847', 'SnO'), ('NG-1849', 'SnO2')),
              'c3_ion_bound': {   'max_ratio': 3.528640607827794e-08,
                                  'isolated_bound': 1.9366627712981515e-06,
                                  'temperature_K': 2800.0,
                                  'fO2': 0.0001,
                                  'neutral_pressure_bar': 0.009527611496009825,
                                  'element_total_pressure_bar': 0.042822322878082034,
                                  'joint_ion_pressure_bar': 1.5110458742911343e-09,
                                  'electron_pressure_bar': 8.131987469369247e-05,
                                  'K_ion': 3.573485696034799e-14,
                                  'parent_oxide': 'SnO',
                                  'parent_activity': 0.001,
                                  'source_tables': {   'cation': 'NG-1846',
                                                       'neutral': 'NG-1845',
                                                       'electron': 'D-020'},
                                  'upstream_sha256': {   'NG-1846': '56d079d5c12c4c0f120a6eb2ca1637d6df683417a12676ecbfaf2b6792cca312',
                                                         'NG-1845': '676fcb71f4498c9c8c0c1e7d82c1022d1f25091ce078a2517825feb4026f11a2',
                                                         'D-020': 'c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd'},
                                  'user_agent': 'neutral-source-vendor/1.0'}}}


# Sb is gas-partial: the neutral channels and a tier-4 hypothetical parent
# cover the requested domain, while no sourced Sb+ card was located.
ELEMENT_STATUS["Sb"] = {
    "status": "gas-partial",
    "criteria": {"C1": False, "C2": True, "C3": False, "C4": True},
    "validation": "unvalidated",
    "reason": "Sb(g), Sb2(g), Sb4(g), SbO(g), Sb4O6(g), and a tier-4 Sb2O3(l) liquid-from-solid parent cover 1200-3000 K; SbO(g) uses Kelley Bulletin 584 Table 30 heat/entropy increments and the NBS Table 21 formation-enthalpy anchor, with S298 inferred from Sohn et al. Table V bridged through NUREG Table 12 Sb vaporization; the conflicting NUREG SbO Gibbs route is recorded as a source-disagreement band. SbO uses a labelled constant-Cp continuation above 2000 K; Sb4O6(g) continues above its 1000 K source limit and the other gas rows above 2000 K. Bulletin 672 reports a 928 K Sb2O3 melting marker but insufficient fusion-enthalpy data and no liquid function; a(Sb2O3) is caller-supplied. Sb+ remains declined because no evaluated function was located in JANAF, NASA Glenn/CEA, Pankratz 672/677/696, TSIV/IVTAN, NIST WebBook, OECD/NEA, or Burcat.",
    "c2_candidates": (("P672-Sb4O6-g", "Sb4O6"), ("Kelley-584-SbO", "SbO")),
    "c3_ion_bound": {
        "status": "declined",
        "reason": "No evaluated Sb+(g) thermochemical function was located in JANAF, NASA Glenn/CEA, Pankratz Bulletins 672/677/696, TSIV/IVTAN, NIST WebBook, OECD/NEA, or Burcat.",
    },
}

ELEMENT_STATUS["Ag"] = {
    "status": "gas-complete-melt-pending",
    "criteria": {"C1": False, "C2": True, "C3": True, "C4": True},
    "validation": "unvalidated",
    "reason": "Ag(g) and a tier-4 hypothetical Ag2O(l) caller-activity standard cover 1200-3000 K; NASA Glenn supplies opt-in Ag+(g) and Ag-(g). Ag2O decomposes near 500 K and has no measured liquid function; the Ag2O-parent convention does not represent reduced melts where silver dissolves largely as metal.",
    "c2_candidates": (),
    "c3_ion_bound": {
        "max_ratio": 8.746184216874725e-09,
        "isolated_bound": 3.421937613386246e-09,
        "temperature_K": 2200.0,
        "fO2": 1.0e-4,
        "neutral_pressure_bar": 0.6747724791407791,
        "element_total_pressure_bar": 0.6747724791407791,
        "joint_ion_pressure_bar": 5.9016844070425115e-09,
        "electron_pressure_bar": 1.9184650468869653e-07,
        "K_ion": 7.901354303958975e-18,
        "parent_oxide": "Ag2O",
        "parent_activity": 0.001,
        "source_tables": {"cation": "NG-0085", "neutral": "NG-0074", "electron": "D-020"},
        "upstream_sha256": {
            "NG-0085": "d16a68a0d76ed157b085a32683f5b54f5e973e224e1618d6b29eb9e3186dde43",
            "NG-0074": "9c755e46e9429dbffb432ac877457f0b907a032916642e7ba45fb4822fc24aad",
            "D-020": "c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd",
        },
        "user_agent": "neutral-source-vendor/1.0",
    },
}

ELEMENT_STATUS["Mo"] = {
    "status": "gas-complete-melt-pending",
    "criteria": {"C1": False, "C2": True, "C3": True, "C4": True},
    "validation": "unvalidated",
    "reason": "MoO3(l), JANAF Mo monomers and ions, and NASA Glenn Mo oxide clusters cover 1200-3000 K; MoO3(l) uses its JANAF liquid branch through 2000 K and a labelled constant-Cp continuation above it; a(MoO3) is caller-supplied; the C3 screen at a(MoO3)=1e-3 reached 1.192e-09 at 2600 K and fO2=1e-6 within the <=1-bar neutral-pressure domain.",
    "c2_candidates": (
        ("Mo-008", "MoO"), ("Mo-010", "MoO2"), ("Mo-017", "MoO3"),
        ("NG-0831", "(MoO3)2"), ("NG-0832", "(MoO3)3"),
        ("NG-0833", "(MoO3)4"), ("NG-0834", "(MoO3)5"),
    ),
    "c3_ion_bound": {
        "status": "computed",
        "max_ratio": 1.191783068284228e-09,
        "isolated_bound": 38906.9669568399,
        "temperature_K": 2600.0,
        "fO2": 1.0e-6,
        "neutral_pressure_bar": 9.75158308309269e-05,
        "element_total_pressure_bar": 0.009347285046354134,
        "joint_ion_pressure_bar": 1.1139936052671213e-11,
        "electron_pressure_bar": 2.9834763665046204e-05,
        "K_ion": 3.4082432969578687e-12,
        "parent_oxide": "MoO3",
        "parent_activity": 1.0e-3,
        "source_tables": {"neutral": "Mo-005", "cation": "Mo-006", "electron": "D-020"},
        "upstream_sha256": {
            "Mo-005": "831d1538d9b43dc01390e595aac3e97854290b2b714ad27c048529c06aa5041b",
            "Mo-006": "0ceb49007573c24e17516379ec29a8e69af92004db4210ba1e12db7f1715621f",
            "D-020": "c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd",
        },
        "user_agent": "openimcc-janaf-vendor/1.0",
    },
}

ELEMENT_STATUS["W"] = {
    "status": "gas-complete-melt-pending",
    "criteria": {"C1": False, "C2": True, "C3": True, "C4": True},
    "validation": "unvalidated",
    "reason": "WO3(l), JANAF W monomers, oxide clusters and ions, and NASA Glenn (WO3)5(g) cover 1200-3000 K; O-066 prints the liquid values below its 1745 K marker as supercooled source data; a(WO3) is caller-supplied; the C3 screen at a(WO3)=1e-3 reached 6.594e-13 at 2300 K and fO2=1e-10 within the <=1-bar neutral-pressure domain.",
    "c2_candidates": (
        ("O-027", "WO"), ("O-048", "WO2"), ("O-068", "WO3"),
        ("O-088", "(WO3)2"), ("O-092", "W3O8"), ("O-093", "(WO3)3"),
        ("O-096", "(WO3)4"), ("NG-1258", "(WO3)5"),
    ),
    "c3_ion_bound": {
        "status": "computed",
        "max_ratio": 6.593503873786304e-13,
        "isolated_bound": 665193936.9955518,
        "temperature_K": 2300.0,
        "fO2": 1.0e-10,
        "neutral_pressure_bar": 1.3347378531377235e-07,
        "element_total_pressure_bar": 8.318184862706173e-05,
        "joint_ion_pressure_bar": 5.484598411512374e-17,
        "electron_pressure_bar": 4.93643571077577e-06,
        "K_ion": 2.0283218318286082e-15,
        "parent_oxide": "WO3",
        "parent_activity": 1.0e-3,
        "source_tables": {"neutral": "W-005", "cation": "W-006", "electron": "D-020"},
        "upstream_sha256": {
            "W-005": "fdf2523b89b49953a092eb84a71fd967244fe4a1124be77daa227c1f9fa8fa0e",
            "W-006": "f16518d3b08afc18b91a7da69c615429ebbeb690eabf451d4556929a1ced90b6",
            "D-020": "c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd",
        },
        "user_agent": "openimcc-janaf-vendor/1.0",
    },
}

for _element, _status in {
    "Ba": {
        "max_ratio": 0.0001752127101485244,
        "isolated_bound": 5.214388491638981,
        "temperature_K": 2300.0,
        "neutral_pressure_bar": 9.078366471589396e-06,
        "element_total_pressure_bar": 1.5180503256645362e-05,
        "joint_ion_pressure_bar": 2.6598171170153347e-09,
        "electron_pressure_bar": 4.937383473052307e-06,
        "K_ion": 1.4465749004505616e-09,
        "parent_oxide": "BaO",
        "cation": "Ba-006",
        "neutral": "Ba-005",
        "cation_sha": "f803f83975a93a065d02f8c5d60e602beb36dd375be8260f10cb8a0234e4d662",
        "neutral_sha": "a276bdbc4dbc6022da2aab69e8c82761369806d9baa1e082637f6dd842af7548",
        "c2": (("Ba-037", "BaO"),),
        "fO2": 1e-10,
    },
    "Sr": {
        "max_ratio": 0.00030999251014030845,
        "isolated_bound": 0.44154230863436766,
        "temperature_K": 2800.0,
        "neutral_pressure_bar": 7.783608840108774e-06,
        "element_total_pressure_bar": 9.564929852896143e-06,
        "joint_ion_pressure_bar": 2.9650566144152466e-09,
        "electron_pressure_bar": 8.13205403081544e-05,
        "K_ion": 3.097791922508086e-08,
        "parent_oxide": "SrO",
        "cation": "Sr-007",
        "neutral": "Sr-006",
        "cation_sha": "c409276dff239cf08f53e5c4e0eaabfbcbfbe74a28b4ee7ad60b077fca36fecf",
        "neutral_sha": "3129e5c71c8c76df78513225c90e1696c6db122f02c436047b82b03b24325f27",
        "c2": (("O-016", "SrO"),),
        "fO2": 1e-4,
    },
    "Zr": {
        "max_ratio": 1.187753899882693e-11,
        "isolated_bound": 28884432631214.09,
        "temperature_K": 2300.0,
        "neutral_pressure_bar": 3.104191661805708e-15,
        "element_total_pressure_bar": 9.127221334707765e-11,
        "joint_ion_pressure_bar": 1.0840892735391665e-21,
        "electron_pressure_bar": 4.936435921736708e-06,
        "K_ion": 2.435315049555414e-13,
        "parent_oxide": "ZrO2",
        "cation": "Zr-007",
        "neutral": "Zr-006",
        "cation_sha": "8540f2d728b5d72715407f7ce84120eb9a6cb8c14addaebf267a768743e79f78",
        "neutral_sha": "29e24aea81a83cfeb75ebf91580fe0c14c50459a3b448270990c547805d9e32b",
        "c2": (("O-028", "ZrO"), ("O-055", "ZrO2")),
        "fO2": 1e-10,
        "anion": "Zr-008",
        "anion_sha": "da6964825dd3ca69ba3d6dfc1aa3a9c72ed794641640a72d058be090dff5d032",
    },
}.items():
    ELEMENT_STATUS[_element] = {
        "status": (
            "gas-complete-melt-pending"
            if _status["max_ratio"] < 1e-4
            else "gas-partial"
        ),
        "criteria": {"C1": False, "C2": True, "C3": _status["max_ratio"] < 1e-4, "C4": True},
        "validation": "unvalidated",
        "reason": (
            f'{_element}(g), its JANAF oxide gas channels, and the printed '
            f'{_status["parent_oxide"]}(l) liquid branch cover 1200-3000 K; '
            f'{_status["parent_oxide"]} is the selected parent because JANAF prints its liquid function; '
            f'caller supplies a({_status["parent_oxide"]}); the C3 screen at '
            f'a({_status["parent_oxide"]})=1e-3 reached {_status["max_ratio"]:.3e} at '
            f'{_status["temperature_K"]:.0f} K and fO2={_status["fO2"]:.0e} '
            'within the <=1-bar neutral-pressure domain'
            + (
                "; above the 1e-4 C3 threshold."
                if _status["max_ratio"] >= 1.0e-4
                else "; below the 1e-4 C3 threshold."
            )
            + (" ZrO(g) JANAF is retained despite its documented NASA G_app difference." if _element == "Zr" else "")
        ),
        "c2_candidates": _status["c2"],
        "c3_ion_bound": {
            "status": "computed",
            "max_ratio": _status["max_ratio"],
            "isolated_bound": _status["isolated_bound"],
            "temperature_K": _status["temperature_K"],
            "fO2": _status["fO2"],
            "neutral_pressure_bar": _status["neutral_pressure_bar"],
            "element_total_pressure_bar": _status["element_total_pressure_bar"],
            "joint_ion_pressure_bar": _status["joint_ion_pressure_bar"],
            "electron_pressure_bar": _status["electron_pressure_bar"],
            "K_ion": _status["K_ion"],
            "parent_oxide": _status["parent_oxide"],
            "parent_activity": 1e-3,
            "source_tables": {
                "neutral": _status["neutral"], "cation": _status["cation"],
                "electron": "D-020",
                **({"anion": _status["anion"]} if "anion" in _status else {}),
            },
            "upstream_sha256": {
                _status["neutral"]: _status["neutral_sha"],
                _status["cation"]: _status["cation_sha"],
                "D-020": "c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd",
                **({_status["anion"]: _status["anion_sha"]} if "anion" in _status else {}),
            },
            "user_agent": "neutral-source-vendor/1.0",
        },
    }
ELEMENT_STATUS["Ta"] = {
    "status": "gas-complete-melt-pending",
    "criteria": {"C1": False, "C2": True, "C3": False, "C4": True},
    "validation": "unvalidated",
    "reason": (
        "JANAF Ta-005, O-017, O-041, and O-078 provide Ta(g), TaO(g), TaO2(g), "
        "and the Ta2O5(l) parent on the same elemental reference states over "
        "1200-3000 K. Ta2O5 is the selected oxide parent and a(Ta2O5) is "
        "caller-supplied; fO2 is also an input. No ion channel or melt activity "
        "model is included."
    ),
    "c2_candidates": (("O-017", "TaO"), ("O-041", "TaO2")),
    "c3_ion_bound": {
        "status": "not computed",
        "reason": "not computed: ionized tantalum channels are outside this neutral gas change",
        "source_tables": {"selected": "JANAF"},
        "parent_activity": None,
    },
}
ELEMENT_STATUS["Be"] = {
    "status": "gas-complete-melt-pending",
    "criteria": {"C1": False, "C2": True, "C3": False, "C4": True},
    "validation": "unvalidated",
    "reason": (
        "NASA Glenn cards NG-0185, NG-0200, NG-0205, NG-0208, NG-0210, NG-0211, "
        "and NG-0212 provide Be(g), BeO(g), Be2(g), Be2O(g), (BeO)2(g), "
        "(BeO)3(g), and (BeO)4(g); NG-1352 provides BeO(l). The liquid card's "
        "2851 K source limit is extended downward by the labelled constant-Cp "
        "continuation. BeO is the selected oxide parent and a(BeO) is caller-supplied; "
        "fO2 is also an input. No ion channel or melt activity model is included."
    ),
    "c2_candidates": (
        ("NG-0200", "BeO"), ("NG-0208", "Be2O"),
        ("NG-0210", "(BeO)2"), ("NG-0211", "(BeO)3"),
        ("NG-0212", "(BeO)4"),
    ),
    "c3_ion_bound": {
        "status": "not computed",
        "reason": "not computed: ionized beryllium channels are outside this neutral gas change",
        "source_tables": {"selected": "NASA Glenn"},
        "parent_activity": None,
    },
}
ELEMENT_STATUS["Tl"] = {
    "status": "gas-complete-melt-pending",
    "criteria": {"C1": False, "C2": True, "C3": False, "C4": True},
    "validation": "unvalidated",
    "reason": (
        "Pankratz Bulletin 672 printed pp. 439-441 provide Tl(g), Tl2O(g), and "
        "the Tl2O(l) parent on elemental 298.15 K formation enthalpy anchors. "
        "The parent table prints its liquid branch from its 852 K melting point "
        "through 1000 K; its labelled constant-Cp continuation supplies the "
        "1200-3000 K runtime range. Tl2O is the selected parent and a(Tl2O) is "
        "caller-supplied; fO2 is also an input. No ion channel or melt activity "
        "model is included."
    ),
    "c2_candidates": (("P672-Tl2O-g", "Tl2O"),),
    "c3_ion_bound": {
        "status": "not computed",
        "reason": "not computed: ionized thallium channels are outside this neutral gas change",
        "source_tables": {"selected": "Pankratz Bulletin 672"},
        "parent_activity": None,
    },
}

for _element, _parent, _cation, _neutral, _anion, _hashes in (
    (
        "Ni", "NiO", "Ni-006", "Ni-005", "Ni-007",
        {
            "Ni-005": "1b86d14a543e9268d056860462f4604b8e987bfe66d78c17ea84ce7a85414cbf",
            "Ni-006": "1719b0562921ca8e79bc0250e34812eb331440e00864853629c025eedf92fd16",
            "Ni-007": "21d9c31d3edbc49a6440e18369022a0e30bdd83209c38056862d93ddc84dc82e",
        },
    ),
    (
        "Co", "CoO", "Co-006", "Co-005", "Co-007",
        {
            "Co-005": "10e4ec800f8f0015f6f7b5033449ffd21e60f9563b273738b128f0594afbfc2a",
            "Co-006": "28ba36fd244128e314eb794af7bf4aadcd3de6e87bfde3bc36ee43e6b033ee20",
            "Co-007": "9a13c2f52f861bb34cd4cd256b6954153f758eb2be5eb51cc12fcf55f0301b4a",
        },
    ),
):
    _tsiv_table = "2026" if _element == "Ni" else "1334"
    _melt_temperature = 2228 if _element == "Ni" else 2090
    _max_ratio = (
        1.6031907452773826e-05
        if _element == "Ni"
        else 3.02688819595705e-06
    )
    ELEMENT_STATUS[_element] = {
        "status": "gas-complete-melt-pending",
        "criteria": {
            "C1": False,
            "C2": True,
            "C3": True,
            "C4": True,
        },
        "validation": "unvalidated",
        "reason": (
            f"{_element}(g), {_parent}(g), {_parent}(l), and opt-in "
            f"{_element}+/{_element}− cover "
            + (
                "1200-3000 K; NiO(g) uses the tier-2 NASA Glenn NG-0926 card "
                "selected over tier-3 Bulletin 672, with their measured G_app "
                "difference carried as a band; "
                if _element == "Ni"
                else "1200-3000 K; CoO(g) uses TSIV Volume IV Table 1335 "
                "(accuracy class 4-F); "
            )
            + f"{_parent}(l) uses the estimated tier-3 liquid branch "
            f"from TSIV Volume IV Table {_tsiv_table}, with a labelled "
            f"continuation below its {_melt_temperature} K source limit; a({_parent}) is "
            f"caller-supplied; the joint C3 screen used a({_parent})=1e-3 and "
            f"reached {_max_ratio:.3e} at 2800 K and fO2=1e-4 within the "
            "<=1-bar neutral-pressure domain, below the 1e-4 C3 threshold."
        ),
        "c2_candidates": (
            (("NG-0926", "NiO"),) if _element == "Ni"
            else (("TSIV-1335", "CoO"),)
        ),
        "c3_ion_bound": {
            "status": "computed",
            "max_ratio": 1.6032020386082506e-05 if _element == "Ni" else 3.0268831495573514e-06,
            "isolated_bound": 0.00016849108645648644 if _element == "Ni" else 3.310164599517779e-05,
            "temperature_K": 2800.0,
            "fO2": 1.0e-4,
            "neutral_pressure_bar": 0.014971478582394141 if _element == "Ni" else 0.002137589498330779,
            "element_total_pressure_bar": 0.015001525113226546 if _element == "Ni" else 0.0021594677140808227,
            "joint_ion_pressure_bar": 2.4050475643757665e-07 if _element == "Ni" else 6.536456435764374e-09,
            "electron_pressure_bar": 8.128077181624879e-05 if _element == "Ni" else 8.131624718907313e-05,
            "K_ion": 4.250289916824861e-10 if _element == "Ni" else 2.3421973582423765e-12,
            "parent_oxide": _parent,
            "parent_activity": 1.0e-3,
            "source_tables": {
                "neutral": _neutral,
                "cation": _cation,
                "anion": _anion,
                "electron": "D-020",
            },
            "upstream_sha256": {
                **_hashes,
                "D-020": "c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd",
            },
            "user_agent": "neutral-source-vendor/1.0",
        },
    }

ELEMENT_STATUS["Sc"] = {
    "status": "gas-complete-melt-pending",
    "criteria": {"C1": False, "C2": True, "C3": True, "C4": True},
    "validation": "unvalidated",
    "reason": "NASA Glenn Sc(g), ScO(g), ScO2(g), Sc+(g), and Sc2O3(l) cover 1200-3000 K; Sc2O3(l) uses its liquid card from 2762 K with a labelled constant-Cp continuation below; Sc2O3 is selected because it is the sourced liquid parent; a(Sc2O3) is caller-supplied; the joint C3 screen at a(Sc2O3)=1e-3 reached 1.929e-09 at 2300 K and fO2=1e-10 within the <=1-bar neutral-pressure domain, below the 1e-4 threshold.",
    "c2_candidates": (
        ("NG-1090", "ScO"), ("NG-1092", "ScO2"),
    ),
    "c3_ion_bound": {
        "status": "computed",
        "parent_oxide": "Sc2O3",
        "parent_activity": 1.0e-3,
        "source_tables": {"neutral": "NG-1087", "cation": "NG-1088", "electron": "D-020"},
        "max_ratio": 1.928544717091826e-09,
        "isolated_bound": 27408376.388499822,
        "temperature_K": 2300.0,
        "fO2": 1e-10,
        "neutral_pressure_bar": 2.1043371539395285e-10,
        "element_total_pressure_bar": 2.6727419967602743e-08,
        "joint_ion_pressure_bar": 5.154502458001486e-17,
        "electron_pressure_bar": 4.93643592175507e-06,
        "K_ion": 1.2091632296097613e-12,
        "electron_source_terms": {},
        "electron_source_terms_3000K": {},
        "upstream_sha256": {
            "NG-1087": "e2bf9fcbdcd866dfbc3305a6d05a756100f0b36d41b63559e4687fe542b6ffcf",
            "NG-1088": "9c6bde0ea24a3a0b5c33ecb64263c6172ac8df9cef175aa9106e7a04f0672181",
            "D-020": "c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd",
        },
        "user_agent": "neutral-source-vendor/1.0",
    },
}
ELEMENT_STATUS["U"] = {
    "status": "gas-partial",
    "criteria": {"C1": False, "C2": True, "C3": False, "C4": True},
    "validation": "unvalidated",
    "reason": "NASA Glenn U(g), UO(g), UO2(g), UO3(g), and UO2(l) cover 1200-3000 K; the UO2(l) row is a labelled supercooled continuation from its 3123 K liquid card throughout this runtime range; UO2 is selected because it is the sourced liquid parent; a(UO2) is caller-supplied; UO3 formation consumes 1/2 O2. No evaluated U+ thermo function was located in JANAF, NASA Glenn/CEA, Pankratz Bulletins 672/677/696, TSIV, NIST WebBook, OECD/NEA, or Burcat.",
    "c2_candidates": (
        ("NG-1224", "UO"), ("NG-1230", "UO2"), ("NG-1235", "UO3"),
    ),
    "c3_ion_bound": {
        "status": "declined",
        "reason": "No evaluated U+ thermo function was located in the checked JANAF, NASA Glenn/CEA, Pankratz Bulletins 672/677/696, TSIV, NIST WebBook, OECD/NEA, or Burcat sources.",
    },
}
ELEMENT_STATUS["Th"] = {
    "status": "gas-complete-melt-pending",
    "criteria": {"C1": False, "C2": True, "C3": True, "C4": True},
    "validation": "unvalidated",
    "reason": "Pankratz Bulletin 672 Th(g), ThO(g), ThO2(g), and ThO2(cr) cover source nodes through 2500 K; the ThO2(l) activity standard is a tier-4 liquid_from_solid construction from the sourced crystal using OECD/NEA fusion inputs, with crystal Cp continued above the Pankratz limit; ThO2 is selected as the sole sourced oxide parent; a(ThO2) is caller-supplied. Burcat's Gurvich-based Th+ card is adopted as an opt-in tier-3 ion; its card composition TH 1 E -1 and HF0/HF298 consistency resolve the conflicting header CAS label as singly ionized Th. The NIST ASD Saha audit is outside the 2% gate (ratios 4.496 at 1500 K and 2.558 at 2500 K); C3 remains available with a maximum joint ion fraction 1.653e-15 at 2300 K and fO2=1e-10.",
    "c2_candidates": (("P672-ThO-g", "ThO"), ("P672-ThO2-g", "ThO2")),
    "c3_ion_bound": {
        "status": "available",
        "reason": "Burcat's Gurvich-based Th+ card is an opt-in tier-3 ion. On the selected 597.2 kJ/mol Pankratz Th(g) neutral anchor, the selected Pankratz-neutral/Burcat-cation ionization energy is 12.486 kJ/mol below the NIST ASD value. That contributes +12.486 kJ/mol to RT ln(K_pair/K_Saha); the remaining thermal-function and level-population contribution is +6.261 kJ/mol at 1500 K and +7.037 kJ/mol at 2500 K, giving ratios 4.496 and 2.558. Separately, the Pankratz neutral anchor is 4.8 kJ/mol below Burcat's 602.0 kJ/mol neutral anchor. C3 uses that adopted pair.",
        "source_tables": {"cation": "Burcat-Th-plus", "neutral": "P672-Th-g"},
        "parent_activity": 1.0e-3,
        "max_ratio": 1.6532077710240636e-15,
        "temperature_K": 2300.0,
        "fO2": 1e-10,
        "neutral_pressure_bar": 2.1722851341384903e-18,
        "element_total_pressure_bar": 2.271012454303762e-09,
        "joint_ion_pressure_bar": 3.7544554375474105e-24,
        "electron_pressure_bar": 4.936435921736709e-06,
        "K_ion": 8.531858178838492e-12,
        "isolated_bound": 8.36842181363778e+17,
        "parent_oxide": "ThO2",
    },
}
ELEMENT_STATUS["Hf"] = {
    "status": "gas-complete-melt-pending",
    "criteria": {"C1": False, "C2": True, "C3": True, "C4": True},
    "validation": "unvalidated",
    "reason": "JANAF Hf(g), Hf+, and Hf- are available; Pankratz Bulletin 672 supplies the HfO2(cr) elemental formation function through 1800 K. HfO2(l) is a tier-4 liquid_from_solid caller standard built from that crystal, with constant-Cp extension above the source limit; HfO2 is the selected parent because no lower oxide liquid is sourced. The source-scale comparison uses Pankratz Hf(g) over its shared range. The joint C3 screen at a(HfO2)=1e-3 reached 1.140e-06 at 2800 K and fO2=1e-4 within the <=1-bar neutral-pressure domain. NIST ASD Saha and NIST WebBook attachment audits are separate and disclose the JANAF source offsets. No HfO(g) or HfO2(g) function was found in JANAF, NASA Glenn/CEA, Pankratz Bulletins 672/677/696, TSIV, NIST WebBook, OECD/NEA, or Burcat.",
    "c2_candidates": (("Hf-006", "Hf"),),
    "c3_ion_bound": {
        "status": "available",
        "reason": "JANAF Hf-007 and Hf-008 provide Hf+ and Hf- thermo functions. The Hf-007 minus Hf-006 formation difference is 660.555 kJ/mol versus the NIST ASD 6.825070 eV ionization energy (658.519 kJ/mol), a 2.036 kJ/mol 298 K offset; NIST ASD Saha ratios are 1.236 at 1500 K and 0.794 at 2500 K, including the temperature-dependent function/population offset. The NIST WebBook Hf atom page has no EA entry, so Hf- attachment uses Tang et al.'s primary 0.1780(6) eV measurement; ratios are 0.168 and 0.292. These source offsets are separate from the joint C3 ion-bound screen.",
        "source_tables": {"cation": "Hf-007", "anion": "Hf-008", "neutral": "Hf-006"},
        "upstream_sha256": {
            "Hf-006": "54dc600c8f019494179e8e322a47a9d98eaba19c3b0f64278a4eea4c683c8e1b",
            "Hf-007": "1f36fd116532d2ff548ffd70a31953a024f5a38be6ebd7df6b349c7458fc8359",
            "Hf-008": "c5670f809d516a57712f479edd14279f5e47820391f51e1dcab3f3a6b6013eb2",
            "D-020": "c9be269f34eb1a7ffd2c599a8540c44ba002cd5602db4efdab94bb27bd8e1dfd",
        },
        "user_agent": "neutral-source-vendor/1.0",
        "parent_activity": 0.001,
        "max_ratio": 1.1395776191893022e-06,
        "temperature_K": 2800.0,
        "fO2": 1e-4,
        "neutral_pressure_bar": 6.911600870575107e-16,
        "element_total_pressure_bar": 6.911600870575107e-16,
        "joint_ion_pressure_bar": 7.8763056648766895e-22,
        "electron_pressure_bar": 8.131918297556063e-05,
        "K_ion": 8.144441951598273e-11,
        "isolated_bound": 334982937843372.5,
        "parent_oxide": "HfO2",
    },
}
ELEMENT_STATUS["La"] = {
    "status": "gas-partial",
    "criteria": {"C1": False, "C2": True, "C3": False, "C4": True},
    "validation": "unvalidated",
    "reason": "Konings Part 1 Table 42 and Part 2 Tables 88–89 provide La(g), LaO(g), and the La2O3(l) phase chain through 3000 K. The table's constant-Cp liquid branch is supercooled below 2577 K, and La2O3 is the selected parent because it is the sourced liquid oxide; a(La2O3) is caller-supplied. No ion thermal function was selected for this batch, so C3 is declined.",
    "c2_candidates": (("Konings-Table89-LaO", "LaO"),),
    "c3_ion_bound": {
        "status": "declined",
        "reason": "No La+ or La− thermal function is present in the selected Konings tables, NIST-JANAF index, NASA Glenn thermo.inp corpus, or local Pankratz Bulletins 672/677/696 records. The NIST Chemistry WebBook La+ page contains reaction thermochemistry, not a temperature-dependent ideal-gas function. Burcat was searched by species name; no La+ or La− card was located.",
        "source_tables": {"konings": "Part 1 Table 42; Part 2 Tables 88–89", "janaf": "name index", "nasa": "thermo.inp inventory", "pankratz": "Bulletin 672 p. 213; Bulletins 677 and 696 inventory", "nist_webbook": "La+ species page", "burcat": "species search"},
        "parent_oxide": "La2O3",
        "parent_activity": 1.0e-3,
    },
}
# Y2O3 fusion entropy is 119 kJ/mol ÷ 2712 K = 43.879 J/(mol K). Use the
# complete melting-region step: Pankratz's separate 1.297 kJ/mol alpha-beta
# jump is already in the crystal baseline, but is not part of Kapush's step.
ELEMENT_STATUS["Y"] = {
    "status": "gas-partial",
    "criteria": {"C1": False, "C2": True, "C3": False, "C4": True},
    "validation": "unvalidated",
    "reason": "Pankratz Bulletin 672 printed p. 474 supplies Y(g), and printed p. 475 supplies the Y2O3(cr) elemental formation table; Pedley and Marshall (1983) supplies the selected YO(g) assessment and thermal functions. Y2O3(l) is the required tier-4 liquid_from_solid construction from the Pankratz crystal, using the measured 2712 +/- 12 K melting point. Kapush et al.'s 119 +/- 10 kJ/mol cubic-crystal-to-liquid step is used directly; the distinct 0.310 kcal/mol alpha-beta transition at 1330 K remains in the crystal function and is not subtracted from the melting-region step. Values above the Pankratz crystal range are flagged; activities are caller-supplied. No Y+ temperature-dependent gas function was found in the checked JANAF, NASA Glenn, Pankratz 672/677/696, TSIV, NIST WebBook, OECD/NEA, or Burcat routes, so C3 is declined.",
    "c2_candidates": (("PM83-YO", "YO"),),
    "c3_ion_bound": {
        "status": "declined",
        "reason": "No Y+(g) temperature-dependent ideal-gas function was located in JANAF, NASA Glenn, Pankratz Bulletins 672/677/696, TSIV, NIST WebBook, OECD/NEA, or Burcat.",
        "source_tables": {"routes_checked": "JANAF; NASA Glenn/CEA; Pankratz 672/677/696; TSIV/IVTAN; NIST WebBook; OECD/NEA; Burcat"},
        "parent_oxide": "Y2O3",
        "parent_activity": 1.0e-3,
    },
}
for _element, _parent, _products, _fusion, _note in (
    ("Ce", "Ce2O3", "Ce(g), CeO(g), CeO2(g)", 2512, "CeO2(l) additionally supplies the same-state parent for CeO2(g) below its 3083 K fusion marker."),
    ("Pr", "Pr2O3", "Pr(g), PrO(g)", 2583, "PrO2 and PrO1.833 are crystal-only and decompose; neither supplies a liquid parent."),
    ("Nd", "Nd2O3", "Nd(g), NdO(g)", 2577, ""),
    ("Sm", "Sm2O3", "Sm(g), SmO(g)", 2613, "The complete B-form 298.15 K anchor is used because the C-form entropy is not tabulated."),
    ("Eu", "Eu2O3", "Eu(g), EuO(g)", 2622, "EuO(cr) and Eu3O4(cr) are crystal-only; the Eu2O3 parent convention does not represent Eu2+ melt speciation."),
    ("Gd", "Gd2O3", "Gd(g), GdO(g)", 2693, "The C-form Cp range is cut at the 1473 K C→B transition; the B form has no separate 298.15 K anchor."),
    ("Tb", "Tb2O3", "Tb(g), TbO(g)", 2682, "The C→B→H liquid chain has no A phase; TbO2(cr) decomposes and is not offered as a parent."),
    ("Dy", "Dy2O3", "Dy(g), DyO(g)", 2680, "The C→B→H liquid chain has no A phase; DyO(g) retains its ±20 kJ/mol formation uncertainty."),
    ("Ho", "Ho2O3", "Ho(g), HoO(g)", 2686, "The C→B→H liquid chain has no A phase."),
    ("Er", "Er2O3", "Er(g), ErO(g)", 2690, "The C→H liquid chain has no B phase."),
    ("Tm", "Tm2O3", "Tm(g), TmO(g)", 2682, "The C→H liquid chain has no B phase; 1680 K is a solid transition, not fusion."),
    ("Yb", "Yb2O3", "Yb(g), YbO(g)", 2707, "The C→H liquid chain has no B phase; 1365 K is a solid transition, not fusion. Reduced melts may contain Yb2+; this channel uses caller-supplied Yb2O3 activity without a speciation model."),
    ("Lu", "Lu2O3", "Lu(g), LuO(g)", 2762, "The selected source chain is crystal→liquid with no high polymorph."),
):
    _ion_routes = "JANAF, NASA Glenn, Pankratz Bulletins 672/677/696, NIST WebBook, and Burcat"
    _liquid_note = (
        f" The {_parent} liquid branch is supercooled below {_fusion} K."
        if _element != "Ce" else
        " The Ce2O3 and CeO2 liquid branches are supercooled below 2512 K and 3083 K."
    )
    ELEMENT_STATUS[_element] = {
        "status": "gas-partial",
        "criteria": {"C1": False, "C2": True, "C3": False, "C4": True},
        "validation": "unvalidated",
        "reason": (
            f"Konings Part 1 Table 42 and Part 2 Tables 88–89 provide {_products} "
            f"and the {_parent} liquid parent through 3000 K.{_liquid_note} "
            f"{_note + ' ' if _note else ''}Activities are caller-supplied. "
            f"No ion thermal function was selected after checking {_ion_routes}."
        ),
        "c2_candidates": tuple(
            (f"Konings-Table89-{species}", species)
            for species in (("CeO", "CeO2") if _element == "Ce" else
                            (f"{_element}O",))
        ),
        "c3_ion_bound": {
            "status": "declined",
            "reason": f"No {_element}+ or {_element}− temperature-dependent ideal-gas thermal function is available in the checked sources.",
            "source_tables": {"konings": "Part 1 Table 42; Part 2 Tables 88–89", "routes_checked": _ion_routes},
            "parent_oxide": _parent,
            "parent_activity": 1.0e-3,
        },
    }

_CONSTRUCTED_SAHA_PARENT_SPECIES = {
    "La": "La2O3", "Ce": "Ce2O3", "Pr": "Pr2O3", "Nd": "Nd2O3",
    "Sm": "Sm2O3", "Eu": "Eu2O3", "Gd": "Gd2O3", "Tb": "Tb2O3",
    "Dy": "Dy2O3", "Ho": "Ho2O3", "Er": "Er2O3", "Tm": "Tm2O3",
    "Yb": "Yb2O3", "Lu": "Lu2O3", "Y": "Y2O3", "U": "UO2",
    "Ru": "Ru", "Rh": "Rh", "Ir": "Ir",
}
_CONSTRUCTED_SAHA_C3_RESULTS = {
    "La": (2.092378210964374e-09, 2800.0, 1e-4, 1.0360389037735431e-10, 2.2602082677320988e-05, 4.729210531644176e-14, 8.131918297556063e-05, 3.711979686785791e-08, 6593429769.767907),
    "Ce": (1.4411164205008015e-09, 2800.0, 1e-4, 9.902536574423206e-11, 2.7953808945169617e-05, 4.0284693086426125e-14, 8.131918297556063e-05, 3.308160796568632e-08, 3224873599.3295965),
    "Pr": (1.3862296961204924e-08, 2800.0, 1e-4, 3.5899916115924667e-10, 2.135640180173471e-05, 2.9604878379845844e-13, 8.131918297556063e-05, 6.705989267958196e-08, 392773071.2224756),
    "Nd": (6.961595618854264e-08, 2300.0, 1e-10, 1.1035764916281093e-09, 7.066623008792689e-07, 4.919497177810592e-14, 4.936435921736709e-06, 2.2005527273962825e-10, 59296522.51437458),
    "Sm": (1.3321418829045796e-05, 2300.0, 1e-10, 4.0169753306226243e-07, 7.178258555312481e-07, 9.562458867849876e-12, 4.936435921736709e-06, 1.175124604214765e-10, 145587.22707009598),
    "Eu": (9.539059821825833e-05, 2800.0, 1e-4, 9.334764085913455e-06, 3.115460822654242e-05, 2.9718567159853537e-09, 8.131918297556063e-05, 2.5889134191302187e-08, 286.641293966983),
    "Gd": (2.5466068883871216e-09, 2800.0, 1e-4, 1.6576280693105344e-10, 2.57135171846031e-06, 6.5482219986970875e-15, 8.131918297556063e-05, 3.212397718977597e-09, 73357717.86083642),
    "Tb": (4.871955528793186e-09, 2800.0, 1e-4, 7.61082426589119e-11, 7.503795419638347e-07, 3.655815758164003e-15, 8.131918297556063e-05, 3.906120285754168e-09, 518985423.08434665),
    "Dy": (1.1156414286262192e-06, 2300.0, 1e-10, 5.294547131636366e-09, 2.5077606749120877e-08, 2.797761702011573e-14, 4.936435921736709e-06, 2.6085274194170137e-11, 3463901.483850706),
    "Ho": (1.0259492859607433e-06, 2800.0, 1e-4, 6.116365274629301e-09, 4.827371247682696e-07, 4.952638084627485e-13, 8.131918297556063e-05, 6.584702916389538e-09, 9065670.22674774),
    "Er": (2.4086780629766664e-07, 2300.0, 1e-10, 3.7973663867430586e-10, 3.861466102599751e-09, 9.301028692260026e-16, 4.936435921736709e-06, 1.209099345953706e-11, 36596835.86128577),
    "Tm": (6.903197512642368e-06, 2800.0, 1e-4, 3.0275243761484624e-08, 2.08759690461386e-07, 1.4411093759330306e-12, 8.131918297556063e-05, 3.870813987578193e-09, 264199.03810763283),
    "Yb": (2.2511170279555415e-05, 2800.0, 1e-4, 9.530402843333629e-07, 1.5928024727750613e-06, 3.585584768633633e-11, 8.131918297556063e-05, 3.05943860577578e-09, 943.0268627618372),
    "Lu": (5.441866816101232e-08, 2300.0, 1e-10, 1.7533481151179037e-11, 2.4224439637296267e-09, 1.3182617420084992e-16, 4.936435921736709e-06, 3.711478947843947e-11, 16361177110.726048),
    "Y": (3.5769831648864257e-09, 2800.0, 1e-4, 5.778277278168301e-11, 4.235282843889138e-07, 1.514953543112375e-15, 8.131918297556063e-05, 2.132033103314169e-09, 653997698.5546595),
    "U": (4.592825980289991e-13, 2300.0, 1e-10, 3.3440335108787854e-14, 5.13653094807034e-08, 2.3591192786861037e-20, 4.936435921736709e-06, 3.4825132921312422e-12, 16828011483089.92),
    "Ru": (1.496464696363934e-07, 2800.0, 1e-4, 8.392394878400699e-08, 8.392394878400699e-08, 1.2558922653472137e-14, 8.131918298130976e-05, 1.2169128646868891e-11, 0.012041671798295246),
    "Rh": (8.656100663823628e-08, 2800.0, 1e-4, 1.2743155754524446e-06, 1.2743155754524446e-06, 1.1030603898594694e-13, 8.131918302605571e-05, 7.0390703417343586e-12, 0.002350277575472354),
    "Ir": (2.8475135356307515e-10, 2800.0, 1e-4, 2.1898974967377848e-08, 2.1898974967377848e-08, 6.235762763604742e-18, 8.131918297556349e-05, 2.315574742293508e-14, 0.0010282944890658173),
}
def _apply_constructed_saha_status(_element: str, _parent: str) -> None:
    _status = ELEMENT_STATUS[_element]
    _status["status"] = "gas-complete-melt-pending"
    _result = _CONSTRUCTED_SAHA_C3_RESULTS[_element]
    _screen = dict(
        zip(
            (
                "max_ratio", "temperature_K", "fO2", "neutral_pressure_bar",
                "element_total_pressure_bar", "joint_ion_pressure_bar",
                "electron_pressure_bar", "K_ion", "isolated_bound",
            ),
            _result,
        )
    )
    _status["criteria"]["C3"] = _screen["max_ratio"] < 1.0e-4
    _reason = _status["reason"]
    for _decline in (
        " No ion thermal function was selected",
        " No Y+ temperature-dependent gas function",
        " No evaluated U+ thermo function",
    ):
        if _decline in _reason:
            _reason = _reason.split(_decline, 1)[0].rstrip(" .")
            break
    _parent_description = (
        f"caller-supplied a({_parent})=1e-3 metal activity"
        if _element in {"Ru", "Rh", "Ir"}
        else f"caller-supplied a({_parent})=1e-3 oxide activity"
    )
    _status["reason"] = (
        f"{_reason} Constructed FLAGGED, DERIVED NIST ASD {_element}+ is opt-in; "
        f"with {_parent_description}, the C3 joint ion-share screen reached "
        f"{_screen['max_ratio']:.3g} at {_screen['temperature_K']:g} K and "
        f"fO2={_screen['fO2']:g}, below the 1e-4 threshold."
    )
    _status["c3_ion_bound"] = {
        "status": "available",
        "reason": (
            f"FLAGGED, DERIVED {_element}+ thermal function from NIST ASD levels "
            f"and first ionization energy; ion channel is opt-in. Maximum joint "
            f"ion share { _screen['max_ratio']:.3g} at {_screen['temperature_K']:g} K "
            f"and fO2={_screen['fO2']:g}."
        ),
        "source_tables": {
            "neutral": _status.get("source_tables", {}).get(
                "gas", f"{_element}(g)"
            ),
            "cation": f"NIST-ASD-Saha-{_element}+",
            "electron": "D-020",
        },
        **(
            {"parent_activity_species": _parent}
            if _element in {"Ru", "Rh", "Ir"}
            else {"parent_oxide": _parent}
        ),
        "parent_activity": 1.0e-3,
        **_screen,
    }


for _element, _parent in _CONSTRUCTED_SAHA_PARENT_SPECIES.items():
    if _element not in {"Ru", "Rh", "Ir"}:
        _apply_constructed_saha_status(_element, _parent)

# Halogen gas-only channels use the gas-parent activity path; no oxide parent
# or melt model is provided for elemental Br, I, Cl, or F.
for _element, _parent, _species in (
    ("Br", "Br2", "JANAF Br2(g), Br(g), Na/K/Li and alkaline-earth bromides; NASA Glenn Rb/Cs bromides"),
    ("I", "I2", "JANAF I2(g), I(g), KI, LiI, and alkaline-earth iodides; NASA Glenn NaI and Rb/Cs iodides"),
    ("Cl", "Cl2", "JANAF Cl2(g), Cl(g), Na/K/Li/Cs and alkaline-earth chlorides; NASA Glenn Rb chlorides"),
    ("F", "F2", "JANAF F2(g), F(g), Na/K/Li/Cs and alkaline-earth fluorides; NASA Glenn Rb fluorides"),
):
    ELEMENT_STATUS[_element] = {
        "status": "gas-complete-melt-pending",
        "criteria": {"C1": False, "C2": True, "C3": False, "C4": True},
        "validation": "unvalidated",
        "reason": (
            f"{_species} cover 1200-3000 K; callers supply "
            f"a({_parent})=f({_parent})/p° on the 1-bar gas reference. "
            "No ion channel or halogen dissolution model is included."
        ),
        "c2_candidates": (),
        "c3_ion_bound": {
            "status": "not computed",
            "reason": (
                "not computed: ionized bromine channels are outside this neutral "
                "gas-only change"
                if _element == "Br"
                else "not computed: ionized iodine channels are outside this neutral "
                "gas-only change"
                if _element == "I"
                else f"not computed: ionized {'chlorine' if _element == 'Cl' else 'fluorine'} channels are outside this neutral gas-only change"
            ),
            "source_tables": {
                "selected": (
                    {
                        "Br": "JANAF; NASA Glenn for Rb/Cs bromides",
                        "I": "JANAF; NASA Glenn for NaI and Rb/Cs iodides",
                        "Cl": "JANAF; NASA Glenn for Rb chlorides",
                        "F": "JANAF; NASA Glenn for Rb fluorides",
                    }[_element]
                )
            },
            "parent_activity": None,
        },
    }
for _element, _parent, _species, _reference, _c2_candidates in (
    (
        "H", "H2", "JANAF H-001, H-038, and H-064 gas rows",
        "JANAF H-050 H2(g) reference",
        (("H-038", "OH"), ("H-064", "H2O")),
    ),
    (
        "C", "C", "JANAF C-093 and C-095 gas rows",
        "JANAF C-002 graphite reference",
        (("C-093", "CO"), ("C-095", "CO2")),
    ),
    (
        "N", "N2", "JANAF N-002, N-005, and N-007 gas rows",
        "JANAF N-023 N2(g) reference",
        (("N-005", "NO"), ("N-007", "NO2")),
    ),
):
    ELEMENT_STATUS[_element] = {
        "status": "gas-complete-melt-pending",
        "criteria": {"C1": False, "C2": True, "C3": False, "C4": True},
        "validation": "unvalidated",
        "reason": (
            f"{_species} and {_reference} cover 1200-3000 K; callers supply "
            "a(H2)=f(H2)/p° on the 1-bar gas standard state. HCl, HF, HBr, "
            "and HI additionally require both H2 and X2. No dissolved-hydrogen "
            "budget or ion channel is modeled."
            if _element == "H"
            else f"{_species} use the {_reference} over 1200-3000 K; callers "
            "supply a(C) relative to graphite. No dissolved-carbon budget or "
            "activity model is provided."
            if _element == "C"
            else f"{_species} and {_reference} cover 1200-3000 K; callers "
            "supply a(N2)=f(N2)/p° on the 1-bar gas standard state. No "
            "dissolved-nitrogen budget or ion channel is modeled."
        ),
        "c2_candidates": _c2_candidates,
        "c3_ion_bound": {
            "status": "not computed",
            "reason": "not computed: ionized channels are outside this neutral gas change",
            "source_tables": {"selected": "JANAF"},
            "parent_activity": None,
        },
    }
ELEMENT_STATUS["Hg"] = {
    "status": "gas-complete-melt-pending",
    "criteria": {"C1": False, "C2": True, "C3": True, "C4": True},
    "validation": "unvalidated",
    "reason": (
        "Burcat BU-2587 Hg(g) and BU-2586 Hg(l) provide one-compilation "
        "metal-vapour coverage; callers supply a(Hg) relative to liquid Hg. "
        "The liquid row is continued above its 629.839 K source limit and "
        "flagged. JANAF Hg-004 supplies opt-in Hg+(g); its NIST ASD Saha "
        "ratios are 196.284 at 1500 K and 196.161 at 2500 K, a source entropy "
        "offset retained without tuning. At a(Hg)=1e-3, the C3 screen reaches "
        "2.020e-17 at 1700 K and fO2=1e-4, below the 1e-4 threshold."
    ),
    "c2_candidates": (),
    "c3_ion_bound": {
        "status": "computed",
        "parent_oxide": "Hg",
        "source_tables": {
            "neutral": "BU-2587", "cation": "Hg-004", "electron": "D-020",
        },
        "parent_activity": 1.0e-3,
        "max_ratio": 2.0204913230751112e-17,
        "isolated_bound": 6.245214561301318e-14,
        "temperature_K": 1700.0,
        "fO2": 1.0e-4,
        "neutral_pressure_bar": 0.9121537423279414,
        "element_total_pressure_bar": 0.9121537423279414,
        "joint_ion_pressure_bar": 1.8429987216840964e-17,
        "electron_pressure_bar": 1.7607827781475034e-10,
        "K_ion": 3.557646325067119e-27,
    },
    "source_tables": {"gas": "BU-2587", "parent": "BU-2586"},
    "parent_activity": "Hg",
}
for _element, _gas_table, _parent_table, _phase_marker, _saha_note, _c3 in (
    (
        "Au", "BU-0056", "BU-0054/BU-0055", 1337,
        "NIST ASD Saha ratios are 0.527 at 1500 K and 0.681 at 2500 K.",
        {
            "source_tables": {
                "neutral": "BU-0056", "cation": "Burcat-Au-plus",
                "anion": "Burcat-Au-minus", "electron": "D-020",
            },
            "max_ratio": 0.0014494382147211768,
            "isolated_bound": 2.7799595802989344e-06,
            "temperature_K": 2800.0,
            "fO2": 1.0e-4,
            "neutral_pressure_bar": 0.00030764624435742374,
            "element_total_pressure_bar": 0.00030764624435742374,
            "joint_ion_pressure_bar": 4.4591422318709917e-07,
            "electron_pressure_bar": 8.111531193155903e-05,
            "K_ion": 2.3775440969656075e-15,
        },
    ),
    (
        "Pd", "BU-3112", "BU-3110/BU-3111", 1827,
        "NIST ASD Saha ratios are 0.991986 at 1500 K and 0.975696 at 2500 K; "
        "the 2.43% deficit at 2500 K is retained as a source offset.",
        {
            "source_tables": {
                "neutral": "BU-3112", "cation": "Burcat-Pd-plus",
                "electron": "D-020",
            },
            "max_ratio": 1.607259854125773e-08,
            "isolated_bound": 9.761842143827654e-05,
            "temperature_K": 2800.0,
            "fO2": 1.0e-4,
            "neutral_pressure_bar": 0.00013715623279212616,
            "element_total_pressure_bar": 0.00013715623279212616,
            "joint_ion_pressure_bar": 2.2044570670991327e-12,
            "electron_pressure_bar": 8.131918398470038e-05,
            "K_ion": 1.3070105978887643e-12,
        },
    ),
    (
        "Pt", "BU-3122/BU-3126", "BU-3120/BU-3121", 2042,
        "NIST ASD Saha ratios are 1.314 at 1500 K and 1.180 at 2500 K.",
        {
            "source_tables": {
                "neutral": "BU-3122", "cation": "Burcat-Pt-plus",
                "anion": "Burcat-Pt-minus", "electron": "D-020",
            },
            "max_ratio": 0.00024347951585318236,
            "isolated_bound": 0.00011298414215910892,
            "temperature_K": 2800.0,
            "fO2": 1.0e-4,
            "neutral_pressure_bar": 7.952160742732827e-07,
            "element_total_pressure_bar": 7.95268849207309e-07,
            "joint_ion_pressure_bar": 1.9363167437811308e-10,
            "electron_pressure_bar": 8.131909433645154e-05,
            "K_ion": 1.0151264299713974e-14,
        },
    ),
):
    _c3_passes = _c3["max_ratio"] < 1.0e-4
    ELEMENT_STATUS[_element] = {
        "status": "gas-complete-melt-pending" if _c3_passes else "gas-partial",
        "criteria": {"C1": False, "C2": True, "C3": _c3_passes, "C4": True},
        "validation": "unvalidated",
        "reason": (
            f"Burcat {_gas_table} metal-gas and {_parent_table} stable-metal "
            f"rows provide one-compilation coverage over 1200-3000 K; callers "
            f"supply a({_element}) relative to the stable metal phase, with a "
            f"crystal-to-liquid fit step at {_phase_marker} K. Opt-in {_element}+ "
            + (
                "is sourced; no Pd- source was found. "
                if _element == "Pd"
                else f"and {_element}- source rows are included. "
            )
            + f"{_saha_note} "
            f"At a({_element})=1e-3, the C3 screen reaches "
            f"{_c3['max_ratio']:.3e} at {_c3['temperature_K']:.0f} K and "
            f"fO2={_c3['fO2']:.0e} within the <=1-bar neutral-pressure domain, "
            + ("below" if _c3_passes else "above")
            + " the 1e-4 threshold."
        ),
        "c2_candidates": (),
        "c3_ion_bound": {
            "status": "computed",
            "parent_oxide": _element,
            "parent_activity": 1.0e-3,
            **_c3,
        },
        "source_tables": {"gas": _gas_table, "parent": _parent_table},
        "parent_activity": _element,
    }
for _element, _parent in (
    ("Ca", "CaO"), ("Mg", "MgO"), ("Sr", "SrO"), ("Ba", "BaO"),
    ("Li", "Li2O"), ("Rb", "Rb2O"), ("Cs", "Cs2O"),
):
    ELEMENT_STATUS[_element]["halide_gas_channels"] = {
        "oxide_parent": _parent,
        "species": tuple(sorted(
            species for species in _HALIDE_REACTIONS
            if species.startswith(_element) or species.startswith(f"({_element}")
        )),
        "halogen_activity_required": True,
    }

ELEMENT_STATUS["Ru"] = {
    "status": "gas-partial",
    "criteria": {"C1": False, "C2": True, "C3": False, "C4": True},
    "validation": "unvalidated",
    "reason": (
        "Pankratz Bulletin 672 printed pp. 332-333 supplies paired Ru(g) and "
        "stable-metal phase functions over 1200-3000 K; callers supply a(Ru) "
        "relative to the stable metal phase, switching from crystal to liquid "
        "at 2607 K."
    ),
    "c2_candidates": (),
    "c3_ion_bound": {
        "status": "declined",
        "reason": "No evaluated Ru+ or Ru- thermo function was found in the checked JANAF, NASA Glenn/CEA, Pankratz 672/677/696, TSIV, NIST WebBook, OECD/NEA, or Burcat sources.",
    },
    "source_tables": {"gas": "P672-Ru-g", "parent": "P672-Ru-cr/P672-Ru-l"},
    "parent_activity": "Ru",
}
ELEMENT_STATUS["Rh"] = {
    "status": "gas-partial",
    "criteria": {"C1": False, "C2": True, "C3": False, "C4": True},
    "validation": "unvalidated",
    "reason": (
        "Pankratz Bulletin 672 printed pp. 330-331 supplies paired Rh(g) and "
        "stable-metal functions; Rh(g) uses a flagged held-Cp continuation "
        "above its 2000 K source limit. Callers supply a(Rh) relative to "
        "Rh(cr)/Rh(l), switching at 2237 K."
    ),
    "c2_candidates": (),
    "c3_ion_bound": {
        "status": "declined",
        "reason": "No evaluated Rh+ or Rh- thermo function was found in the checked JANAF, NASA Glenn/CEA, Pankratz 672/677/696, TSIV, NIST WebBook, OECD/NEA, or Burcat sources.",
    },
    "source_tables": {"gas": "P672-Rh-g", "parent": "P672-Rh-cr/P672-Rh-l"},
    "parent_activity": "Rh",
}
ELEMENT_STATUS["Ir"] = {
    "status": "gas-partial",
    "criteria": {"C1": False, "C2": True, "C3": False, "C4": True},
    "validation": "unvalidated",
    "reason": (
        "Burcat cards BU-2613, BU-2611, and BU-2612 provide paired Ir(g) and "
        "stable iridium phase functions on one elemental reference scale. "
        "Callers supply a(Ir) relative to Ir(cr)/Ir(l), switching at 2720 K."
    ),
    "c2_candidates": (),
    "c3_ion_bound": {
        "status": "declined",
        "reason": "No evaluated Ir+ or Ir- thermo function was found in the checked JANAF, NASA Glenn/CEA, Pankratz 672/677/696, TSIV, NIST WebBook, OECD/NEA, or Burcat sources.",
    },
    "source_tables": {"gas": "BU-2613", "parent": "BU-2611/BU-2612"},
    "parent_activity": "Ir",
}
for _element in ("Ru", "Rh", "Ir"):
    _apply_constructed_saha_status(
        _element, _CONSTRUCTED_SAHA_PARENT_SPECIES[_element]
    )
ELEMENT_STATUS["Os"] = {
    "status": "gas-complete-melt-pending",
    "criteria": {"C1": False, "C2": True, "C3": False, "C4": True},
    "validation": "unvalidated",
    "reason": (
        "Burcat cards OS(g) and OS(cr) provide paired metal-gas and stable-"
        "phase functions on one elemental reference scale through 3000 K. "
        "Callers supply a(Os) relative to Os(cr); the OS(liq) branch starts "
        "at 3300 K, outside this runtime interval."
    ),
    "c2_candidates": (),
    "c3_ion_bound": {
        "status": "not computed",
        "reason": "not computed: Os ion channels are outside this neutral gas change",
    },
    "source_tables": {"gas": "BURCAT-OS-G", "parent": "BURCAT-OS-CR"},
    "parent_activity": "Os",
}
ELEMENT_STATUS["Re"] = {
    "status": "gas-complete-melt-pending",
    "criteria": {"C1": False, "C2": True, "C3": False, "C4": True},
    "validation": "unvalidated",
    "reason": (
        "Pankratz Bulletin 677 supplies paired Re(g) and stable Re(cr) "
        "functions through 2000 K, with flagged held-Cp continuation to 3000 K; "
        "Re(cr) is fitted from 298 K to anchor the Smith range. Re2O7(g) is "
        "constructed from Smith's measured pressure at 503-633 K and Battles' "
        "measured equilibrium at 961-1087 K, with labelled intervals and "
        "propagated pressure uncertainty through the held-Cp continuation to "
        "3000 K. Callers supply a(Re) relative to Re(cr). ReO3(g) is declined "
        "because only a <3-5% abundance upper bound is available, without a "
        "temperature-dependent pressure or equilibrium function."
    ),
    "c2_candidates": (),
    "c3_ion_bound": {
        "status": "not computed",
        "reason": "not computed: Re ion channels are outside this neutral gas change",
    },
    "source_tables": {
        "gas": "P677-Re-g",
        "parent": "P677-Re-cr",
        "constructed_oxide_gas": "P677-ReO2-c/P677-Re2O7-l + Battles 1968",
    },
    "parent_activity": "Re",
}


_GAS_PRESSURE_COLUMNS = ("A", "B", "C", "D", "E", "F", "G")
_OXIDE_PRESSURE_COLUMNS = (
    "dH298_R", "dG_A", "dG_B", "dG_C", "dG_D", "dG_E",
)
# A LAM ref selects a transcribed class only when the row matches the shipped
# transcription's pressure coefficients.
_LAM_PARENT_REF_AUTHORITIES = {
    "LAM1984": "lam1984_transcribed",
    "LAM1987": "lam1987_transcribed",
}
