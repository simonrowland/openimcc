"""Stored calibrant rows supporting class-scoped trace envelopes.

Columns are (class, calibrant, melt, temperature K, log10(fO2/bar), trace
mole fraction, major oxide, absolute log10 activity shift in dex, and k
contribution in dex per weighted trace mole fraction). The MnO and Cr2O3
calibrants use the oxygen grid ΔIW = -6, -4, -2, 0, +2, +4 at each
temperature, converted to absolute log10(fO2/bar) with the 1-bar IW
expression. Each doped result uses its modelled calibrant associates and is
compared with the same base melt with that oxide dropped and the base
renormalised. For these two calibrants nu=1, so each contribution is shift /
(2*x), in dex per unit mole fraction. The acidic P2O5 row records the named
candidate-profile sweep point with nu=3, so its contribution is shift / (4*x).
The recompute test verifies the redox-grid maxima and the stored P2O5
coefficient.
"""

ENVELOPE_T_RANGE_K = (1400.0, 2200.0)
ENVELOPE_DELTA_IW_GRID = (-6.0, -4.0, -2.0, 0.0, 2.0, 4.0)
ENVELOPE_T_GRID_K = (1400.0, 1600.0, 1800.0, 2000.0, 2200.0)

# v3 names the current 1400–2200 K / ΔIW −6 to +4 calibration grid.
MN_CALIBRATED_ENVELOPE_ID = "mn_calibrated_envelope_v3"
CR_CALIBRATED_ENVELOPE_ID = "cr_calibrated_envelope_v3"


# At 1 bar, log10(fO2/bar) = 6.57 - 27215/T from Eugster & Wones (1962),
# J. Petrology 3(1), 82–125, https://doi.org/10.1093/petrology/3.1.82. This
# differs from the pack's Fe–FeO buffer by −0.5 to +0.6 dex across 1400–2200 K.
def _iw_log10_fO2_bar(temperature_K: float) -> float:
    return 6.57 - 27215.0 / temperature_K


ENVELOPE_LOG10_FO2_RANGE_BAR = (
    min(
        _iw_log10_fO2_bar(temperature_K) + delta_iw
        for temperature_K in ENVELOPE_T_GRID_K
        for delta_iw in ENVELOPE_DELTA_IW_GRID
    ),
    max(
        _iw_log10_fO2_bar(temperature_K) + delta_iw
        for temperature_K in ENVELOPE_T_GRID_K
        for delta_iw in ENVELOPE_DELTA_IW_GRID
    ),
)

# Each row is (class, calibrant, melt, T_K, log10_fO2_bar, x_trace, major,
# shift_dex, k_contribution).
CALIBRATION_ROWS = (
    # class, calibrant, melt, T_K, log10(fO2/bar), x, major, shift, k
    (
        "basic_monoxide", "MnO", "mare basalt", 1400.0,
        -14.869285714285713, 0.01, "Na2O", 0.10446689634778394,
        5.223344817389197,
    ),
    (
        "amphoteric", "Cr2O3", "mare basalt", 1400.0,
        -16.869285714285713, 0.001, "Na2O", 0.006881167646781705,
        3.4405838233908526,
    ),
    # Acidic P2O5 candidate-profile sweep: Mg3(PO4)2 uses JANAF and
    # Ca3(PO4)2 uses Robie & Hemingway. This mare-basalt point is at 1700 K,
    # ΔIW=-2, for the Na2O row; x=0.001 and nu=3 give the stored exposure.
    (
        "acidic", "P2O5", "mare basalt", 1700.0,
        _iw_log10_fO2_bar(1700.0) - 2.0, 0.001, "Na2O", 0.0348852231308161,
        0.0348852231308161 / (4.0 * 0.001),
    ),
)

BASIC_MONOXIDE_ENVELOPE_K = max(
    row[8] for row in CALIBRATION_ROWS if row[0] == "basic_monoxide"
)
AMPHOTERIC_ENVELOPE_K = max(
    row[8] for row in CALIBRATION_ROWS if row[0] == "amphoteric"
)
ACIDIC_ENVELOPE_K = max(
    row[8] for row in CALIBRATION_ROWS if row[0] == "acidic"
)
