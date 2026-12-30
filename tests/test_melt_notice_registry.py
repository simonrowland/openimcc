from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import openimcc.model as model
from openimcc import (
    evaluate,
    evaluate_gas,
    evaluate_sulfur,
    load_datapack,
    load_gas_datapack,
)
from openimcc.model import _melt_notice_score


ROOT = Path(__file__).resolve().parents[1]
PACKS = ROOT / "src/openimcc/data/packs"
MORB = {
    "SiO2": 50.42,
    "TiO2": 1.53,
    "Al2O3": 15.13,
    "FeO": 9.81,
    "MgO": 7.76,
    "CaO": 11.35,
    "Na2O": 2.83,
    "K2O": 0.14,
}
DEFAULT_ALKALI_NOTICE = (
    "K predictions from IMCC-SF04-D066 remain low against Hastie 1981 KEMS "
    "pressures (case 4: −1.18 to −1.24 dex); "
    "see https://github.com/simonrowland/openimcc; "
    "K2Si2O5 source choice: docs/validation/k2si2o5-disposition.md"
)
DEFAULT_NA2O_NOTICE = (
    "na2o-activity-bias-unscored: Na2O activity and Na(g) pressure bias "
    "evidence was measured on D066 v5; this pack has not been scored."
)
K_AL_OVERSEQUESTRATION_NOTICE = (
    "k-al-over-sequestration: the one-particle mixing-entropy limit can "
    "over-sequester K in K-Al associates, biasing p(K) low; measured on one "
    "aluminous illite melt as about 1 dex or more (Hastie et al. 1981, NBSIR "
    "81-2279 sec. 8.2, Beaver's Bend illite; "
    "https://doi.org/10.6028/NBS.IR.81-2279); not validated for basaltic or "
    "other compositions and not a calibrated correction."
)
ANORTHITE_ROW_SENSITIVITY_NOTICE = (
    "anorthite-row-sensitivity: this is a model-sensitivity disclosure; "
    "the D066 v5 row was chosen on thermochemical consistency. Model-output "
    "shifts, not observed residuals: the isolated published FC87 row swap "
    "raises p(Na) and p(K) about 0.13–0.21 dex in basalt and regolith "
    "compositions, and p(Na) about 0.5 dex in a Na-bearing highland "
    "anorthosite at 1800–2100 K. On the alkali-free Stolyarova, Shornikov & "
    "Shultz (1996) CAS grid at 1933 K, log10 activities shift by up to "
    "0.425 dex for Al2O3, 0.244 dex for CaO, and 0.291 dex for SiO2. "
    "Published activity comparisons are mixed. See "
    "docs/validation/anorthite-disposition.md. It is not a calibrated correction."
)
ANORTHITE_ROW_SENSITIVITY_UNSCORED_NOTICE = (
    "anorthite-row-sensitivity-unscored: the CaAl2Si2O8 row-sensitivity "
    "evidence was evaluated on D066 v5; this pack has not been scored."
)
DEFAULT_MULTICOMPONENT_NOTICE = (
    "multicomponent-activity-pattern-unscored: Kume 2000 multicomponent "
    "activity-pattern evidence was measured on D066 v5; "
    "this pack has not been scored."
)
DEFAULT_CAO_SIO2_MODERATE_NOTICE = (
    "cao-sio2-activity-bias-unscored: the CaO–SiO2 silica-activity bias was "
    "measured on IMCC-SF04-D066 (binding digest "
    "13a185563870ec1a9c20d51bd25fb58df08c9bbbbdf7b2212b0f43ead64738cf) "
    "and has not been re-scored for this IMCC-SF04-D066 pack"
)
DEFAULT_CAO_SIO2_STRONG_NOTICE = (
    "cao-sio2-activity-bias-unscored: the CaO–SiO2 silica-activity bias was "
    "measured on IMCC-SF04-D066 (binding digest "
    "13a185563870ec1a9c20d51bd25fb58df08c9bbbbdf7b2212b0f43ead64738cf) "
    "and has not been re-scored for this IMCC-SF04-D066 pack"
)
DEFAULT_SILICATE_PRODUCT_NOTICE = (
    "silicate-vapour-product-low-near-liquidus-unscored: crystal–melt closure "
    "evidence is unscored for this pack"
)
TEMPERATURE_DOMAIN_NOTICE = (
    "temperature-domain-extension: active SF04 association rows are evaluated "
    "below their declared low-temperature domain using ΔrCp = 0; the active "
    "rows have declared domains 1700–3000 K; uncertainty band unavailable"
)
DEFAULT_LOW_TEMPERATURE_NOTICE = (
    "low-temperature-uncertain-unscored: Na-silicate low-temperature "
    "evidence is unscored for this pack"
)
V2_ALKALI_NOTICE = (
    "K predictions from IMCC-SF04-D066 remain low against Hastie 1981 KEMS "
    "pressures (case 4: −1.18 to −1.24 dex); "
    "see https://github.com/simonrowland/openimcc; "
    "K2Si2O5 source choice: docs/validation/k2si2o5-disposition.md"
)
V2_NA2O_UNSCORED_NOTICE = (
    "na2o-activity-bias-unscored: Na2O activity and Na(g) pressure bias "
    "evidence was measured on D066 v5; this pack has not "
    "been scored."
)
V2_CAO_SIO2_UNSCORED_NOTICE = (
    "cao-sio2-activity-bias-unscored: the CaO–SiO2 silica-activity bias was "
    "measured on IMCC-SF04-D066 (binding digest "
    "13a185563870ec1a9c20d51bd25fb58df08c9bbbbdf7b2212b0f43ead64738cf) "
    "and has not been re-scored for this IMCC-SF04-D066 pack"
)
V2_MULTICOMPONENT_UNSCORED_NOTICE = (
    "multicomponent-activity-pattern-unscored: Kume 2000 multicomponent "
    "activity-pattern evidence was measured on D066 v5; "
    "this pack has not been scored."
)
V2_SILICATE_PRODUCT_UNSCORED_NOTICE = (
    "silicate-vapour-product-low-near-liquidus-unscored: crystal–melt closure "
    "evidence is unscored for this pack"
)
V2_LOW_TEMPERATURE_UNSCORED_NOTICE = (
    "low-temperature-uncertain-unscored: Na-silicate low-temperature "
    "evidence is unscored for this pack"
)
FEO_HESS_CANDIDATE_NOTICE = (
    "feo-hess-candidate: opt-in Fe2SiO4 and FeTiO3 A-only Hess refits; "
    "open validation items are listed in docs/candidates/feo-liquid-candidate.md"
)
FE_HESS_ALKALI_UNSCORED_NOTICE = (
    "K predictions against Hastie 1981 KEMS pressures (case 4) have not been "
    "evaluated for this IMCC-SF04-D066 pack; "
    "see https://github.com/simonrowland/openimcc"
)


def _identity(pack) -> tuple[str, str]:
    kernel_pack = pack.kernel_datapack
    assert kernel_pack.binding_digest is not None
    return kernel_pack.model_id, kernel_pack.binding_digest


def _evaluate_notices(composition, temperature_K, pack, basis_type="mol"):
    return evaluate(
        composition,
        temperature_K,
        pack=pack,
        basis_type=basis_type,
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    ).labels.notices


@pytest.fixture(scope="module")
def default_pack():
    return load_datapack()


@pytest.mark.parametrize(
    ("composition", "temperature_K", "basis_type", "expected"),
    [
        (
            MORB,
            1800.0,
            "wt",
            (
                DEFAULT_ALKALI_NOTICE,
                K_AL_OVERSEQUESTRATION_NOTICE,
                ANORTHITE_ROW_SENSITIVITY_UNSCORED_NOTICE,
                DEFAULT_MULTICOMPONENT_NOTICE,
            ),
        ),
        (
            {"Na2O": 1.0, "SiO2": 1.0},
            1600.0,
            "mol",
            (
                DEFAULT_ALKALI_NOTICE,
                DEFAULT_NA2O_NOTICE,
                TEMPERATURE_DOMAIN_NOTICE,
                DEFAULT_LOW_TEMPERATURE_NOTICE,
            ),
        ),
        (
            {"CaO": 1.0, "SiO2": 1.0},
            1873.0,
            "mol",
            (DEFAULT_CAO_SIO2_MODERATE_NOTICE,),
        ),
        (
            {"CaO": 1.5, "SiO2": 1.0},
            1873.0,
            "mol",
            (DEFAULT_CAO_SIO2_STRONG_NOTICE,),
        ),
        (
            {"CaO": 1.0, "MgO": 1.0, "SiO2": 2.0},
            1668.0,
            "mol",
            (DEFAULT_SILICATE_PRODUCT_NOTICE, TEMPERATURE_DOMAIN_NOTICE),
        ),
    ],
)
def test_default_pack_notice_texts_are_pinned(
    default_pack, composition, temperature_K, basis_type, expected
) -> None:
    assert _evaluate_notices(
        composition, temperature_K, default_pack, basis_type
    ) == expected


def test_k_al_oversequestration_notice_triggers_on_beavers_bend_illite(
    default_pack,
) -> None:
    result = evaluate(
        {"SiO2": 60.4, "Al2O3": 26.1, "K2O": 7.4, "FeO": 4.0, "MgO": 2.1},
        1917.0,
        basis_type="wt",
        pack=default_pack,
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    notice = next(
        item
        for item in result.labels.notices
        if item.startswith("k-al-over-sequestration:")
    )
    assert str(notice) == K_AL_OVERSEQUESTRATION_NOTICE
    assert notice.family == "k-al-over-sequestration"
    assert notice.score == "unscored"
    k_index = result.parent_oxides.index("K2O")
    pack = default_pack.kernel_datapack
    k_al_complex_k = sum(
        float(pack.nu[k_index, row_index]) * float(result.complex_x[row_index])
        for row_index, name in enumerate(pack.reactions)
        if name in {
            "KAlO2", "KAlSiO4", "KAlSi2O6", "KAlSi3O8", "KCaAlSi2O7"
        }
    )
    assert k_al_complex_k / (result.D * result.parent_x[k_index]) >= 0.5
    assert _melt_notice_score(
        "k-al-over-sequestration", _identity(default_pack)
    ) == "unscored"


@pytest.mark.parametrize(
    "associate",
    ["KAlO2", "KAlSiO4", "KAlSi2O6", "KAlSi3O8", "KCaAlSi2O7"],
)
@pytest.mark.parametrize(
    ("complex_x", "expected"),
    [(0.998, False), (1.0, True)],
    ids=("below-half", "at-half"),
)
def test_k_al_oversequestration_threshold_is_inclusive(
    associate, complex_x, expected
) -> None:
    solved = SimpleNamespace(
        parent_oxides=("K2O",),
        parent_x=np.array([1.0]),
        D=1.0,
        complex_x=np.array([complex_x]),
        species_names=("K2O", associate),
    )
    pack = SimpleNamespace(
        reactions=(associate,),
        nu=np.array([[0.5]]),
    )
    notice = model._k_al_oversequestration_notice(
        solved, pack, "unscored-model", "unscored-digest"
    )
    assert (notice is not None) is expected
    if notice is not None:
        assert str(notice) == K_AL_OVERSEQUESTRATION_NOTICE
        assert notice.score == "unscored"


def test_k_al_notice_matches_reaction_name_after_species_index_shift() -> None:
    selected = load_datapack(PACKS / "imcc-sf04-v1.0.2.json")
    kernel_pack = selected.kernel_datapack
    kca_index = kernel_pack.reactions.index("KCaAlSi2O7")
    assert kca_index == 37

    complex_names = list(kernel_pack.reactions)
    complex_names.insert(kca_index, "FeO1.5(l)")
    complex_x = np.zeros(len(complex_names))
    complex_x[kca_index] = 0.51
    complex_x[kca_index + 1] = 0.49
    parent_x = np.ones(len(kernel_pack.parent_oxides))
    parent_x[kernel_pack.parent_oxides.index("K2O")] = 0.5
    shifted = SimpleNamespace(
        parent_oxides=kernel_pack.parent_oxides,
        parent_x=parent_x,
        D=1.0,
        complex_x=complex_x,
        species_names=(*kernel_pack.parent_oxides, *complex_names),
    )

    notice = model._k_al_oversequestration_notice(
        shifted,
        kernel_pack,
        selected.model_id,
        selected.binding_digest,
    )

    assert notice is None


@pytest.mark.parametrize("k2o_wt", [12.0, 25.0, 40.0])
def test_plante_al_free_k2o_silica_binaries_do_not_trigger(
    default_pack, k2o_wt
) -> None:
    notices = _evaluate_notices(
        {"K2O": k2o_wt, "SiO2": 100.0 - k2o_wt},
        2000.0,
        default_pack,
        "wt",
    )
    assert not any(
        item.startswith("k-al-over-sequestration:") for item in notices
    )


def test_al_free_k_silicate_does_not_trigger_k_al_oversequestration(
    default_pack,
) -> None:
    notices = _evaluate_notices(
        {"K2O": 1.0, "SiO2": 1.0}, 1917.0, default_pack
    )
    assert not any(
        item.startswith("k-al-over-sequestration:") for item in notices
    )


def test_anorthite_row_sensitivity_fires_on_anorthite_and_cas(
    default_pack,
) -> None:
    for composition in (
        {"CaO": 1.0, "Al2O3": 1.0, "SiO2": 2.0},
        {"CaO": 0.30, "Al2O3": 0.30, "SiO2": 0.40},
    ):
        result = evaluate(
            composition,
            1933.0,
            pack=default_pack,
            basis_type="mol",
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )
        notice = next(
            item for item in result.labels.notices
            if item.startswith("anorthite-row-sensitivity")
        )
        assert str(notice) == ANORTHITE_ROW_SENSITIVITY_UNSCORED_NOTICE
        assert notice.family == "anorthite-row-sensitivity"
        assert notice.score == "unscored"


def test_explicit_v5_keeps_scored_anorthite_notice() -> None:
    pack = load_datapack(PACKS / "imcc-sf04-d066-v5.json")
    result = evaluate(
        {"CaO": 1.0, "Al2O3": 1.0, "SiO2": 2.0},
        1933.0,
        pack=pack,
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    notice = next(
        item for item in result.labels.notices
        if item.startswith("anorthite-row-sensitivity:")
    )
    assert str(notice) == ANORTHITE_ROW_SENSITIVITY_NOTICE
    assert notice.score == "scored"


def test_anorthite_row_sensitivity_fires_on_readme_basalt(default_pack) -> None:
    result = evaluate(
        {
            "SiO2": 51.85068,
            "MgO": 4.78527,
            "FeO": 13.77307,
            "CaO": 9.02862,
            "Al2O3": 14.80572,
            "TiO2": 1.73824,
            "Na2O": 3.23108,
            "K2O": 0.78732,
        },
        1800.0,
        pack=default_pack,
        basis_type="wt",
    )
    notice = next(
        item
        for item in result.labels.notices
        if item.startswith("anorthite-row-sensitivity")
    )
    assert str(notice) == ANORTHITE_ROW_SENSITIVITY_UNSCORED_NOTICE


def test_anorthite_row_sensitivity_fires_on_cai_like_cmas(default_pack) -> None:
    result = evaluate(
        {"SiO2": 46.0, "MgO": 11.5, "CaO": 23.1, "Al2O3": 19.4},
        1933.0,
        pack=default_pack,
        basis_type="wt",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    notice = next(
        item
        for item in result.labels.notices
        if item.startswith("anorthite-row-sensitivity")
    )
    assert str(notice) == ANORTHITE_ROW_SENSITIVITY_UNSCORED_NOTICE


def test_anorthite_row_sensitivity_skips_binary_al_free_and_ca_free(
    default_pack,
) -> None:
    compositions = (
        {"CaO": 0.35, "SiO2": 0.65},
        {"MgO": 0.25, "SiO2": 0.75},
        {"MgO": 0.20, "Al2O3": 0.30, "SiO2": 0.50},
    )
    for composition in compositions:
        notices = _evaluate_notices(composition, 1933.0, default_pack)
        assert not any(
            item.startswith("anorthite-row-sensitivity")
            for item in notices
        )


def test_anorthite_row_sensitivity_threshold_is_inclusive() -> None:
    threshold = model._ANORTHITE_ROW_SENSITIVITY_MIN_AL_FRACTION
    assert threshold == pytest.approx(0.002, abs=0.0)
    pack = SimpleNamespace(
        reactions=("CaAl2Si2O8",),
        nu=np.array([[1.0], [1.0], [2.0]]),
    )

    def notice_for(fraction: float):
        solved = SimpleNamespace(
            parent_oxides=("CaO", "Al2O3", "SiO2"),
            parent_x=np.array([0.25, 0.25, 0.50]),
            D=1.0,
            complex_x=np.array([fraction * 0.25]),
            species_names=("CaO", "Al2O3", "SiO2", "CaAl2Si2O8"),
        )
        return model._anorthite_row_sensitivity_notice(
            solved, pack, "unscored-model", "unscored-digest"
        )

    assert notice_for(threshold * (1.0 - 1e-8)) is None
    notice = notice_for(threshold)
    assert str(notice) == ANORTHITE_ROW_SENSITIVITY_UNSCORED_NOTICE
    assert notice.family == "anorthite-row-sensitivity"
    assert notice.score == "unscored"


def test_anorthite_row_sensitivity_changes_only_notices(
    default_pack, monkeypatch
) -> None:
    composition = {"CaO": 0.30, "Al2O3": 0.30, "SiO2": 0.40}
    with_notice = evaluate(
        composition,
        1933.0,
        pack=default_pack,
        basis_type="mol",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    with monkeypatch.context() as patcher:
        patcher.setattr(
            model, "_anorthite_row_sensitivity_notice", lambda *_: None
        )
        without_notice = evaluate(
            composition,
            1933.0,
            pack=default_pack,
            basis_type="mol",
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )
    for field in (
        "parent_mol", "parent_x", "parent_x_star", "parent_activity",
        "parent_gamma", "complex_x", "species_x",
    ):
        np.testing.assert_array_equal(
            getattr(with_notice, field), getattr(without_notice, field)
        )
    assert with_notice.labels.notices == (ANORTHITE_ROW_SENSITIVITY_UNSCORED_NOTICE,)
    assert without_notice.labels.notices == ()
    assert with_notice.receipt.data_digests == without_notice.receipt.data_digests


def test_k_al_oversequestration_notice_changes_only_evaluate_notices(
    default_pack, monkeypatch
) -> None:
    composition = {
        "SiO2": 60.4, "Al2O3": 26.1, "K2O": 7.4, "FeO": 4.0, "MgO": 2.1
    }
    with_notice = evaluate(
        composition,
        1917.0,
        basis_type="wt",
        pack=default_pack,
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    with monkeypatch.context() as patcher:
        patcher.setattr(model, "_k_al_oversequestration_notice", lambda *_: None)
        without_notice = evaluate(
            composition,
            1917.0,
            basis_type="wt",
            pack=default_pack,
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )
    for field in (
        "parent_mol", "parent_x", "parent_x_star", "parent_activity",
        "parent_gamma", "complex_x", "species_x",
    ):
        np.testing.assert_array_equal(
            getattr(with_notice, field), getattr(without_notice, field)
        )
    for field in (
        "temperature_K", "parent_oxides", "basis", "species_names", "D",
        "convergence", "extrapolated", "excess_gibbs_J", "excess_enthalpy_J",
    ):
        assert getattr(with_notice, field) == getattr(without_notice, field)
    assert with_notice.labels.identity == without_notice.labels.identity
    assert with_notice.labels.coverage == without_notice.labels.coverage
    assert with_notice.labels.envelope_status == without_notice.labels.envelope_status
    assert with_notice.labels.flags == without_notice.labels.flags
    assert tuple(
        item for item in with_notice.labels.notices
        if item != K_AL_OVERSEQUESTRATION_NOTICE
    ) == without_notice.labels.notices
    assert K_AL_OVERSEQUESTRATION_NOTICE in with_notice.labels.notices
    assert with_notice.receipt.data_digests == without_notice.receipt.data_digests


def test_default_v4_and_explicit_v5_notice_scoring_are_separate(default_pack) -> None:
    identity = _identity(default_pack)
    families = (
        "na2o-activity-bias",
        "cao-sio2-activity-bias",
        "cao-tio2-activity-bias",
        "multicomponent-activity-pattern",
        "anorthite-row-sensitivity",
        "silicate-vapour-product-low-near-liquidus",
        "low-temperature-uncertain",
    )
    assert _melt_notice_score("alkali-bias", identity) == "scored"
    assert all(_melt_notice_score(family, identity) == "unscored" for family in families)

    v5 = load_datapack(PACKS / "imcc-sf04-d066-v5.json")
    v5_identity = _identity(v5)
    assert v5_identity == model._SCORED_D066_V5_IDENTITY
    assert all(
        _melt_notice_score(family, v5_identity) == "scored"
        for family in ("alkali-bias", *families)
    )


def test_candidate_and_d066_v2_keep_family_scoring_scoped() -> None:
    v2 = load_datapack(PACKS / "imcc-sf04-d066-v2.json")
    feo_candidate = load_datapack(PACKS / "imcc-sf04-d066-feo-hess-candidate.json")
    default_only_families = (
        "na2o-activity-bias",
        "k-al-over-sequestration",
        "cao-sio2-activity-bias",
        "cao-tio2-activity-bias",
        "multicomponent-activity-pattern",
        "anorthite-row-sensitivity",
        "silicate-vapour-product-low-near-liquidus",
        "low-temperature-uncertain",
    )

    assert _melt_notice_score("alkali-bias", _identity(v2)) == "scored"
    assert all(
        _melt_notice_score(family, _identity(v2)) == "unscored"
        for family in default_only_families
    )
    assert all(
        _melt_notice_score(family, _identity(feo_candidate)) == "unscored"
        for family in ("alkali-bias", *default_only_families)
    )
    assert _melt_notice_score("feo-hess-candidate", _identity(feo_candidate)) == "scored"


def test_d066_v2_unscored_notice_texts_are_pinned() -> None:
    v2 = load_datapack(PACKS / "imcc-sf04-d066-v2.json")
    assert _evaluate_notices(MORB, 1800.0, v2, "wt") == (
        V2_ALKALI_NOTICE,
        K_AL_OVERSEQUESTRATION_NOTICE,
        ANORTHITE_ROW_SENSITIVITY_UNSCORED_NOTICE,
        V2_MULTICOMPONENT_UNSCORED_NOTICE,
    )
    assert _evaluate_notices({"Na2O": 1.0, "SiO2": 1.0}, 1600.0, v2) == (
        V2_ALKALI_NOTICE,
        V2_NA2O_UNSCORED_NOTICE,
        TEMPERATURE_DOMAIN_NOTICE,
        V2_LOW_TEMPERATURE_UNSCORED_NOTICE,
    )
    assert _evaluate_notices({"CaO": 1.0, "SiO2": 1.0}, 1873.0, v2) == (
        V2_CAO_SIO2_UNSCORED_NOTICE,
    )
    assert _evaluate_notices(
        {"CaO": 1.0, "MgO": 1.0, "SiO2": 2.0}, 1668.0, v2
    ) == (V2_SILICATE_PRODUCT_UNSCORED_NOTICE, TEMPERATURE_DOMAIN_NOTICE)


def test_fe_hess_candidate_notice_and_unscored_activity_pattern() -> None:
    candidate = load_datapack(
        PACKS / "imcc-sf04-d066-feo-hess-candidate.json"
    )
    assert _evaluate_notices(MORB, 1800.0, candidate, "wt") == (
        FEO_HESS_CANDIDATE_NOTICE,
        FE_HESS_ALKALI_UNSCORED_NOTICE,
        K_AL_OVERSEQUESTRATION_NOTICE,
        ANORTHITE_ROW_SENSITIVITY_UNSCORED_NOTICE,
        V2_MULTICOMPONENT_UNSCORED_NOTICE,
    )


def test_sulfur_results_carry_melt_composition_bias_notices() -> None:
    multicomponent = {
        "SiO2": 30.0,
        "TiO2": 2.0,
        "Al2O3": 15.0,
        "FeO": 4.0,
        "MgO": 15.0,
        "CaO": 10.0,
        "Na2O": 20.0,
        "K2O": 4.0,
    }
    result = evaluate_sulfur(
        multicomponent,
        1773.0,
        log10_fO2=-8.0,
        log10_fS2=-10.0,
        melt_pack=load_datapack(),
    )
    forwarded = tuple(
        (notice.code, notice.message)
        for notice in result.notices
        if notice.model == "openimcc-melt-pack"
    )
    assert forwarded == (
        ("alkali-bias", DEFAULT_ALKALI_NOTICE),
        ("na2o-activity-bias-unscored", DEFAULT_NA2O_NOTICE),
        ("k-al-over-sequestration-unscored", K_AL_OVERSEQUESTRATION_NOTICE),
        ("multicomponent-activity-pattern-unscored", DEFAULT_MULTICOMPONENT_NOTICE),
    )
    assert len({code for code, _message in forwarded}) == len(forwarded)

    k_al = evaluate_sulfur(
        {"SiO2": 60.4, "Al2O3": 26.1, "K2O": 7.4, "FeO": 4.0, "MgO": 2.1},
        1917.0,
        log10_fO2=-8.0,
        log10_fS2=-10.0,
        melt_pack=load_datapack(),
    )
    k_al_forwarded = tuple(
        (notice.code, notice.message)
        for notice in k_al.notices
        if notice.model == "openimcc-melt-pack"
        and notice.code.startswith("k-al-over-sequestration")
    )
    assert k_al_forwarded == (
        (
            "k-al-over-sequestration-unscored",
            K_AL_OVERSEQUESTRATION_NOTICE,
        ),
    )

    cao_sio2 = evaluate_sulfur(
        {"CaO": 50.0, "SiO2": 49.99, "FeO": 0.01},
        1873.0,
        log10_fO2=-8.0,
        log10_fS2=-10.0,
        melt_pack=load_datapack(),
    )
    cao_forwarded = tuple(
        (notice.code, notice.message)
        for notice in cao_sio2.notices
        if notice.model == "openimcc-melt-pack"
    )
    assert cao_forwarded == (
        ("cao-sio2-activity-bias-unscored", DEFAULT_CAO_SIO2_MODERATE_NOTICE),
    )

    # Preserve this chemistry check's score metadata through the existing
    # typed sulfur notice projection.
    binary_tio2 = {"CaO": 49.95, "TiO2": 49.95, "FeO": 0.1}
    v5 = load_datapack(PACKS / "imcc-sf04-d066-v5.json")
    scored_tio2 = evaluate_sulfur(
        binary_tio2,
        2278.0,
        log10_fO2=-8.0,
        log10_fS2=-10.0,
        melt_pack=v5,
    )
    scored_tio2_forwarded = tuple(
        notice
        for notice in scored_tio2.notices
        if notice.model == "openimcc-melt-pack"
        and notice.code.startswith("cao-tio2-activity-bias")
    )
    assert len(scored_tio2_forwarded) == 1
    assert scored_tio2_forwarded[0].code == "cao-tio2-activity-bias"
    assert scored_tio2_forwarded[0].message.startswith("cao-tio2-activity-bias:")

    unscored_tio2 = evaluate_sulfur(
        binary_tio2,
        2278.0,
        log10_fO2=-8.0,
        log10_fS2=-10.0,
        melt_pack=load_datapack(),
    )
    unscored_tio2_forwarded = tuple(
        notice
        for notice in unscored_tio2.notices
        if notice.model == "openimcc-melt-pack"
        and notice.code.startswith("cao-tio2-activity-bias")
    )
    assert len(unscored_tio2_forwarded) == 1
    assert unscored_tio2_forwarded[0].code == "cao-tio2-activity-bias-unscored"
    assert unscored_tio2_forwarded[0].message.startswith(
        "cao-tio2-activity-bias-unscored:"
    )

    v2 = load_datapack(PACKS / "imcc-sf04-d066-v2.json")
    unscored = evaluate_sulfur(
        multicomponent,
        1773.0,
        log10_fO2=-8.0,
        log10_fS2=-10.0,
        melt_pack=v2,
    )
    unscored_forwarded = tuple(
        (notice.code, notice.message)
        for notice in unscored.notices
        if notice.model == "openimcc-melt-pack"
    )
    assert unscored_forwarded == (
        ("alkali-bias", V2_ALKALI_NOTICE),
        ("na2o-activity-bias-unscored", V2_NA2O_UNSCORED_NOTICE),
        ("k-al-over-sequestration-unscored", K_AL_OVERSEQUESTRATION_NOTICE),
        ("multicomponent-activity-pattern-unscored", V2_MULTICOMPONENT_UNSCORED_NOTICE),
    )

    unscored_cao = evaluate_sulfur(
        {"CaO": 50.0, "SiO2": 49.99, "FeO": 0.01},
        1873.0,
        log10_fO2=-8.0,
        log10_fS2=-10.0,
        melt_pack=v2,
    )
    unscored_cao_forwarded = tuple(
        (notice.code, notice.message)
        for notice in unscored_cao.notices
        if notice.model == "openimcc-melt-pack"
    )
    assert unscored_cao_forwarded == (
        ("cao-sio2-activity-bias-unscored", V2_CAO_SIO2_UNSCORED_NOTICE),
    )

    feo_candidate = load_datapack(PACKS / "imcc-sf04-d066-feo-hess-candidate.json")
    candidate = evaluate_sulfur(
        multicomponent,
        1773.0,
        log10_fO2=-8.0,
        log10_fS2=-10.0,
        melt_pack=feo_candidate,
    )
    candidate_forwarded = tuple(
        (notice.code, notice.message)
        for notice in candidate.notices
        if notice.model == "openimcc-melt-pack"
    )
    assert candidate_forwarded == (
        ("alkali-bias-unscored", FE_HESS_ALKALI_UNSCORED_NOTICE),
        ("na2o-activity-bias-unscored", V2_NA2O_UNSCORED_NOTICE),
        ("k-al-over-sequestration-unscored", K_AL_OVERSEQUESTRATION_NOTICE),
        (
            "multicomponent-activity-pattern-unscored",
            V2_MULTICOMPONENT_UNSCORED_NOTICE,
        ),
    )


def test_sulfur_forwards_anorthite_row_sensitivity() -> None:
    composition = {"CaO": 1.0, "Al2O3": 1.0, "SiO2": 2.0}
    for pack, code, message in (
        (
            load_datapack(),
            "anorthite-row-sensitivity-unscored",
            ANORTHITE_ROW_SENSITIVITY_UNSCORED_NOTICE,
        ),
        (
            load_datapack(PACKS / "imcc-sf04-d066-v2.json"),
            "anorthite-row-sensitivity-unscored",
            ANORTHITE_ROW_SENSITIVITY_UNSCORED_NOTICE,
        ),
    ):
        result = evaluate_sulfur(
            composition,
            1933.0,
            log10_fO2=-8.0,
            log10_fS2=-10.0,
            melt_pack=pack,
        )
        forwarded = tuple(
            (notice.code, notice.message)
            for notice in result.notices
            if notice.model == "openimcc-melt-pack"
        )
        assert forwarded == ((code, message),)


def test_sulfur_keeps_closure_and_temperature_notices_on_melt_result() -> None:
    pack = load_datapack()
    cases = (
        ({"CaO": 1.0, "MgO": 1.0, "SiO2": 2.0}, 1668.0),
        ({"Na2O": 1.0, "SiO2": 1.0}, 1600.0),
    )
    melt_only_families = (
        "silicate-vapour-product-low-near-liquidus",
        "temperature-domain-extension",
        "low-temperature-uncertain",
    )
    for composition, temperature_K in cases:
        melt = evaluate(
            composition,
            temperature_K,
            pack=pack,
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )
        sulfur = evaluate_sulfur(
            composition,
            temperature_K,
            log10_fO2=-8.0,
            log10_fS2=-10.0,
            melt_pack=pack,
        )
        assert any(
            notice.startswith(melt_only_families)
            for notice in melt.labels.notices
        )
        assert not any(
            notice.code in melt_only_families for notice in sulfur.notices
        )

    fe_candidate = load_datapack(
        PACKS / "imcc-sf04-d066-feo-hess-candidate.json"
    )
    fe_melt = evaluate(MORB, 1800.0, pack=fe_candidate)
    fe_sulfur = evaluate_sulfur(
        MORB,
        1800.0,
        log10_fO2=-8.0,
        log10_fS2=-10.0,
        melt_pack=fe_candidate,
    )
    assert any(
        notice.startswith("feo-hess-candidate:")
        for notice in fe_melt.labels.notices
    )
    assert not any(notice.code == "feo-hess-candidate" for notice in fe_sulfur.notices)


@pytest.mark.bit_exact
def test_composition_envelope_notices_preserve_parent_commit_values(
    default_pack,
) -> None:
    gas_pack = load_gas_datapack()
    gas_species = ("SiO", "Mg", "Ca", "Al", "Na", "K")
    cases = (
        (
            {"CaO": 0.30, "MgO": 0.30, "Al2O3": 0.15, "SiO2": 0.25},
            1800.0,
            "silica-poor-cmas",
            {"CaO": 0.011256580157951076, "MgO": 0.20024473172590862,
             "SiO2": 0.001910380585691986},
            {"Mg": 4.9467336007303486e-06, "SiO": 2.2669794691621358e-08},
        ),
        (
            {"MgO": 0.70, "SiO2": 0.30},
            1900.0,
            "silica-poor-mgo-silicate",
            {"CaO": 0.0, "MgO": 0.3230236101693447,
             "SiO2": 0.005976691565097046},
            {"Mg": 8.223410966309126e-05, "SiO": 1.0806689991831996e-06},
        ),
        (
            {"CaO": 0.20, "MgO": 0.15, "Al2O3": 0.15, "SiO2": 0.45,
             "TiO2": 0.05},
            2000.0,
            "unscored-cmas-tio2",
            {"CaO": 0.00020460953646631727, "MgO": 0.012026749335101993,
             "SiO2": 0.23883243434857127},
            {"Mg": 2.4771288852455742e-05, "SiO": 0.0004971010460810162},
        ),
        (
            {"CaO": 0.25, "MgO": 0.15, "Al2O3": 0.15, "SiO2": 0.45},
            1800.0,
            None,
            {"CaO": 0.00021098530098813794, "MgO": 0.00822074651153771,
             "SiO2": 0.2105886532356731},
            {"Mg": 2.0308071349099494e-07, "SiO": 2.498979297106129e-06},
        ),
    )

    for case in cases:
        (
            composition,
            temperature_K,
            expected_rule,
            expected_activities,
            expected_pressures,
        ) = case
        melt = evaluate(
            composition,
            temperature_K,
            basis_type="mol",
            pack=default_pack,
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )
        activities = {
            name: float(melt.parent_activity[melt.parent_oxides.index(name)])
            for name in expected_activities
        }
        assert activities == expected_activities

        all_activities = {
            name: float(melt.parent_activity[index])
            for index, name in enumerate(melt.parent_oxides)
        }
        pressures = evaluate_gas(
            all_activities,
            temperature_K,
            1.0e-10,
            gas_pack,
            gas_species=gas_species,
        )
        assert {name: float(pressures[name]) for name in expected_pressures} == (
            expected_pressures
        )

        envelope_notices = tuple(
            notice
            for notice in melt.labels.notices
            if getattr(notice, "family", None) == "melt-composition-envelope"
        )
        if expected_rule is None:
            assert envelope_notices == ()
            continue

        assert len(envelope_notices) == 1
        notice = envelope_notices[0]
        expected_score = (
            "unscored" if expected_rule == "unscored-cmas-tio2" else "scored"
        )
        assert notice.score == expected_score
        assert notice.metadata["rule"] == expected_rule
        assert notice.metadata["score"] == expected_score
        assert notice.metadata["temperature_K"] == temperature_K
        descriptors = (
            ("SiO2", composition["SiO2"]),
            ("CaO", composition.get("CaO", 0.0)),
            ("MgO", composition.get("MgO", 0.0)),
            ("Al2O3", composition.get("Al2O3", 0.0)),
            ("TiO2", composition.get("TiO2", 0.0)),
        )
        for oxide, fraction in descriptors:
            assert notice.metadata[f"x_{oxide}"] == pytest.approx(fraction, rel=1e-6, abs=0)
            assert f"x({oxide})={fraction:.6g}" in str(notice)
        assert f"T={temperature_K:.6g} K" in str(notice)
        if expected_rule == "silica-poor-mgo-silicate":
            assert notice.metadata["MgO_to_SiO2"] == pytest.approx(7.0 / 3.0)
        if expected_score == "scored":
            assert "RMSE" in str(notice)
            assert str(notice).startswith("melt-composition-envelope:")
        else:
            assert "coverage only" in str(notice).lower()
            assert str(notice).startswith("melt-composition-envelope-unscored:")

    v5_pack = load_datapack(PACKS / "imcc-sf04-d066-v5.json")
    for composition, temperature_K, expected_rule, *_ in cases[:3]:
        melt = evaluate(
            composition,
            temperature_K,
            basis_type="mol",
            pack=v5_pack,
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )
        notice = next(
            notice
            for notice in melt.labels.notices
            if getattr(notice, "family", None) == "melt-composition-envelope"
        )
        assert notice.metadata["rule"] == expected_rule
        assert notice.score == "unscored"
        assert str(notice).startswith("melt-composition-envelope-unscored:")
        if expected_rule != "unscored-cmas-tio2":
            assert "this pack has not been scored" in str(notice)
        assert "RMSE" not in str(notice)
        assert "dex" not in str(notice)


_CMAS_AT_SIO2_CUT = {
    "CaO": 0.2,
    "MgO": 0.2,
    "Al2O3": 0.2,
    "SiO2": 0.4,
}
_CMAS_JUST_BELOW_SIO2_CUT = {
    "CaO": 0.201,
    "MgO": 0.2,
    "Al2O3": 0.2,
    "SiO2": 0.399,
}
_CMAS_LOW_SILICA = {
    "CaO": 0.30,
    "MgO": 0.30,
    "Al2O3": 0.15,
    "SiO2": 0.25,
}
_BINARY_MGO_SIO2 = {"MgO": 0.70, "SiO2": 0.30}


@pytest.mark.parametrize(
    ("composition", "temperature_K", "expected_rule"),
    [
        (_CMAS_AT_SIO2_CUT, 1800.0, None),
        (_CMAS_JUST_BELOW_SIO2_CUT, 1800.0, "silica-poor-cmas"),
        (_CMAS_LOW_SILICA, 1699.999, None),
        (_CMAS_LOW_SILICA, 1700.0, "silica-poor-cmas"),
        (_CMAS_LOW_SILICA, 1873.0, "silica-poor-cmas"),
        (_CMAS_LOW_SILICA, 1873.001, None),
        (_BINARY_MGO_SIO2, 1872.999, None),
        (_BINARY_MGO_SIO2, 1873.0, "silica-poor-mgo-silicate"),
        (_BINARY_MGO_SIO2, 1973.0, "silica-poor-mgo-silicate"),
        (_BINARY_MGO_SIO2, 1973.001, None),
        (
            {"CaO": 0.294, "MgO": 0.294, "Al2O3": 0.147, "SiO2": 0.245,
             "FeO": 0.02},
            1800.0,
            None,
        ),
        (
            {"CaO": 0.294, "MgO": 0.294, "Al2O3": 0.147, "SiO2": 0.245,
             "Na2O": 0.02},
            1800.0,
            None,
        ),
        (
            {"CaO": 0.294, "MgO": 0.294, "Al2O3": 0.147, "SiO2": 0.245,
             "MnO": 0.02},
            1800.0,
            None,
        ),
        (
            {"CaO": 0.294, "MgO": 0.294, "Al2O3": 0.147, "SiO2": 0.245,
             "TiO2": 0.02},
            1800.0,
            "unscored-cmas-tio2",
        ),
        (
            {"CaO": 0.288, "MgO": 0.288, "Al2O3": 0.144, "SiO2": 0.24,
             "TiO2": 0.02, "MnO": 0.02},
            1800.0,
            None,
        ),
    ],
)
def test_composition_envelope_family_and_inclusive_boundaries(
    default_pack, composition, temperature_K, expected_rule
) -> None:
    melt = evaluate(
        composition,
        temperature_K,
        basis_type="mol",
        pack=default_pack,
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    envelope_notices = tuple(
        notice
        for notice in melt.labels.notices
        if getattr(notice, "family", None) == "melt-composition-envelope"
    )
    expected_rules = () if expected_rule is None else (expected_rule,)
    assert tuple(
        notice.metadata["rule"] for notice in envelope_notices
    ) == expected_rules
    if expected_rule == "unscored-cmas-tio2":
        assert envelope_notices[0].score == "unscored"
        assert "coverage only" in str(envelope_notices[0]).lower()


def test_sulfur_forwards_composition_envelope_scored_and_unscored() -> None:
    composition = {"CaO": 0.30, "MgO": 0.30, "Al2O3": 0.15, "SiO2": 0.25}
    v5_pack = load_datapack(PACKS / "imcc-sf04-d066-v5.json")
    for pack, expected_code, expected_prefix in (
        (
            load_datapack(),
            "melt-composition-envelope",
            "melt-composition-envelope: silica-poor-cmas (scored)",
        ),
        (
            v5_pack,
            "melt-composition-envelope-unscored",
            "melt-composition-envelope-unscored: silica-poor-cmas",
        ),
    ):
        sulfur = evaluate_sulfur(
            composition,
            1800.0,
            log10_fO2=-8.0,
            log10_fS2=-10.0,
            melt_pack=pack,
        )
        forwarded = tuple(
            notice
            for notice in sulfur.notices
            if notice.code.startswith("melt-composition-envelope")
        )
        assert len(forwarded) == 1
        assert forwarded[0].code == expected_code
        assert forwarded[0].message.startswith(expected_prefix)
