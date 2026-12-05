from __future__ import annotations

import math

import numpy as np
import pytest

from openimcc import ImccMQMCandidateNonconvexError
from openimcc.kernel import _mqm_multicomponent_pool_state
from openimcc.model import evaluate
from openimcc.profiles import load_profile


_TEMPERATURES_K = (
    1500.0, 1600.0, 1700.0, 1800.0, 1900.0,
    2000.0, 2100.0, 2200.0, 2300.0,
)

_EXPECTED_LOG10_ACTIVITIES = (
    (-3.550128333548, -0.717704676343, -1.433922192728, -1.645793264553),
    (-3.204488899577, -0.670075037464, -1.253402433688, -1.742026766121),
    (-2.898139012996, -0.637795681584, -1.107924271988, -1.820792933011),
    (-2.755588498223, -0.712348641531, -1.069589431019, -1.713679231916),
    (-2.681150162740, -0.728912656900, -0.935245289461, -1.676605095728),
    (-2.452616058702, -0.703504167362, -0.855030151567, -1.723721017238),
    (-2.347517925330, -0.777565973591, -0.840388743322, -1.638509729611),
    (-2.148095065562, -0.746204666117, -0.787540345062, -1.680889975945),
    (-2.158904639785, -0.764439107303, -0.710981798592, -1.607501020669),
    (-3.508928657311, -0.705886180745, -1.440734917635, -1.667595554238),
    (-1.764479421099, -3.167315885456, -0.969943360547, -1.653679103547, -1.411035005719),
    (-1.692949176238, -2.927382316520, -0.917740672617, -1.546511946558, -1.442345766541),
    (-1.629140632859, -2.709894684033, -0.875374721995, -1.453675651748, -1.472355211449),
    (-1.571438610376, -2.511837090878, -0.841193169395, -1.372957680314, -1.501077855673),
    (-1.518704040080, -2.330828382125, -0.813799601179, -1.302543190841, -1.528478000167),
    (-1.470098273849, -2.164979605215, -0.792037421288, -1.240937290238, -1.554472008523),
    (-1.424969675117, -2.012783598775, -0.774960825767, -1.186908359121, -1.578933380755),
    (-1.961063941384, -3.319499304296, -0.991997745672, -1.830943493690, -1.747444179158),
    (-1.880282816233, -3.029527212753, -0.919283313453, -1.696595767354, -1.773049093314),
    (-1.808587057633, -2.771393694731, -0.861862656040, -1.581538249679, -1.798004689084),
    (-1.702216711451, -3.135255029836, -0.962137419639, -9.473479313607, -1.682895275043, -6.871127033397, -1.225742726329),
    (-1.612448091766, -2.826082614174, -0.898817433216, -8.823500779163, -1.559046764887, -6.131108327513, -1.348982327907),
    (-1.540679340460, -2.538922979799, -0.846753396287, -8.270868309287, -1.449138572312, -5.500556943100, -1.473148288146),
    (-1.342390760423, -2.651939791168, -0.911506612533, -7.915642961863, -1.486762639736, -5.586307198004, -1.227341790334),
    (-1.456099022399, -2.359953638296, -0.821622929677, -7.911493477795, -1.314952064317, -5.033628536925, -1.375583275297),
    (-1.406321039782, -2.124408182283, -0.790415097373, -7.433014964497, -1.236917544976, -4.581964968925, -1.486088731543),
    (-1.885972230751, -3.856632602248, -1.169484604911, -10.886994759192, -2.086982913657, -9.736409716664, -1.198826768124),
    (-1.785536973116, -3.473224137750, -1.071731393833, -10.087657636744, -1.917582469107, -8.506034662526, -1.314740334630),
    (-1.932722549232, -3.065860486816, -0.909563783614, -9.831791102574, -1.680584653756, -7.166045068166, -1.486698256013),
    (-1.648641985194, -3.146459767791, -0.979845042488, -9.319664033235, -1.703779513220, -6.918059677738, -1.216095314763),
)


def _equivalence_grid() -> list[tuple[str, dict[str, float], float]]:
    cases = []
    for index in range(10):
        cao = 0.24 + 0.01 * (index % 4)
        mgo = 0.34 - 0.01 * (index % 4)
        feo = 0.04 + 0.005 * (index % 3)
        composition = {
            "CaO": cao,
            "MgO": mgo,
            "FeO": feo,
            "SiO2": 1.0 - cao - mgo - feo,
        }
        cases.append(("mqm-candidate-v2", composition, _TEMPERATURES_K[index % 9]))
    for index in range(10):
        cao = 0.27 + 0.004 * index
        mgo = 0.25 - 0.0025 * index
        alumina = 0.08 + 0.0015 * index
        feo = 0.04 + 0.001 * index
        composition = {
            "CaO": cao,
            "MgO": mgo,
            "Al2O3": alumina,
            "FeO": feo,
            "SiO2": 1.0 - cao - mgo - alumina - feo,
        }
        cases.append(("mqm-candidate-v3", composition, _TEMPERATURES_K[(index + 2) % 9]))
    for index in range(10):
        cao = 0.26 + 0.01 * (index % 3)
        mgo = 0.23 - 0.005 * (index % 4)
        alumina = 0.08 + 0.005 * (index % 4)
        feo = 0.04 + 0.002 * (index % 3)
        na2o = 0.008 + 0.001 * (index % 3)
        k2o = 0.004 + 0.001 * (index % 4)
        composition = {
            "CaO": cao,
            "MgO": mgo,
            "Al2O3": alumina,
            "FeO": feo,
            "Na2O": na2o,
            "K2O": k2o,
            "SiO2": 1.0 - cao - mgo - alumina - feo - na2o - k2o,
        }
        cases.append(("mqm-candidate-v4", composition, _TEMPERATURES_K[(index + 3) % 9]))
    return cases


def test_candidate_activities_match_reference_grid() -> None:
    """The log10 activity literals were captured from the parent commit."""
    cases = _equivalence_grid()
    assert len(cases) == len(_EXPECTED_LOG10_ACTIVITIES) == 30
    assert len({tuple(sorted(composition.items())) for _, composition, _ in cases}) == 30
    for (profile, composition, temperature), expected in zip(
        cases, _EXPECTED_LOG10_ACTIVITIES, strict=True
    ):
        result = evaluate(
            composition,
            temperature,
            profile=profile,
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )
        names = sorted(composition)
        actual = tuple(math.log10(result.activity(name)) for name in names)
        np.testing.assert_allclose(actual, expected, rtol=0.0, atol=1.0e-9)


_EDGE_REFERENCE_CASES = (
    (
        "near-gap neighbour",
        "mqm-candidate-v2",
        {"CaO": 0.297431, "MgO": 0.135613, "SiO2": 0.563640, "Al2O3": 0.003316},
        1726.15,
        (-3.982849636435, -3.903014839364, -3.102754569334, -0.061938050085),
    ),
    (
        "CaO-SiO2 orthosilicate",
        "mqm-candidate-v3",
        {"CaO": 2.0 / 3.0, "SiO2": 1.0 / 3.0},
        2073.0,
        (-0.968969321773, -2.887009827978),
    ),
    (
        "MgO-SiO2 orthosilicate",
        "mqm-candidate-v3",
        {"MgO": 2.0 / 3.0, "SiO2": 1.0 / 3.0},
        2073.0,
        (-0.761350529202, -1.085605767418),
    ),
    (
        "Na2O-SiO2 at XSiO2=0.5",
        "mqm-candidate-v4",
        {"Na2O": 0.5, "SiO2": 0.5},
        1900.0,
        (-4.059805231925, -1.833961198155),
    ),
    (
        "Na2O-SiO2 at XSiO2=0.6",
        "mqm-candidate-v4",
        {"Na2O": 0.4, "SiO2": 0.6},
        1900.0,
        (-5.235975534134, -0.861671042177),
    ),
    (
        "Na2O-SiO2 at XSiO2=0.7",
        "mqm-candidate-v4",
        {"Na2O": 0.3, "SiO2": 0.7},
        1900.0,
        (-6.212315999720, -0.327862004426),
    ),
    (
        "K2O-SiO2 at XSiO2=0.5",
        "mqm-candidate-v4",
        {"K2O": 0.5, "SiO2": 0.5},
        1900.0,
        (-5.200892737575, -2.170581479165),
    ),
    (
        "K2O-SiO2 at XSiO2=0.6",
        "mqm-candidate-v4",
        {"K2O": 0.4, "SiO2": 0.6},
        1900.0,
        (-6.058248986717, -1.479268547563),
    ),
    (
        "K2O-SiO2 at XSiO2=0.7",
        "mqm-candidate-v4",
        {"K2O": 0.3, "SiO2": 0.7},
        1900.0,
        (-7.375457760133, -0.772992117245),
    ),
    (
        "FeO-SiO2",
        "mqm-candidate-v3",
        {"FeO": 0.5, "SiO2": 0.5},
        1900.0,
        (-0.408312874949, -0.048140001478),
    ),
    (
        "Hashimoto-like melt",
        "mqm-candidate-v3",
        {"CaO": 0.03, "Al2O3": 0.03, "MgO": 0.42, "FeO": 0.14, "SiO2": 0.38},
        2073.0,
        (-2.252071374738, -4.980758338182, -0.660122171193, -1.267816752585, -0.538783269904),
    ),
    (
        "trace Na2O and K2O",
        "mqm-candidate-v4",
        {
            "CaO": 0.30, "MgO": 0.24, "Al2O3": 0.10, "FeO": 0.04,
            "Na2O": 1.0e-6, "K2O": 1.0e-6, "SiO2": 0.319998,
        },
        1900.0,
        (-1.597908895658, -2.440140722387, -0.909365362213, -15.904053933651, -1.377184593948, -14.228286688298, -1.763846469521),
    ),
)


def test_candidate_edge_activities_match_parent_reference() -> None:
    """These parent-commit log10 activity literals cover binary and edge feeds."""
    for _label, profile, composition, temperature, expected in _EDGE_REFERENCE_CASES:
        result = evaluate(
            composition,
            temperature,
            profile=profile,
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )
        names = sorted(composition)
        actual = tuple(math.log10(result.activity(name)) for name in names)
        np.testing.assert_allclose(actual, expected, rtol=0.0, atol=1.0e-9)


@pytest.mark.parametrize(
    ("profile", "composition", "temperature"),
    (
        (
            "mqm-candidate-v4",
            {"Na2O": 0.5, "Al2O3": 0.5, "SiO2": 3.0},
            1473.0,
        ),
        (
            "mqm-candidate-v4",
            {"Na2O": 0.5, "Al2O3": 0.5, "SiO2": 3.0},
            1773.0,
        ),
        (
            "mqm-candidate-v2",
            {"CaO": 0.137340, "MgO": 0.274521, "SiO2": 0.584947, "Al2O3": 0.003192},
            1722.15,
        ),
        (
            "mqm-candidate-v3",
            {"CaO": 0.15, "SiO2": 0.85},
            2073.0,
        ),
        (
            "mqm-candidate-v3",
            {"MgO": 0.15, "SiO2": 0.85},
            2073.0,
        ),
    ),
    ids=("albite-1473", "albite-1773", "negative-tpd", "cao-high-silica", "mgo-high-silica"),
)
def test_nonconvex_candidate_edges_keep_their_refusal(
    profile: str,
    composition: dict[str, float],
    temperature: float,
) -> None:
    with pytest.raises(ImccMQMCandidateNonconvexError) as refusal:
        evaluate(
            composition,
            temperature,
            profile=profile,
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )
    assert refusal.value.code == "imcc_mqm_candidate_nonconvex"


@pytest.mark.parametrize(
    ("profile", "pool_moles"),
    (
        (
            "mqm-candidate-v2",
            {"CaO": 0.24, "MgO": 0.34, "FeO": 0.045, "SiO2": 0.375},
        ),
        (
            "mqm-candidate-v3",
            {
                "CaO": 0.30, "MgO": 0.23, "FeO": 0.05,
                "AlO1.5": 0.10, "SiO2": 0.32,
            },
        ),
        (
            "mqm-candidate-v4",
            {
                "CaO": 0.27, "MgO": 0.225, "FeO": 0.042,
                "AlO1.5": 0.085, "NaO0.5": 0.018,
                "KO0.5": 0.010, "SiO2": 0.364,
            },
        ),
    ),
)
def test_multicomponent_pool_hessian_matches_finite_difference(
    profile: str,
    pool_moles: dict[str, float],
) -> None:
    temperature = 1900.0
    block = load_profile(profile).melt_pack.mqm_candidate
    assert block is not None
    amounts = np.asarray(
        [pool_moles.get(name, 0.0) for name in block.free_pool], dtype=float
    )
    _g, _mu, hessian, _equivalent, _enthalpy = (
        _mqm_multicomponent_pool_state(amounts, temperature, block)
    )
    finite_difference = np.zeros_like(hessian)
    total = float(np.sum(amounts))
    for column in np.flatnonzero(amounts > 0.0):
        step = min(total * 1.0e-5, float(amounts[column]) * 0.25)
        plus = amounts.copy()
        minus = amounts.copy()
        plus[column] += step
        minus[column] -= step
        mu_plus = _mqm_multicomponent_pool_state(
            plus, temperature, block, with_hessian=False
        )[1]
        mu_minus = _mqm_multicomponent_pool_state(
            minus, temperature, block, with_hessian=False
        )[1]
        finite_difference[:, column] = (mu_plus - mu_minus) / (2.0 * step)
    finite_difference = 0.5 * (finite_difference + finite_difference.T)
    np.testing.assert_allclose(hessian, finite_difference, rtol=2.0e-4, atol=0.2)
