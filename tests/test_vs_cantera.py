"""Independent check of the pure-Python solver against Cantera (skipped when Cantera is absent)."""
import pytest

import gasifier as g
from gasifier import thermo
from gasifier.model import _streams, normalize

ct = pytest.importorskip("cantera")

MAJOR = ["H2", "CO", "CO2", "CH4", "H2O", "N2"]

TP_CASES = [  # (inputs, T K, P Pa)
    ({}, 900.0, 101325.0),
    ({}, 1100.0, 101325.0),
    ({"equivalence_ratio": 0.2, "moisture_wet_pct": 25.0}, 1000.0, 101325.0),
    ({"equivalence_ratio": 0.45}, 1400.0, 101325.0),
    ({"o2_purity": 0.95, "steam_fuel_ratio": 0.6, "equivalence_ratio": 0.25}, 1150.0, 101325.0),
    ({"o2_purity": 1.0, "steam_fuel_ratio": 0.3, "equivalence_ratio": 0.4}, 1700.0, 30e5),
    ({"equivalence_ratio": 1.1}, 2200.0, 101325.0),
]


def _ct_gas():
    full = ct.Solution("gri30.yaml")
    sp = [full.species(n) for n in g.DEFAULT_SPECIES]
    return ct.Solution(thermo="ideal-gas", species=sp)


@pytest.mark.parametrize("inputs,T,P", TP_CASES)
def test_tp_equilibrium_matches_cantera(inputs, T, P):
    x, _ = normalize(inputs)
    el = _streams(x)["elements"]
    mine = g.equilibrate_TP(el, T, P)
    seed = g.equilibrate_TP(el, 2600.0, P)          # same elements, different state
    gas = _ct_gas()
    gas.TPX = T, P, {k: v for k, v in seed.items() if v > 0}
    gas.equilibrate("TP")
    tot = sum(mine.values())
    for s in MAJOR:
        assert mine[s] / tot == pytest.approx(gas[s].X[0], abs=2e-6, rel=1e-4), s


@pytest.mark.parametrize("inputs", [
    {}, {"equivalence_ratio": 0.25, "moisture_wet_pct": 10.0},
    {"o2_purity": 0.95, "steam_fuel_ratio": 0.5, "equivalence_ratio": 0.3},
    {"equivalence_ratio": 0.35, "T_oxidant_C": 300.0, "pressure_bar": 10.0},
])
def test_adiabatic_temperature_matches_cantera(inputs):
    """Pure-equilibrium adiabatic case: Cantera HP equilibrium from the same inlet enthalpy."""
    case = dict(inputs, ash=0.0, S=0.0, carbon_conversion=1.0, methane_bypass=0.0, heat_loss_pct=0.0)
    r = g.run(case)
    x, _ = normalize(case)
    st = _streams(x)
    seed = g.equilibrate_TP(st["elements"], 2000.0, x["pressure_bar"] * 1e5)
    gas = _ct_gas()
    gas.TPX = 2000.0, x["pressure_bar"] * 1e5, {k: v for k, v in seed.items() if v > 0}
    mass = sum(st["elements"][e] * thermo.ATOMIC_MASS[e] / 1000.0 for e in st["elements"])
    gas.HP = st["H_in"] / mass, x["pressure_bar"] * 1e5
    gas.equilibrate("HP")
    assert r["T_exit_C"] + 273.15 == pytest.approx(gas.T, abs=0.5)
    for s in ["H2", "CO", "CO2", "CH4", "N2"]:
        assert r["wet_gas_vol_pct"][s] / 100 == pytest.approx(gas[s].X[0], abs=5e-5), s
