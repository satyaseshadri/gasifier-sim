"""Checks that need no third-party solver."""
import pytest

import gasifier as g
from gasifier import thermo


def test_reference_enthalpies():
    # formation enthalpies at 298.15 K, kJ/mol (CODATA key values)
    assert thermo.h("CO2", 298.15) / 1000 == pytest.approx(-393.51, abs=0.05)
    assert thermo.h("H2O", 298.15) / 1000 == pytest.approx(-241.83, abs=0.05)
    assert thermo.h("CO", 298.15) / 1000 == pytest.approx(-110.53, abs=0.05)
    assert thermo.h("CH4", 298.15) / 1000 == pytest.approx(-74.6, abs=0.3)
    assert thermo.lhv("H2") / 1000 == pytest.approx(241.83, abs=0.05)
    assert thermo.lhv("CH4") / 1000 == pytest.approx(802.3, abs=0.5)


def test_balances_close():
    for case in ({}, {"carbon_conversion": 0.9, "methane_bypass": 0.03, "heat_loss_pct": 5.0},
                 {"mode": "fixed_T", "T_fixed_C": 850.0, "steam_fuel_ratio": 0.8, "o2_purity": 0.95}):
        r = g.run(case)
        assert r["element_balance_error"] < 1e-8
        assert r["energy_balance_error"] < 1e-6
        assert sum(r["dry_gas_vol_pct"].values()) == pytest.approx(100.0, abs=1e-3)


def test_complete_combustion_limit():
    """At ER = 1 with dry fuel the gas is CO2, H2O, N2 and the flame is hot."""
    r = g.run({"equivalence_ratio": 1.0, "moisture_wet_pct": 0.0})
    assert r["T_exit_C"] > 1700
    assert r["cold_gas_efficiency_lhv_pct"] < 12


def test_trends():
    lo, hi = g.run({"equivalence_ratio": 0.25}), g.run({"equivalence_ratio": 0.40})
    assert hi["T_exit_C"] > lo["T_exit_C"]
    assert hi["gas_lhv_MJ_per_Nm3"] < lo["gas_lhv_MJ_per_Nm3"]
    loss = g.run({"equivalence_ratio": 0.40, "heat_loss_pct": 10.0})
    assert loss["T_exit_C"] < hi["T_exit_C"]
    by = g.run({"methane_bypass": 0.05})
    assert by["dry_gas_vol_pct"]["CH4"] > g.run({})["dry_gas_vol_pct"]["CH4"]


def test_input_errors():
    with pytest.raises(g.InputError):
        g.run({"equivalence_ratio": 5})
    with pytest.raises(g.InputError):
        g.run({"nonsense": 1})
    with pytest.raises(g.InputError):
        g.run({"carbon_conversion": 0.5, "methane_bypass": 0.3, "C": 50, "H": 0.5})


def test_sweep_reports_failures_without_stopping():
    rows = g.sweep({}, "equivalence_ratio", [0.2, 0.3, 9.0])
    assert "result" in rows[0] and "error" in rows[2]
