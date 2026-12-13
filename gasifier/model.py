"""Equilibrium gasifier model with stated corrections.

Basis: 1 kg of dry fuel (ash included). Steady state, single well-mixed exit.

Model
-----
1. Fuel is defined by its dry ultimate analysis, moisture and higher heating
   value. Its formation enthalpy follows from the HHV.
2. A fraction X_c of fuel carbon is gasified; the rest leaves as char
   (graphite properties) at the exit temperature.
3. A fraction f_CH4 of fuel carbon leaves as methane that does not take part
   in the equilibrium (methane bypass; represents pyrolysis methane that
   survives the reduction zone).
4. The remaining elements reach gas-phase chemical equilibrium at the exit
   temperature and pressure.
5. Exit temperature closes the energy balance (adiabatic mode with a stated
   heat loss), or is fixed by the user (the heat duty is then reported).

Corrections 2, 3 and the heat loss are inputs. They are not fitted inside the
code. With X_c = 1, f_CH4 = 0 and no heat loss the model is pure equilibrium.

Sulphur is carried as an inert solid with the ash. Tar is not modelled.
"""
import math

from . import thermo
from .equilibrium import DEFAULT_SPECIES, EquilibriumError, equilibrate_TP

AIR_O2 = 0.2095          # dry air mole fractions
AIR_AR_PER_N2 = 0.0093 / 0.7812
NM3_PER_MOL = 0.022414   # normal cubic metre per mol (0 C, 101.325 kPa)

DEFAULT_INPUTS = {
    "fuel_name": "user fuel",
    # dry basis, wt %
    "C": 50.0, "H": 6.0, "O": 43.0, "N": 0.2, "S": 0.0, "ash": 0.8,
    "moisture_wet_pct": 15.0,        # kg water per 100 kg wet fuel
    "hhv_dry_MJ_kg": None,           # None -> Channiwala-Parikh correlation
    "equivalence_ratio": 0.30,       # O2 supplied / stoichiometric O2 of the dry fuel
    "air_fuel_ratio": None,          # kg oxidant per kg DRY fuel; overrides equivalence_ratio when set
    "o2_purity": AIR_O2,             # mole fraction O2 in the oxidant (0.2095 = air)
    "steam_fuel_ratio": 0.0,         # kg steam per kg dry fuel
    "T_oxidant_C": 25.0,
    "T_steam_C": 150.0,
    "pressure_bar": 1.01325,
    "carbon_conversion": 1.0,        # X_c
    "methane_bypass": 0.0,           # f_CH4, fraction of fuel carbon
    "heat_loss_pct": 0.0,            # % of fuel HHV (dry basis)
    "cp_ash_J_kgK": 840.0,           # assumed constant
    "mode": "adiabatic",             # "adiabatic" or "fixed_T"
    "T_fixed_C": 800.0,
}

INPUT_DOC = {
    "C": "carbon, wt % dry", "H": "hydrogen, wt % dry", "O": "oxygen, wt % dry",
    "N": "nitrogen, wt % dry", "S": "sulphur, wt % dry", "ash": "ash, wt % dry",
    "moisture_wet_pct": "moisture, % of wet fuel mass",
    "hhv_dry_MJ_kg": "higher heating value of dry fuel, MJ/kg (blank = correlation)",
    "equivalence_ratio": "oxygen supplied / stoichiometric oxygen",
    "air_fuel_ratio": "kg oxidant per kg dry fuel (overrides equivalence ratio)",
    "o2_purity": "mole fraction of O2 in the oxidant (0.2095 = air)",
    "steam_fuel_ratio": "kg steam per kg dry fuel",
    "T_oxidant_C": "oxidant inlet temperature, C", "T_steam_C": "steam inlet temperature, C",
    "pressure_bar": "pressure, bar abs",
    "carbon_conversion": "fraction of fuel carbon gasified (0-1)",
    "methane_bypass": "fraction of fuel carbon leaving as non-equilibrium CH4 (0-1)",
    "heat_loss_pct": "heat loss, % of dry-fuel HHV",
    "cp_ash_J_kgK": "ash specific heat, J/(kg K)",
    "mode": "adiabatic or fixed_T", "T_fixed_C": "exit temperature in fixed_T mode, C",
}

RANGES = {
    "moisture_wet_pct": (0.0, 60.0), "equivalence_ratio": (0.0, 1.2), "o2_purity": (0.15, 1.0),
    "steam_fuel_ratio": (0.0, 3.0), "T_oxidant_C": (0.0, 900.0), "T_steam_C": (100.0, 900.0),
    "pressure_bar": (0.5, 80.0), "carbon_conversion": (0.3, 1.0), "methane_bypass": (0.0, 0.3),
    "heat_loss_pct": (0.0, 30.0), "T_fixed_C": (400.0, 2000.0),
}


class InputError(ValueError):
    pass


def hhv_channiwala_parikh(C, H, O, N, S, ash):
    """HHV of a dry solid fuel, MJ/kg, from the dry ultimate analysis in wt %.

    Channiwala and Parikh, Fuel 81 (2002) 1051-1063.
    """
    return 0.3491 * C + 1.1783 * H + 0.1005 * S - 0.1034 * O - 0.0151 * N - 0.0211 * ash


def normalize(inputs=None):
    """Merge with defaults and validate. Returns (inputs, warnings)."""
    x = dict(DEFAULT_INPUTS)
    for k, v in (inputs or {}).items():
        if k not in DEFAULT_INPUTS:
            raise InputError("unknown input '%s'" % k)
        if v == "":
            v = None
        x[k] = v
    warnings = []
    for k in ("C", "H", "O", "N", "S", "ash"):
        x[k] = float(x[k])
        if x[k] < 0:
            raise InputError("%s must not be negative" % k)
    total = sum(x[k] for k in ("C", "H", "O", "N", "S", "ash"))
    if total <= 0 or x["C"] <= 0:
        raise InputError("fuel analysis needs a positive carbon content")
    if abs(total - 100.0) > 0.05:
        if abs(total - 100.0) > 2.0:
            warnings.append("Ultimate analysis sums to %.2f %%; it was rescaled to 100 %%." % total)
        for k in ("C", "H", "O", "N", "S", "ash"):
            x[k] *= 100.0 / total
    for k, (lo, hi) in RANGES.items():
        if x[k] is None:
            continue
        x[k] = float(x[k])
        if not (lo <= x[k] <= hi):
            raise InputError("%s = %g is outside the accepted range %g to %g" % (k, x[k], lo, hi))
    for k in ("hhv_dry_MJ_kg", "air_fuel_ratio"):
        if x[k] is not None:
            x[k] = float(x[k])
            if x[k] <= 0:
                raise InputError("%s must be positive" % k)
    if x["mode"] not in ("adiabatic", "fixed_T"):
        raise InputError("mode must be 'adiabatic' or 'fixed_T'")
    if x["methane_bypass"] > x["carbon_conversion"]:
        raise InputError("methane_bypass cannot exceed carbon_conversion")
    return x, warnings


def _streams(x):
    """Molar inventories per kg dry fuel and the inlet enthalpy."""
    T0 = thermo.T_REF
    am = thermo.ATOMIC_MASS
    nC = x["C"] * 10.0 / am["C"]
    nH = x["H"] * 10.0 / am["H"]
    nO = x["O"] * 10.0 / am["O"]
    nN = x["N"] * 10.0 / am["N"]
    nS = x["S"] * 10.0 / am["S"]
    m = x["moisture_wet_pct"] / 100.0
    kg_w = m / (1.0 - m)
    n_w = kg_w / thermo.molar_mass("H2O")
    n_steam = x["steam_fuel_ratio"] / thermo.molar_mass("H2O")

    o2_stoich = nC + nH / 4.0 + nS - nO / 2.0
    y = x["o2_purity"]
    inert = 1.0 - y
    y_n2 = inert / (1.0 + AIR_AR_PER_N2)
    y_ar = inert - y_n2
    mm_ox = y * thermo.molar_mass("O2") + y_n2 * thermo.molar_mass("N2") + y_ar * thermo.molar_mass("AR")
    if x["air_fuel_ratio"] is not None:
        n_ox = x["air_fuel_ratio"] / mm_ox
        er = n_ox * y / o2_stoich
    else:
        er = x["equivalence_ratio"]
        n_ox = er * o2_stoich / y
    n_o2, n_n2, n_ar = n_ox * y, n_ox * y_n2, n_ox * y_ar

    hhv_corr = hhv_channiwala_parikh(x["C"], x["H"], x["O"], x["N"], x["S"], x["ash"])
    hhv = x["hhv_dry_MJ_kg"] if x["hhv_dry_MJ_kg"] is not None else hhv_corr
    hhv_J = hhv * 1e6
    h_h2o_liq = thermo.h("H2O", T0) - thermo.H_VAP_H2O_298
    # fuel + O2 -> CO2 + H2O(l) + N2 (+ S treated as inert): hf_fuel = HHV + sum(products)
    hf_fuel = hhv_J + nC * thermo.h("CO2", T0) + 0.5 * nH * h_h2o_liq
    lhv_J = hhv_J - 0.5 * nH * thermo.H_VAP_H2O_298

    T_ox = x["T_oxidant_C"] + 273.15
    T_st = x["T_steam_C"] + 273.15
    H_in = (hf_fuel + n_w * h_h2o_liq
            + n_o2 * thermo.h("O2", T_ox) + n_n2 * thermo.h("N2", T_ox) + n_ar * thermo.h("AR", T_ox)
            + n_steam * thermo.h("H2O", T_st))

    Xc, f = x["carbon_conversion"], x["methane_bypass"]
    n_ch4_by = nC * f
    n_char = nC * (1.0 - Xc)
    elements = {
        "C": nC * (Xc - f),
        "H": nH + 2.0 * (n_w + n_steam) - 4.0 * n_ch4_by,
        "O": nO + n_w + n_steam + 2.0 * n_o2,
        "N": nN + 2.0 * n_n2,
        "Ar": n_ar,
    }
    if elements["H"] <= 0:
        raise InputError("methane_bypass removes more hydrogen than the feed contains")
    total_in = {"C": nC, "H": nH + 2.0 * (n_w + n_steam), "O": elements["O"], "N": elements["N"], "Ar": n_ar}
    return {
        "nC": nC, "n_w": n_w, "n_steam": n_steam, "o2_stoich": o2_stoich, "er": er,
        "n_ox": n_ox, "kg_ox": n_ox * mm_ox, "hhv_J": hhv_J, "lhv_J": lhv_J, "hhv_corr": hhv_corr,
        "hf_fuel": hf_fuel, "H_in": H_in, "n_ch4_by": n_ch4_by, "n_char": n_char,
        "elements": elements, "total_in": total_in, "kg_ash": (x["ash"] + x["S"]) / 100.0,
        "Q_loss": x["heat_loss_pct"] / 100.0 * hhv_J,
    }


def _h_out(x, st, T, n):
    """Enthalpy of everything leaving at T, J per kg dry fuel (heat loss excluded)."""
    H = sum(v * thermo.h(s, T) for s, v in n.items() if v > 0.0)
    H += st["n_ch4_by"] * thermo.h("CH4", T)
    H += st["n_char"] * thermo.h("C(gr)", T)
    H += st["kg_ash"] * x["cp_ash_J_kgK"] * (T - thermo.T_REF)
    return H


def run(inputs=None, species=None):
    """Solve one case. Returns a result dict (all figures per kg of dry fuel)."""
    x, warnings = normalize(inputs)
    st = _streams(x)
    P = x["pressure_bar"] * 1e5
    species = list(species or DEFAULT_SPECIES)
    state = {"n": None}

    def eq(T):
        state["n"] = equilibrate_TP(st["elements"], T, P, species, guess=state["n"])
        return state["n"]

    def resid(T):
        return _h_out(x, st, T, eq(T)) + st["Q_loss"] - st["H_in"]

    if x["mode"] == "fixed_T":
        T = x["T_fixed_C"] + 273.15
        n = eq(T)
        duty = _h_out(x, st, T, n) + st["Q_loss"] - st["H_in"]   # > 0: heat must be supplied
    else:
        lo, hi = 450.0, 3400.0
        f_lo, f_hi = resid(lo), resid(hi)
        if f_lo > 0 or f_hi < 0:
            raise InputError("energy balance has no solution between %.0f and %.0f K; "
                             "check equivalence ratio, moisture and heat loss" % (lo, hi))
        for _ in range(200):
            T = 0.5 * (lo + hi)
            fm = resid(T)
            if fm > 0:
                hi = T
            else:
                lo = T
            if hi - lo < 1e-4:
                break
        T = 0.5 * (lo + hi)
        n = eq(T)
        duty = 0.0

    # --- product gas -------------------------------------------------------
    gas = dict(n)
    gas["CH4"] = gas.get("CH4", 0.0) + st["n_ch4_by"]
    n_wet = sum(gas.values())
    n_dry = n_wet - gas["H2O"]
    wet = {s: 100.0 * v / n_wet for s, v in gas.items()}
    dry = {s: 100.0 * v / n_dry for s, v in gas.items() if s != "H2O"}

    lhv_gas = sum(v * thermo.lhv(s) for s, v in gas.items() if s != "H2O")     # J/kg fuel
    hhv_gas = sum(v * thermo.hhv(s) for s, v in gas.items() if s != "H2O")
    v_dry = n_dry * NM3_PER_MOL
    cge_lhv = lhv_gas / st["lhv_J"]
    cge_hhv = hhv_gas / st["hhv_J"]

    # --- closures ----------------------------------------------------------
    table = thermo.load()
    out_el = {e: 0.0 for e in st["total_in"]}
    for s, v in gas.items():
        for e, k in table[s]["composition"].items():
            out_el[e] += k * v
    out_el["C"] += st["n_char"]
    el_err = max(abs(out_el[e] - v) / v for e, v in st["total_in"].items() if v > 0)
    H_out_total = _h_out(x, st, T, n) + st["Q_loss"] - duty
    en_err = abs(H_out_total - st["H_in"]) / st["hhv_J"]

    # --- carbon activity (Boudouard, 2CO = C + CO2) --------------------------
    a_c = None
    if n.get("CO", 0.0) > 0 and n.get("CO2", 0.0) > 0:
        ntot = sum(n.values()) + st["n_ch4_by"]
        p_co = n["CO"] / ntot * P / thermo.P_REF
        p_co2 = n["CO2"] / ntot * P / thermo.P_REF
        ln_k = -(thermo.g0_RT("C(gr)", T) + thermo.g0_RT("CO2", T) - 2.0 * thermo.g0_RT("CO", T))
        a_c = math.exp(min(ln_k, 700.0)) * p_co * p_co / p_co2
    if a_c is not None and a_c > 1.0:
        warnings.append("Carbon activity is %.2f (> 1): solid carbon is thermodynamically stable at "
                        "these conditions. A gas-only equilibrium overstates carbon conversion here; "
                        "lower carbon_conversion or raise the oxidant or steam." % a_c)
    if a_c is not None and a_c < 1.0 and x["carbon_conversion"] < 1.0:
        warnings.append("Carbon activity is %.2f (< 1): equilibrium would gasify the remaining char. "
                        "The carbon_conversion input is a kinetic limit, not an equilibrium result." % a_c)
    if x["hhv_dry_MJ_kg"] is not None and abs(x["hhv_dry_MJ_kg"] - st["hhv_corr"]) / st["hhv_corr"] > 0.10:
        warnings.append("Entered HHV (%.2f MJ/kg) differs from the Channiwala-Parikh estimate "
                        "(%.2f MJ/kg) by more than 10 %%." % (x["hhv_dry_MJ_kg"], st["hhv_corr"]))
    T_C = T - 273.15
    for s in species:
        sp = table[s]
        if gas.get(s, 0.0) > 0 and not (sp["T_low"] <= T <= sp["T_high"]):
            warnings.append("Exit temperature is outside the property range of %s." % s)
            break

    r6 = lambda v: float("%.6g" % v)
    return {
        "inputs": x,
        "converged": True,
        "T_exit_C": r6(T_C),
        "heat_duty_MJ_per_kg": r6(duty / 1e6),
        "equivalence_ratio": r6(st["er"]),
        "oxidant_kg_per_kg": r6(st["kg_ox"]),
        "steam_fuel_ratio": x["steam_fuel_ratio"],
        "o2_stoich_mol_per_kg": r6(st["o2_stoich"]),
        "fuel_hhv_dry_MJ_kg": r6(st["hhv_J"] / 1e6),
        "fuel_hhv_source": "input" if x["hhv_dry_MJ_kg"] is not None else "Channiwala-Parikh correlation",
        "fuel_lhv_dry_MJ_kg": r6(st["lhv_J"] / 1e6),
        "dry_gas_vol_pct": {s: r6(v) for s, v in dry.items()},
        "wet_gas_vol_pct": {s: r6(v) for s, v in wet.items()},
        "gas_mol_per_kg": {s: r6(v) for s, v in gas.items()},
        "dry_gas_yield_Nm3_per_kg": r6(v_dry),
        "gas_lhv_MJ_per_Nm3": r6(lhv_gas / v_dry / 1e6),
        "gas_hhv_MJ_per_Nm3": r6(hhv_gas / v_dry / 1e6),
        "h2_co_ratio": r6(gas["H2"] / gas["CO"]) if gas["CO"] > 0 else None,
        "cold_gas_efficiency_lhv_pct": r6(100.0 * cge_lhv),
        "cold_gas_efficiency_hhv_pct": r6(100.0 * cge_hhv),
        "char_kg_per_kg": r6(st["n_char"] * thermo.ATOMIC_MASS["C"] / 1000.0),
        "carbon_activity": r6(a_c) if a_c is not None else None,
        "element_balance_error": r6(el_err),
        "energy_balance_error": r6(en_err),
        "warnings": warnings,
        "basis": "per kg dry fuel; Nm3 at 0 C and 101.325 kPa; cold gas efficiency = dry-gas heating value / "
                 "dry-fuel heating value",
    }


def sweep(inputs, parameter, values, species=None):
    """Run a one-parameter sweep. Failed points carry an 'error' string."""
    if parameter not in DEFAULT_INPUTS:
        raise InputError("unknown input '%s'" % parameter)
    rows = []
    for v in values:
        case = dict(inputs or {})
        case[parameter] = v
        if parameter == "equivalence_ratio":
            case["air_fuel_ratio"] = None
        try:
            rows.append({"value": v, "result": run(case, species)})
        except (InputError, EquilibriumError) as exc:
            rows.append({"value": v, "error": str(exc)})
    return rows
