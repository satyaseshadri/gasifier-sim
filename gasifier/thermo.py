"""Ideal-gas species thermodynamics from NASA 7-coefficient polynomials.

Pure Python, no third-party imports, so the same file runs under CPython and
under Pyodide in a browser. Data: gasifier/data/thermo_nasa7.json (copied from
the Cantera data files gri30.yaml and graphite.yaml; see the file header).
"""
import json
import math
import os

R = 8.31446261815324          # J/(mol K)
P_REF = 101325.0              # Pa, standard-state pressure of the polynomials
T_REF = 298.15                # K
H_VAP_H2O_298 = 44004.0       # J/mol, hf(H2O,g) - hf(H2O,l) at 298.15 K (CODATA: -241.826 and -285.830 kJ/mol)

ATOMIC_MASS = {"C": 12.011, "H": 1.008, "O": 15.999, "N": 14.007, "S": 32.06, "Ar": 39.948}

_DATA_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "thermo_nasa7.json")
_SPECIES = None


def load(path=None):
    """Load the species table (cached)."""
    global _SPECIES
    if _SPECIES is None or path is not None:
        with open(path or _DATA_PATH) as fh:
            _SPECIES = json.load(fh)["species"]
    return _SPECIES


def species(name):
    return load()[name]


def _coeffs(sp, T):
    return sp["high"] if T >= sp["T_mid"] else sp["low"]


def cp_R(name, T):
    a = _coeffs(species(name), T)
    return a[0] + T * (a[1] + T * (a[2] + T * (a[3] + T * a[4])))


def h_RT(name, T):
    a = _coeffs(species(name), T)
    return (a[0] + T * (a[1] / 2 + T * (a[2] / 3 + T * (a[3] / 4 + T * a[4] / 5))) + a[5] / T)


def s_R(name, T):
    a = _coeffs(species(name), T)
    return (a[0] * math.log(T) + T * (a[1] + T * (a[2] / 2 + T * (a[3] / 3 + T * a[4] / 4))) + a[6])


def h(name, T):
    """Molar enthalpy including formation enthalpy, J/mol."""
    return h_RT(name, T) * R * T


def g0_RT(name, T):
    """Standard-state Gibbs energy over RT at P_REF."""
    return h_RT(name, T) - s_R(name, T)


def molar_mass(name):
    """kg/mol"""
    return sum(ATOMIC_MASS[el] * n for el, n in species(name)["composition"].items()) / 1000.0


def lhv(name):
    """Lower heating value at 298.15 K, J/mol (products CO2, H2O vapour, N2)."""
    comp = species(name)["composition"]
    c, hh = comp.get("C", 0.0), comp.get("H", 0.0)
    return h(name, T_REF) - c * h("CO2", T_REF) - 0.5 * hh * h("H2O", T_REF)


def hhv(name):
    """Higher heating value at 298.15 K, J/mol (water condensed)."""
    return lhv(name) + 0.5 * species(name)["composition"].get("H", 0.0) * H_VAP_H2O_298
