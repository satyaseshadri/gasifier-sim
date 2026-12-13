"""Gas-phase chemical equilibrium at fixed T and P by Gibbs energy minimisation.

Method: Lagrange-multiplier (element potential) Newton iteration in ln(n), with
the step damping of Gordon and McBride (NASA Reference Publication 1311, 1994,
the method used in the NASA CEA program). Ideal-gas mixture, species thermodynamics from gasifier.thermo.

Pure Python; the linear system is at most (elements + 1) square.
"""
import math

from . import thermo

DEFAULT_SPECIES = ["H2", "CO", "CO2", "CH4", "H2O", "N2", "O2", "AR",
                   "C2H4", "C2H6", "NH3", "H", "OH"]


class EquilibriumError(RuntimeError):
    pass


def _solve(A, b):
    """Gaussian elimination with partial pivoting. A is modified."""
    n = len(b)
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(A[r][c]))
        if abs(A[p][c]) < 1e-300:
            raise EquilibriumError("singular equilibrium matrix")
        if p != c:
            A[c], A[p] = A[p], A[c]
            b[c], b[p] = b[p], b[c]
        piv = A[c][c]
        for r in range(c + 1, n):
            f = A[r][c] / piv
            if f != 0.0:
                Ar, Ac = A[r], A[c]
                for k in range(c, n):
                    Ar[k] -= f * Ac[k]
                b[r] -= f * b[c]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        s = b[r] - sum(A[r][k] * x[k] for k in range(r + 1, n))
        x[r] = s / A[r][r]
    return x


def equilibrate_TP(elements, T, P, species=None, guess=None, tol=1e-9, max_iter=400):
    """Equilibrium composition of an ideal-gas mixture.

    elements : dict element -> mol (for example {"C": 30.1, "H": 80.2, ...})
    T, P     : K, Pa
    species  : list of species names (default DEFAULT_SPECIES)
    guess    : optional dict species -> mol from a neighbouring solution
    Returns dict species -> mol (same basis as `elements`).
    """
    species = list(species or DEFAULT_SPECIES)
    els = [e for e, v in elements.items() if v > 0.0]
    if not els:
        raise EquilibriumError("no elements supplied")
    table = thermo.load()
    # keep species built only from elements that are present
    names = [s for s in species if all(e in els for e in table[s]["composition"])]
    for e in els:
        if not any(e in table[s]["composition"] for s in names):
            raise EquilibriumError("no species carries element %s" % e)
    a = [[table[s]["composition"].get(e, 0.0) for e in els] for s in names]
    b_tot = sum(elements[e] for e in els)
    b = [elements[e] / b_tot for e in els]            # normalised element totals
    ns, ne = len(names), len(els)
    g0 = [thermo.g0_RT(s, T) + math.log(P / thermo.P_REF) for s in names]

    if guess:
        gsum = sum(max(guess.get(s, 0.0), 0.0) for s in names) or 1.0
        ln_n = [math.log(max(guess.get(s, 0.0) / gsum * 0.5, 1e-25)) for s in names]
    else:
        ln_n = [math.log(0.5 / ns)] * ns
    ln_ntot = math.log(sum(math.exp(v) for v in ln_n))

    for it in range(max_iter):
        n = [math.exp(v) for v in ln_n]
        ntot = math.exp(ln_ntot)
        mu = [g0[i] + ln_n[i] - ln_ntot for i in range(ns)]
        A = [[0.0] * (ne + 1) for _ in range(ne + 1)]
        rhs = [0.0] * (ne + 1)
        for k in range(ne):
            for j in range(k, ne):
                v = sum(a[i][k] * a[i][j] * n[i] for i in range(ns))
                A[k][j] = v
                A[j][k] = v
            bk = sum(a[i][k] * n[i] for i in range(ns))
            A[k][ne] = bk
            A[ne][k] = bk
            rhs[k] = b[k] - bk + sum(a[i][k] * n[i] * mu[i] for i in range(ns))
        nsum = sum(n)
        A[ne][ne] = nsum - ntot
        rhs[ne] = ntot - nsum + sum(n[i] * mu[i] for i in range(ns))
        x = _solve(A, rhs)
        pi, dln_ntot = x[:ne], x[ne]
        dln = [-mu[i] + sum(a[i][j] * pi[j] for j in range(ne)) + dln_ntot for i in range(ns)]

        # Gordon-McBride step control
        big = max(5.0 * abs(dln_ntot), max(abs(d) for d in dln))
        lam1 = 2.0 / big if big > 2.0 else 1.0
        lam2 = 1.0
        for i in range(ns):
            if (ln_n[i] - ln_ntot) <= -18.420681 and dln[i] >= 0.0:
                den = dln[i] - dln_ntot
                if den != 0.0:
                    lam2 = min(lam2, abs((-(ln_n[i] - ln_ntot) - 9.2103404) / den))
        lam = min(1.0, lam1, lam2)
        ln_n = [max(ln_n[i] + lam * dln[i], -230.0) for i in range(ns)]
        ln_ntot += lam * dln_ntot

        conv = max(n[i] * abs(dln[i]) for i in range(ns)) / nsum
        conv = max(conv, ntot * abs(dln_ntot) / nsum)
        if conv < tol and lam == 1.0:
            # element balance check on the final composition
            n = [math.exp(v) for v in ln_n]
            err = max(abs(sum(a[i][k] * n[i] for i in range(ns)) - b[k]) / b[k] for k in range(ne))
            if err < 1e-7:
                out = {s: 0.0 for s in species}
                for i, s in enumerate(names):
                    out[s] = n[i] * b_tot
                return out
    raise EquilibriumError("equilibrium did not converge at T=%.1f K" % T)
