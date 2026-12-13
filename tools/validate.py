"""Run the model on the published cases and print model against measurement. Reports; does not judge."""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import gasifier  # noqa: E402

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
SPECIES = ["H2", "CO", "CO2", "CH4", "N2"]


def composition(result, basis):
    d = dict(result["dry_gas_vol_pct"])
    if basis == "dry_n2_free":
        keep = {k: v for k, v in d.items() if k not in ("N2", "AR")}
        tot = sum(keep.values())
        d = {k: 100.0 * v / tot for k, v in keep.items()}
    return d


def main():
    doc = json.load(open(os.path.join(ROOT, "validation", "cases.json")))
    for c in doc["cases"]:
        runs = [("equilibrium", {"carbon_conversion": 1.0, "methane_bypass": 0.0, "heat_loss_pct": 0.0})]
        if c.get("corrections"):
            runs.append(("corrected", c["corrections"]))
        print("\n%s  [%s]" % (c["title"], c["id"]))
        for name, patch in runs:
            r = gasifier.run(dict(c["inputs"], **patch))
            comp = composition(r, c.get("compare_basis"))
            print("  %-12s T=%6.0f C  " % (name, r["T_exit_C"]) + "  ".join(
                "%s %5.1f (meas %s)" % (s, comp[s], "%.1f" % c["measured"][s] if c["measured"].get(s) is not None else "n/a")
                for s in SPECIES if s in comp))
            for w in r["warnings"]:
                print("    warning:", w)


if __name__ == "__main__":
    main()
