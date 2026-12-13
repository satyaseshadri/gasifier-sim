# gasifier-sim

Thermodynamic equilibrium model of a gasifier with stated corrections, in plain Python.

- Basis: 1 kg dry fuel. Inputs: dry ultimate analysis, moisture, heating value, oxidant (air to pure oxygen), steam, pressure.
- Gas-phase Gibbs minimisation (element-potential method of NASA CEA) at exit temperature and pressure.
- Corrections, all inputs and none fitted in code: carbon conversion, methane bypass, heat loss.
- Outputs: exit temperature, gas composition, gas yield, heating value, cold gas efficiency, carbon activity, element and energy balance closure.
- The model needs only the Python standard library. Cantera is used in the tests as an independent check.

## Run

```bash
pip install -r requirements.txt
python -m pytest -q                               # unit tests and Cantera cross-check
python -m gasifier cases/example_air_blown.json   # one case, JSON result
python tools/validate.py                          # model against published experiments
```

```python
import gasifier
r = gasifier.run({"C": 50.6, "H": 6.5, "O": 42.0, "N": 0.2, "ash": 0.7,
                  "moisture_wet_pct": 15.6, "equivalence_ratio": 0.326})
print(r["T_exit_C"], r["dry_gas_vol_pct"])
rows = gasifier.sweep({}, "equivalence_ratio", [0.2, 0.25, 0.3, 0.35, 0.4])
```

Input names, units and accepted ranges: `gasifier/model.py` (`DEFAULT_INPUTS`, `INPUT_DOC`, `RANGES`).

## Verification and validation

- `tests/test_vs_cantera.py`: equilibrium composition at fixed T and P, and adiabatic temperature, against Cantera on the same species set. Agreement is within 1e-4 relative on major species and 0.5 K.
- `validation/cases.json`: published experiments with source, the table the figures were read from, and every assumption made where a source is incomplete. `tools/validate.py` prints model against measurement. Nothing is tuned to the data. Pure equilibrium over-predicts hydrogen and under-predicts methane and nitrogen for the air-blown downdraft runs; this is reported as found.

## Limits

No tar, no kinetics, no zone structure. Sulphur is an inert solid. Ash has constant specific heat. Ideal gas. A carbon activity above 1 means a gas-only equilibrium overstates carbon conversion; the model warns.

## Browser page

`web/index.html` runs these same Python files in the browser with Pyodide. `python tools/build_web.py` copies the model files into `web/`.

## Sources

- Equilibrium method: Gordon and McBride, NASA Reference Publication 1311 (1994).
- Species thermodynamics: GRI-Mech 3.0 NASA polynomials and graphite, as distributed with Cantera (`gasifier/data/thermo_nasa7.json`).
- Fuel heating value correlation: Channiwala and Parikh, Fuel 81 (2002) 1051-1063.
- Validation data: see `validation/cases.json`.

## Licence

MIT. See `LICENSE`. The species data in `gasifier/data/thermo_nasa7.json` come from the Cantera data files (GRI-Mech 3.0 and graphite) and keep their original terms.
