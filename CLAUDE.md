# gasifier-sim: guide for an AI assistant working in this repository

Purpose: equilibrium gasifier model with stated corrections. Users are gasification researchers.

## Rules
1. Every number given to the user comes from running the code. Do not estimate results.
2. Do not tune the model or its corrections to validation data. Report a miss as a miss.
3. Every data row in `validation/cases.json` needs a source that was actually read, the table it came from, and the assumptions made. If a value cannot be verified, leave it out.
4. `gasifier/` must stay free of third-party imports (it also runs in a browser under Pyodide). Cantera belongs in `tests/` and `tools/` only.
5. After any change to `gasifier/`, run `python -m pytest -q` and `python tools/validate.py`.

## Layout
- `gasifier/thermo.py` species properties; `equilibrium.py` Gibbs minimisation; `model.py` gasifier balance, inputs, ranges.
- `tests/` unit tests and the Cantera cross-check. `validation/` published cases. `cases/` example inputs. `web/` browser page.

## Extending
- New species: add NASA coefficients to `gasifier/data/thermo_nasa7.json` (export from Cantera), add the name to `DEFAULT_SPECIES`, extend the Cantera test.
- Kinetics, zone models or tar: build them as a separate module on Cantera (`pip install cantera`), keep this equilibrium model as the reference limit.
