"""Command line: python -m gasifier case.json  (or no argument for the default case)."""
import json
import sys

from . import run

if __name__ == "__main__":
    inputs = json.load(open(sys.argv[1])) if len(sys.argv) > 1 else {}
    inputs = {k: v for k, v in inputs.items() if not k.startswith("_")}
    json.dump(run(inputs), sys.stdout, indent=2)
    print()
