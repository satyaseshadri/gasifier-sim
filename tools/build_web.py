"""Copy the model files and data into web/ so the page serves the repository files unchanged."""
import datetime
import json
import os
import shutil
import subprocess
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
WEB = os.path.join(ROOT, "web")
FILES = ["gasifier/__init__.py", "gasifier/thermo.py", "gasifier/equilibrium.py", "gasifier/model.py", "gasifier/data/thermo_nasa7.json"]


def main(repo_url=None):
    for f in FILES:
        dst = os.path.join(WEB, "py", f)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.copyfile(os.path.join(ROOT, f), dst)
    os.makedirs(os.path.join(WEB, "data"), exist_ok=True)
    shutil.copyfile(os.path.join(ROOT, "validation", "cases.json"), os.path.join(WEB, "data", "validation.json"))
    try:
        commit = subprocess.check_output(["git", "-C", ROOT, "rev-parse", "--short", "HEAD"], stderr=subprocess.DEVNULL).decode().strip()
    except Exception:
        commit = None
    json.dump({"commit": commit, "built": datetime.date.today().isoformat(), "repo_url": repo_url},
              open(os.path.join(WEB, "data", "version.json"), "w"))
    print("web/ built; commit", commit)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
