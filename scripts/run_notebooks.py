"""Execute every notebook into build/executed/ (the committed notebooks stay output-free).

Usage: python scripts/run_notebooks.py [pattern]     e.g.  python scripts/run_notebooks.py 4_scaling
Exit code 1 if any notebook raises.
"""
import sys
import time
from pathlib import Path

import nbformat
from nbclient import NotebookClient

REPO = Path(__file__).resolve().parents[1]
pattern = sys.argv[1] if len(sys.argv) > 1 else ""
failed = []
for nb_path in sorted((REPO / "notebooks").glob("*/*.ipynb")):
    if pattern not in str(nb_path):
        continue
    out = REPO / "build" / "executed" / nb_path.relative_to(REPO / "notebooks")
    out.parent.mkdir(parents=True, exist_ok=True)
    nb = nbformat.read(nb_path, as_version=4)
    t0 = time.time()
    try:
        NotebookClient(nb, timeout=1800, kernel_name="python3",
                       resources={"metadata": {"path": str(nb_path.parent)}}).execute()
        status = "ok"
    except Exception as exc:  # noqa: BLE001
        failed.append(nb_path.name)
        status = f"FAILED ({type(exc).__name__})"
    nbformat.write(nb, out)
    print(f"{nb_path.relative_to(REPO)}  {status}  {time.time() - t0:.0f}s", flush=True)
sys.exit(1 if failed else 0)
