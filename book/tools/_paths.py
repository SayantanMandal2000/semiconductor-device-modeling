"""Repository paths used by the book build tools (no absolute paths anywhere)."""
import glob
import os

TOOLS = os.path.dirname(os.path.abspath(__file__))
BOOK = os.path.dirname(TOOLS)
REPO = os.path.dirname(BOOK)
FIGURES = os.path.join(REPO, "figures")
NOTEBOOKS = os.path.join(REPO, "notebooks")


EXECUTED = os.path.join(REPO, "build", "executed")


def notebook(name: str, executed: bool = False) -> str:
    """Path of notebooks/*/NN_<name>.ipynb (or its executed copy in build/executed/ from `make notebooks`)."""
    root = EXECUTED if executed else NOTEBOOKS
    hits = glob.glob(os.path.join(root, "*", f"[0-9][0-9]_{name}.ipynb"))
    if len(hits) != 1:
        raise FileNotFoundError(f"notebook {name!r}: {hits}")
    return hits[0]
