"""List errata entries and the test that verifies each one (CI fails if a referenced test is missing)."""
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[1]
missing = 0
for e in yaml.safe_load((REPO / "errata" / "errata.yaml").read_text()):
    t = e.get("test", "")
    ok = "-"
    if t:
        f, name = t.split("::")
        ok = "ok" if f"def {name}(" in (REPO / f).read_text() else "MISSING"
        missing += ok == "MISSING"
    print(f"{e['id']:4} {e['source']:16} {e['location']:28} {ok:8} {e['correction']}")
sys.exit(1 if missing else 0)
