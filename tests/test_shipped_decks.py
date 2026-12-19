"""Example decks shipped inside the package: found from any folder, listed and copied by
``pmmd decks``, and present in the built wheel (so pip install works without the repository)."""
import pathlib
import subprocess
import sys
import zipfile

import pytest

from pmmd import batch, cli, doping_lib

ROOT = pathlib.Path(__file__).resolve().parents[1]
NAMES = {"doping_types.yaml", "doping_variants.yaml", "grid_check.yaml",
         "profiles/sims_boron_punch_stop.csv"}


def test_package_ships_every_example_deck():
    got = {f.relative_to(doping_lib.PACKAGE_DECKS).as_posix() for f in doping_lib.shipped_decks()}
    assert NAMES <= got


def test_library_found_outside_the_repository(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("PMMD_DOPING_LIB", raising=False)
    assert doping_lib.find() == doping_lib.PACKAGE_DECKS / "doping_types.yaml"
    lib = doping_lib.load()
    assert "baseline" in lib and "sims_punch_stop" in lib
    # the file: profile of the shipped library resolves next to the library, from any folder
    spec = lib["sims_punch_stop"]["dope"][0]
    assert pathlib.Path(spec.split(":")[2]).is_file()


def test_local_decks_folder_wins(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("PMMD_DOPING_LIB", raising=False)
    (tmp_path / "decks").mkdir()
    own = tmp_path / "decks" / "doping_types.yaml"
    own.write_text("doping_types:\n  mine:\n    description: my type\n    options: {Na: 1e17}\n")
    assert doping_lib.find().resolve() == own.resolve()
    assert list(doping_lib.load()) == ["mine"]


@pytest.mark.parametrize("name", ["decks/doping_variants.yaml", "doping_variants.yaml"])
def test_batch_deck_found_outside_the_repository(tmp_path, monkeypatch, name):
    monkeypatch.chdir(tmp_path)
    assert batch.check(batch.load(name))


def test_missing_deck_is_a_clear_error(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match="pmmd decks"):
        batch.load("decks/nope.yaml")


def test_decks_lists_and_copies(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    assert cli.main(["decks"]) == 0
    out = capsys.readouterr().out
    assert "doping_types.yaml" in out and "profiles/sims_boron_punch_stop.csv" in out
    assert cli.main(["decks", "--copy", "decks"]) == 0
    for n in NAMES:
        assert (tmp_path / "decks" / n).is_file()
    assert doping_lib.find().resolve() == (tmp_path / "decks" / "doping_types.yaml").resolve()
    assert cli.main(["decks", "--copy", "decks"]) == 2          # no silent overwrite
    assert "--force" in capsys.readouterr().err
    assert cli.main(["decks", "--copy", "decks", "--force"]) == 0


@pytest.mark.slow
def test_wheel_contains_decks_and_yaml_dependency(tmp_path):
    """Build the wheel as the release workflow does and look inside it."""
    r = subprocess.run([sys.executable, "-m", "pip", "wheel", "--no-deps", "--no-build-isolation",
                        "-w", str(tmp_path), str(ROOT)], capture_output=True, text=True)
    if r.returncode:
        pytest.skip("cannot build a wheel here: " + r.stderr.strip().splitlines()[-1])
    whl = next(tmp_path.glob("pmmd-*.whl"))
    with zipfile.ZipFile(whl) as z:
        names = set(z.namelist())
        meta = z.read(next(n for n in names if n.endswith("METADATA"))).decode()
        entry = z.read(next(n for n in names if n.endswith("entry_points.txt"))).decode()
    for n in NAMES:
        assert f"pmmd/decks/{n}" in names
    assert "pmmd/plotting/ieee.mplstyle" in names
    assert "Requires-Dist: pyyaml" in meta
    assert "pmmd = pmmd.cli:main" in entry and "pmmd-sim = pmmd.cli:legacy_main" in entry
    assert not any(n.startswith(("tests/", "tb/", "notebooks/")) for n in names)
