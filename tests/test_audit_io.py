import json
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from src.core.project import ProjectUtils, new_export
from src.docking.vina import AutoDockVina
from src.evolution.config import EvolutionConfig
from src.evolution.reweight import reweight
from src.ui.docking_menu import docking_menu


def test_exports_preserve_existing_files(tmp_path):
    checkpoint = tmp_path / "checkpoint.json"
    checkpoint.write_text('{"archive":{}}')
    config = EvolutionConfig.from_dict({"targets": ["A"]})
    for path in (tmp_path / "other.json", tmp_path / "results.zip", tmp_path / "ligands.csv"):
        path.write_bytes(b"keep")
        for export in (ProjectUtils(tmp_path).export_results_to_zip,
                       lambda p: reweight(checkpoint, config, p)):
            with pytest.raises((ValueError, FileExistsError)):
                export(path)
            assert path.read_bytes() == b"keep"


def test_export_race(tmp_path):
    target = tmp_path / "scores.json"
    with pytest.raises(FileExistsError):
        with new_export(target, ".json") as staged:
            staged.write_bytes(b"later")
            target.write_bytes(b"first")
    assert target.read_bytes() == b"first"


@pytest.mark.parametrize("timeout", [0, -1, float("inf"), float("nan"), True])
def test_invalid_timeout(tmp_path, timeout):
    with pytest.raises(ValueError, match="timeout"):
        AutoDockVina(tmp_path, timeout=timeout)


@pytest.fixture
def docker(tmp_path, monkeypatch):
    monkeypatch.setattr(AutoDockVina, "_check_vina", lambda self: None)
    instance = AutoDockVina(tmp_path, vina_executable="unused")
    instance.proteins_dir.mkdir(parents=True)
    (instance.proteins_dir / "A.pdbqt").touch()
    instance.configs_dir.mkdir()
    (instance.configs_dir / "A.txt").write_text(
        "center_x=0\ncenter_y=0\ncenter_z=0\nsize_x=10\nsize_y=10\nsize_z=10\n")
    return instance


@pytest.mark.parametrize("option", ["spacing=0", "num_modes=0", "max_evals=-1",
                                    "min_rmsd=-1", "energy_range=-1",
                                    "verbosity=3", "num_modes=2147483648"])
def test_invalid_options(docker, option):
    conf = docker.get_config("A")
    conf.write_text(conf.read_text() + option)
    with pytest.raises(ValueError, match=option.split("=")[0]):
        docker._effective_options(conf, 1)


def test_ordinary_export_survives_evolution_and_failure(docker, tmp_path, monkeypatch):
    monkeypatch.setattr("src.core.preflight.check_run", lambda *a, **k: SimpleNamespace(ready=True))
    monkeypatch.setattr("src.core.preflight.display", lambda *a: None)
    docker.run_single_docking = Mock(return_value={"affinity": -5})
    app = Mock(project_root=tmp_path, docker=docker)
    app.converter.prepare_cached.return_value = {"path": tmp_path / "ligand.pdbqt"}
    terminal = Mock()
    terminal.input.side_effect = ["all", "write smiles", "CCO", "", "1", "1", "no", "yes", "no"]
    docking_menu(app, terminal)
    latest = docker.cache_dir / "docking_results.json"
    ordinary = latest.read_bytes()
    assert json.loads(ordinary)["manual_1"]["A"]["smiles"] == "CCO"
    assert (docker.last_batch_dir / "results.json").read_bytes() == ordinary
    assert len(list((tmp_path / "output/runs").iterdir())) == 1
    docker.run_docking(ligand_paths={"gen": tmp_path / "ligand.pdbqt"}, publish_latest=False)
    assert latest.read_bytes() == ordinary
    assert "gen" in json.loads((docker.last_batch_dir / "results.json").read_bytes())
    docker.run_single_docking.return_value = None
    terminal.input.side_effect = ["all", "write smiles", "CCO", "", "1", "1", "no", "yes"]
    docking_menu(app, terminal)
    assert latest.read_bytes() == ordinary
    assert json.loads((docker.last_batch_dir / "results.json").read_bytes()) == {}
    app.database.finish_experiment.assert_called_once()
    app.database.add_experiment.assert_called_once()
