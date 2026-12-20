"""Engine protocol, provenance, invalid options and cache isolation."""
from pathlib import Path
from types import SimpleNamespace
import sys
import subprocess

import pytest

from src.core.app_settings import vina_path
from src.core.calculation_cache import atomic_json
from src.core.preflight import check_run
from src.docking.vina import AutoDockVina
from src.evolution import EvolutionConfig, state


@pytest.mark.parametrize("engine,version,valid", [
    ("vina","AutoDock Vina v1.2.7",True),
    ("vina","AutoDock Vina 1.2.10",True),
    ("vina","AutoDock Vina 1.3.0",False),
    ("vina","AutoDock Vina 1.2.bad",False),
    ("quickvina2","QuickVina 2.1 (24 Dec, 2017)",True),
    ("quickvina2","AutoDock Vina 1.1.2 (May 11, 2011)",False),
    ("quickvina2","AutoDock Vina v1.2.7",False),
    ("quickvina2","QuickVina-W 1.0",False),
    ("vina","QuickVina 2.1",False),
    ("vina","",False),
])
def test_identification(tmp_path, monkeypatch, engine, version, valid):
    def run(command, **kwargs):
        assert command[-1] == "--version"
        return SimpleNamespace(stdout=version,stderr="")
    monkeypatch.setattr("src.docking.vina.subprocess.run",run)
    if valid:
        assert AutoDockVina(tmp_path,engine=engine,vina_executable=sys.executable).vina_version == version
    else:
        with pytest.raises(RuntimeError, match="version"):
            AutoDockVina(tmp_path,engine=engine,vina_executable=sys.executable)


def test_engine_stderr(project, monkeypatch):
    root, _, ligand = project
    def fail(command, **kwargs):
        raise subprocess.CalledProcessError(1, command, stderr="invalid input")
    monkeypatch.setattr("src.docking.vina.subprocess.run", fail)
    with pytest.raises(RuntimeError, match="invalid input"):
        AutoDockVina(root, vina_executable=sys.executable)
    monkeypatch.setattr(AutoDockVina, "_check_vina", lambda self: setattr(self, "vina_version", "stub"))
    docker = AutoDockVina(root, vina_executable=__file__)
    assert docker.run_single_docking(ligand, root/"data/proteins/A.pdbqt", docker.get_config("A")) is None
    assert "invalid input" in docker.stats["errors"][-1][-1]


def test_engine_protocol_and_cache(project,monkeypatch):
    root,_,ligand = project
    calls = []
    def fake_run(command, **kwargs):
        calls.append(command)
        pose = Path(command[command.index("--out")+1])
        pose.write_bytes(b"REMARK VINA RESULT: -5.750 0 0\n"+ligand.read_bytes())
        return SimpleNamespace(stdout="",stderr="")
    monkeypatch.setattr("src.docking.vina.subprocess",SimpleNamespace(run=fake_run))
    monkeypatch.setattr(AutoDockVina,"_check_vina",lambda self:setattr(self,"vina_version","stub"))
    config = EvolutionConfig.from_dict({"targets":["A"],"min_nitrogen":0})
    fingerprints = set()
    for engine in ("vina","quickvina2"):
        docker = AutoDockVina(root,engine=engine,vina_executable=__file__,cpu=1)
        fingerprints.add(state.fingerprint(config,docker))
        if engine=="quickvina2":
            readiness = check_run(root, config=config, docker=docker, rows=[("example","CCO")],dependencies=False)
            assert any("engine differs" in e for e in readiness.errors)
        args = ligand,root/"data/proteins/A.pdbqt",docker.get_config("A")
        first = docker.run_single_docking(*args)
        assert first["spec"]["engine"] == engine and first["affinity"] == -5.75
        assert not first["cache_hit"] and docker.run_single_docking(*args)["cache_hit"]
    assert len(calls)==len(fingerprints)==2
    assert "--scoring" in calls[0] and "--scoring" not in calls[1]
    for name in ("--seed","--cpu","--exhaustiveness","--out","--ligand","--receptor"):
        assert name in calls[1]


@pytest.mark.parametrize("option", ["scoring=vinardo","spacing=1","max_evals=100","verbosity=2","min_rmsd=1"])
def test_quickvina_rejects_incompatible_flags(project,monkeypatch,option):
    monkeypatch.setattr(AutoDockVina,"_check_vina",lambda self:None)
    docker = AutoDockVina(project[0],engine="quickvina2")
    box = docker.get_config("A")
    with box.open("a") as stream:
        stream.write("\n"+option+"\n")
    with pytest.raises(ValueError,match="QuickVina"):
        docker._effective_options(box,1)


def test_separate_paths_and_settings(tmp_path):
    atomic_json(tmp_path/"app_settings.json",{"vina_executable":"bin/vina","quickvina2_executable":"bin/qvina2.1"})
    assert Path(vina_path(tmp_path,"quickvina2")) == tmp_path/"bin/qvina2.1"
    assert Path(vina_path(tmp_path)) == tmp_path/"bin/vina"
    with pytest.raises(ValueError,match="docking_engine"):
        EvolutionConfig.from_dict({"targets":["A"],"docking_engine":"quickvina-w"})
