import csv
import json

from src.evolution.config import EvolutionConfig
from src.evolution.reweight import reweight
from src.reporting.docking import ReportGenerator


def test_rescore_keeps_original_engine(tmp_path):
    source = tmp_path / "checkpoint.json"
    engine = {"name": "quickvina2", "version": "QuickVina 2.1", "sha256": "abc"}
    source.write_text(json.dumps({"archive": {}, "engine": engine}))
    config = EvolutionConfig.from_dict({"targets": ["A"]})
    report = reweight(source, config, tmp_path / "report.json")
    assert report["engine"] == engine
    assert report["config"]["docking_engine"] == "quickvina2"
    assert config.docking_engine == "vina"
    source.write_text('{"archive": {}}')
    legacy = reweight(source, config, tmp_path / "legacy.json")
    assert legacy["config"]["docking_engine"] is None


def test_engine_per_result_and_database_history(tmp_path):
    reporter = ReportGenerator(tmp_path)
    specs = [{"engine": "vina", "engine_version": "AutoDock Vina v1.2.7"},
             {"engine": "quickvina2", "engine_version": "QuickVina 2.1"}, {}]
    results = {"ligand": {key: {"spec": spec, "affinity": -5}
                          for key, spec in zip("ABC", specs)}}
    html, table = reporter.generate_reports(results, {})
    with table.open(encoding="utf-8", newline="") as stream:
        row = next(csv.DictReader(stream))
    assert row["A_engine"] == "vina"
    assert row["B_engine"] == "quickvina2"
    assert row["B_engine_version"] == "QuickVina 2.1"
    assert row["C_engine"] == "Unknown"
    history = reporter.generate_db_report({"results": [
        {"ligand_name": "ligand", "protein_name": "A", "delta_g": -5,
         "ki": None, "pki": None, "extra_json": json.dumps({"spec": spec})}
        for spec in specs]})
    for path in (html, history):
        content = path.read_text(encoding="utf-8")
        assert "AutoDock Vina v1.2.7" in content
        assert "QuickVina 2.1" in content
        assert "Engine Unknown" in content
