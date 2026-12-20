"""Engine comparisons without invoking any external executable."""
import json
import subprocess
import sys
from hashlib import sha256

import pytest

from scripts import compare_engines as cli


def test_direct_script_help(tmp_path):
    help_text = subprocess.check_output(
        [sys.executable, cli.__file__, '--help'], cwd=tmp_path, text=True)
    assert '--quickvina2' in help_text


def test_tied_ranks_and_paired_top_k():
    result = cli.agreement({'b': -8, 'a': -8, 'c': -6, 'extra': -10},
                           {'a': -9, 'b': -8, 'c': -7}, 1)
    assert result['spearman'] == pytest.approx(3 ** 0.5 / 2)
    assert result['common_successes'] == 3
    assert result['intersection'] == ['a']
    assert result['overlap_fraction'] == 1


def test_undefined_correlation_and_short_lists():
    empty = cli.agreement({'a': -2}, {'b': -4}, 10)
    assert empty['spearman'] is None and empty['overlap_fraction'] is None
    constant = cli.agreement({'a': -2, 'b': -2}, {'a': -4, 'b': -3}, 10)
    assert constant['spearman'] is None
    assert constant['effective_k'] == constant['overlap_count'] == 2
    assert constant['overlap_fraction'] == 1


def test_cli_requires_explicit_engines():
    with pytest.raises(SystemExit) as exc:
        cli.main(['--ligands-dir', '.', '--box', 'box.txt', '--receptor', 'r.pdbqt'])
    assert exc.value.code == 2


def test_cli_preserves_existing_report(tmp_path, capsys):
    report = tmp_path / 'report.json'
    report.write_text('existing')
    with pytest.raises(SystemExit) as exc:
        cli.main(['--vina', 'v', '--quickvina2', 'q', '--ligands-dir', str(tmp_path),
                  '--box', 'box.txt', '--receptor', 'r.pdbqt', '--output', str(report)])
    assert exc.value.code == 2
    assert 'Refusing to overwrite' in capsys.readouterr().err
    assert report.read_text() == 'existing'


@pytest.mark.parametrize('failed', [False, True])
def test_cli_forces_paired_runs_and_reports_failures(tmp_path, monkeypatch, failed):
    calls = []

    def fake_check(self):
        self.vina_version = 'stub'
        self.engine_sha = sha256(self.engine.encode()).hexdigest()

    def fake_run(self, ligand, receptor, box, *, exhaustiveness, force):
        calls.append((self.engine, self.vina_executable, ligand.name, self.cpu, self.seed,
                      self.timeout, exhaustiveness, force, receptor.read_bytes(), box.read_bytes()))
        if failed and self.engine == 'quickvina2' and ligand.name == 'b.pdbqt':
            self.stats['errors'].append(('b', 'r', 'timeout'))
            return None
        score = -8 if ligand.name == 'a.pdbqt' else -6
        return {'affinity': score if self.engine == 'vina' else -score}

    monkeypatch.setattr(cli.AutoDockVina, '_check_vina', fake_check)
    monkeypatch.setattr('src.core.cpu_budget.available_cpus', lambda: 12)
    monkeypatch.setattr(cli.AutoDockVina, 'run_single_docking', fake_run)
    monkeypatch.setattr(cli, 'perf_counter', iter([0, 1, 1, 3, 3, 6, 6, 10]).__next__)
    receptor = tmp_path / 'r.pdbqt'
    receptor.write_bytes(b'receptor')
    box = tmp_path / 'box.txt'
    box.write_text('center_x=0\ncenter_y=0\ncenter_z=0\nsize_x=1\nsize_y=1\nsize_z=1\n')
    for name in ('b.pdbqt', 'a.pdbqt', 'ignored.txt'):
        (tmp_path / name).write_bytes(b'input')
    report = tmp_path / 'checks' / 'comparison.json'
    code = cli.main(['--vina', 'v', '--quickvina2', 'q', '--ligands-dir', str(tmp_path),
                     '--box', str(box), '--receptor', str(receptor), '--output', str(report),
                     '--cpu', '8', '--seed', '137', '--timeout', '15', '--exhaustiveness', '4', '--top-k', '1'])
    assert code == int(failed)
    assert calls == [(engine, exe, name, 8, 137, 15, 4, True, b'receptor', box.read_bytes())
                     for name in ('a.pdbqt', 'b.pdbqt')
                     for engine, exe in [('vina', 'v'), ('quickvina2', 'q')]]
    data = json.loads(report.read_text())
    assert data['receptor_sha256'] == sha256(b'receptor').hexdigest()
    assert data['box_sha256'] == sha256(box.read_bytes()).hexdigest()
    assert data['results'][0]['ligand_sha256'] == sha256(b'input').hexdigest()
    assert data['engines']['vina']['executable_sha256'] == sha256(b'vina').hexdigest()
    assert data['engines']['vina']['median_seconds'] == 2
    assert data['engines']['quickvina2']['median_seconds'] == (2 if failed else 3)
    assert data['results'][1]['quickvina2']['seconds'] == 4
    assert data['results'][1]['quickvina2']['error'] == ('timeout' if failed else None)
    assert data['agreement']['common_successes'] == (1 if failed else 2)
    assert data['agreement']['spearman'] == (None if failed else pytest.approx(-1))
    assert data['agreement']['intersection'] == (['a.pdbqt'] if failed else [])
    assert not (tmp_path / 'output').exists()
