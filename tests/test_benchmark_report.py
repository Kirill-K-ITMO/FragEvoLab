"""Offline evolution reports for both legacy and benchmark runs."""
from src.evolution.benchmark import summarize
from src.reporting.evolution import _archive_curve, write_report


def _report(n):
    molecules = ['C' * i for i in range(1, n + 1)]
    results = {s: {'energies': {'A': -i},
                   'score': {'fitness': float(i), 'complete': True, 'feasible': True}}
               for i, s in enumerate(molecules, 1)}
    return {
        'run_id': 'example', 'stop_reason': 'generation_limit', 'unique_molecules': n,
        'total_dockings': n, 'cache_hits': 0, 'config': {'targets': ['A']},
        'generations': [{'generation': 0, 'results': results, 'molecules': molecules,
                         'cache_hits': 0, 'new_dockings': n}],
    }


def test_legacy_and_insufficient_evaluations(tmp_path):
    path = tmp_path / 'report.html'
    report = _report(2)
    write_report(report, path)
    html = path.read_text(encoding='utf-8')
    assert 'Search efficiency' not in html and 'Stage times' not in html
    report['benchmark'] = summarize(report)
    write_report(report, path)
    html = path.read_text(encoding='utf-8')
    assert 'unlimited' in html and 'Top 10 metrics require ten' in html
    assert 'Unique evaluations 2' in html


def test_benchmark_report_with_timings_and_rejections(tmp_path):
    path = tmp_path / 'report.html'
    report = _report(11)
    report['config'].update(selection_mode='random', max_evaluations=15)
    report['generations'][0]['timings'] = {
        'generation_s': 0.1, 'preparation_s': 0.2, 'docking_s': 2.5, 'evaluation_s': 2.9,
    }
    report['attempts'] = [
        {'generation': 0, 'input': '<script>seed</script>', 'status': 'invalid_smiles'},
        {'generation': 1, 'origin': 'mutation', 'parent': 'CCC', 'status': 'no_product',
         'events': [{'operator': 'add_atom', 'status': 'no_product', 'reason': '<failure>'}]},
    ]
    report['benchmark'] = summarize(report)
    write_report(report, path)
    html = path.read_text(encoding='utf-8')
    assert '<b>random</b>' in html and '<b>15</b>' in html
    assert '10 through 11 inclusive' in html
    assert '<td>6.500</td><td>6.000</td>' in html
    assert 'Stage times' in html and '<td>2.500</td><td>2.900</td>' in html
    assert 'Operator outcomes' in html and 'no_product (1)' in html
    assert 'Seed input outcomes' in html and 'Generation attempt outcomes' in html
    assert '&lt;failure&gt; (1)' in html and '<failure>' not in html
    assert '&lt;script&gt;seed' in html and '<script>seed' not in html


def test_plateau_compression_keeps_exact_transition_and_endpoints():
    curve = [{'evaluation': i, 'best_fitness': 1 if i < 10_000 else 2}
             for i in range(1, 20_001)]
    assert _archive_curve(curve, 'best_fitness') == [
        (1, 1), (9999, 1), (10_000, 2), (20_000, 2)]
