"""Self-contained chemical quality reports, without browser or file I/O."""
from unittest.mock import Mock

from src.reporting import evolution


def _render(report):
    output = Mock()
    evolution.write_report(report, output)
    return output.write_text.call_args.args[0]


def _report():
    return dict(run_id='sample', stop_reason='generation_limit', unique_molecules=3,
                total_dockings=3, cache_hits=0, config={'targets':['A']},
                generations=[dict(generation=i, molecules=group, results={},
                                  cache_hits=0, new_dockings=0)
                             for i,group in enumerate([['C','CC'], ['CCC']])])


def test_quality_groups_filters_and_escaping():
    report = _report()
    report['config'].update(exclude_pains=False, min_qed=0, max_sa_score=6, max_hbd=0)
    report['quality'] = dict(
        molecules={'C':dict(sa_score=1., pains_alerts=['<unsafe>', '<unsafe>']),
                   'CC':dict(sa_score=5., pains_alerts=[]),
                   'CCC':dict(sa_score=4., pains_alerts=[])},
        rejections={'<reason>':3})
    report['top_molecules'] = [dict(generation=0, origin='seed', smiles='CC',
                                     score={'fitness':5}, energies={'A':-5})]
    html = _render(report)
    assert 'G0 (n=2)' in html and 'Final G1 (n=1)' in html and 'Top (n=1)' in html
    assert '3.000 [2.000–4.000]</td><td>4.000</td><td>5.000' in html
    assert 'SA Score ≤ 6' in html and 'QED ≥ 0' in html and 'H-bond donors ≤ 0' in html
    assert 'Exclude PAINS alerts' not in html
    assert '&lt;unsafe&gt;</td><td>1' in html and '<unsafe>' not in html
    assert '&lt;reason&gt;</td><td>3' in html and '<reason>' not in html


def test_new_diversity_report_skips_legacy_computation(monkeypatch):
    monkeypatch.setattr(evolution, 'diversity', Mock(side_effect=AssertionError))
    report = _report()
    row = dict(size=2, diversity_sample_size=2, internal_diversity=1., cyclic_count=0,
               scaffold_count=0, scaffold_diversity=None, mean_seed_similarity=1., novelty=0.)
    report['diversity'] = dict(generations=[dict(row, generation=0)], archive=row, top=row)
    html = _render(report)
    assert 'Structural diversity by generation' in html and 'Bemis–Murcko' in html
    assert '512 lowest SHA-256' in html and 'up to 200 unique structures' not in html
    assert '<td>0</td><td>0</td><td>no data</td><td>1.000</td><td>0.000</td>' in html


def test_legacy_and_single_generation_without_top():
    report = _report()
    report['generations'] = report['generations'][:1]
    legacy = _render(report)
    assert 'up to 200 unique structures' in legacy and 'Chemical quality' not in legacy
    report['quality'] = dict(molecules={'C':{},'CC':{}}, rejections={})
    report['config']['exclude_pains'] = True
    html = _render(report)
    assert 'Exclude PAINS alerts' in html
    assert 'Final G0' not in html and 'Top (n=0)' in html
    assert 'No chemical quality rejections' in html
