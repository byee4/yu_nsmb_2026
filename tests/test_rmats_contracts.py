"""rMATS helpers use count strings and tiny annotation tables."""
import pandas as pd
import pytest


@pytest.fixture
def rmats(analysis_module):
    return analysis_module('03_rmats/summarize.py')


@pytest.mark.parametrize('first,second,expected', [('1,3', '5,7', 4.0), ('0,0', '0,0', 0.0), ('3', '6,9', 6.0)])
def test_average_junction_counts_include_all_replicates(rmats, first, second, expected):
    row = pd.Series({'IJC_SAMPLE_1': first, 'IJC_SAMPLE_2': second})
    assert rmats.get_avg_inclusion_count(row) == expected


def test_representative_event_has_highest_average_count(rmats):
    frame = pd.DataFrame({'avgIJC': [2.0, 9.0, 5.0]})
    assert rmats.determine_event_to_keep(frame, '0,2,1') == 1
    assert rmats.determine_event_to_keep(frame, '0,2') == 2


@pytest.mark.parametrize('event,strand,start,end', [('SE', '+', 100, 200), ('MXE', '-', 100, 200), ('RI', '+', 100, 200), ('A3SS', '+', 300, 400), ('A3SS', '-', 500, 600), ('A5SS', '+', 500, 600), ('A5SS', '-', 300, 400)])
def test_junction_regions_follow_event_and_strand(rmats, event, strand, start, end):
    row = pd.Series({'chr': 'chr1', 'upstreamEE': '100', 'downstreamES': '200', 'flankingEE': '300', 'shortES': '400', 'shortEE': '500', 'flankingES': '600', 'strand': strand})
    interval = rmats.get_jx_region_as_interval(row, 'event-name', event)
    assert (interval.chrom, interval.start, interval.end, interval.name, interval.strand) == ('chr1', start, end, 'event-name', strand)


def test_significance_thresholds_count_directions_and_preserve_input(rmats, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    frame = pd.DataFrame({'ID': [3, 1, 2, 4], 'FDR': [0.01, 0.02, 0.05, 0.001], 'IncLevelDifference': [0.1, -0.2, 0.9, 0.09]})
    original = frame.copy(deep=True)
    result, counts = rmats.get_significant_events(frame, 0.05, 0.1, 'SE', subset=False)
    assert result.ID.tolist() == [1, 3]
    assert counts == {'up': 1, 'down': 1, 'total': 2}
    pd.testing.assert_frame_equal(frame, original)
    saved = pd.read_csv(tmp_path / 'significant_SE.tsv', sep='\t')
    assert saved.ID.tolist() == [1, 3]


def test_summary_csv_and_display_match_counts(rmats, tmp_path):
    results = {'SE': {'df': pd.DataFrame({'ID': [1, 2, 3]}), 'counts': {'up': 1, 'down': 1, 'total': 2}}, 'RI': {'df': None, 'counts': {'up': 0, 'down': 0, 'total': 0}}}
    text = rmats.generate_summary_table(results, str(tmp_path))
    summary = pd.read_csv(tmp_path / 'rmats_summary.csv').set_index('Event_Type')
    assert summary.loc['SE'].to_dict() == {'Total_Events': 3, 'Significant_Events': 2, 'Upregulated': 1, 'Downregulated': 1}
    assert summary.loc['RI', 'Total_Events'] == 0
    assert 'rMATS Summary Results' in text and 'SE' in text and 'RI' in text


@pytest.mark.xfail(strict=True, reason='Known zero-count selector defect: https://github.com/byee4/yu_nsmb_2026/issues/1')
def test_zero_count_selection_returns_a_valid_candidate(rmats):
    frame = pd.DataFrame({'avgIJC': [0.0, 0.0]}, index=[7, 8])
    assert rmats.determine_event_to_keep(frame, '7,8') in {7, 8}


def test_summary_plots_report_event_counts_and_significance(rmats, tmp_path, monkeypatch):
    frame = pd.DataFrame({'FDR': [0.01, 0.1], 'IncLevelDifference': [0.2, -0.3]})
    results = {'SE': {'df': frame, 'counts': {'up': 1, 'down': 0, 'total': 1}}, 'RI': {'df': None, 'counts': {'up': 0, 'down': 0, 'total': 0}}}
    calls = []
    bar = rmats.plt.bar
    def record_bar(x, heights, *args, **kwargs):
        calls.append(list(heights))
        return bar(x, heights, *args, **kwargs)
    monkeypatch.setattr(rmats.plt, 'bar', record_bar)
    rmats.create_summary_plots(results, str(tmp_path), 0.05, 0.1)
    assert calls == [[1, 0], [0, 0]]
    assert frame['significant'].tolist() == [True, False]
    assert (tmp_path / 'significant_events_barplot.png').stat().st_size > 100
    assert (tmp_path / 'volcano_plot_SE.png').stat().st_size > 100
    assert not (tmp_path / 'volcano_plot_RI.png').exists()


@pytest.mark.parametrize('frame', [None, pd.DataFrame()])
def test_empty_event_input_has_zero_counts(rmats, frame):
    assert rmats.get_significant_events(frame, 0.05, 0.1, 'SE') == (None, {'up': 0, 'down': 0, 'total': 0})


def test_rmats_reader_preserves_tabular_fields(rmats, tmp_path):
    path = tmp_path / 'SE.MATS.JC.txt'
    path.write_text('ID\tFDR\tIncLevelDifference\n1\t0.01\t0.2\n')
    frame = rmats.load_rmats_file(str(path))
    assert frame.to_dict('records') == [{'ID': 1, 'FDR': 0.01, 'IncLevelDifference': 0.2}]
    assert rmats.load_rmats_file(str(tmp_path / 'absent.txt')) is None


def test_cli_accepts_empty_input_directory_and_writes_summary(rmats, tmp_path, monkeypatch, capsys):
    import sys
    source, output = tmp_path / 'input', tmp_path / 'output'
    source.mkdir()
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, 'argv', ['summarize', '--input_dir', str(source), '--output_dir', str(output), '--fdr', '0.03', '--dPSI', '0.2'])
    rmats.main()
    assert (output / 'rmats_summary.csv').exists()
    assert (output / 'significant_events_barplot.png').stat().st_size > 100
    text = capsys.readouterr().out
    assert text.count("doesn't exist") == 5
    assert 'rMATS Summary Results' in text
