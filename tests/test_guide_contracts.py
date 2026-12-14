"""Sequence and peak helpers operate on tiny synthetic references."""
import pytest


@pytest.fixture
def guide(analysis_module):
    return analysis_module('05_rbm15_guide_design/guide_designer.py')


@pytest.mark.parametrize('values,expected', [([], None), ([3], 0), ([1, 3, 1], 1), ([9, 0, 9], 1), ([-4, -2, -4], 1)])
def test_average_max_position_for_integral_centers(guide, values, expected):
    assert guide.find_average_max_position(values) == expected


@pytest.mark.parametrize('start,end,strand,expected', [(1, 4, '+', 'ACGT'), (2, 5, '+', 'CGTA'), (2, 5, '-', 'TACG'), (8, 8, '+', 'C')])
def test_reference_sequence_is_one_based_inclusive_and_strand_aware(guide, tmp_path, start, end, strand, expected):
    reference = tmp_path / 'reference.fa'
    reference.write_text('>chr1\nACGTATGC\n')
    assert guide.get_sequence(str(reference), 'chr1', start, end, strand) == expected


def test_circular_coordinates_convert_to_zero_based_bed(guide):
    interval = list(guide.coords_from_circ('chr1:11|20'))[0]
    assert (interval.chrom, interval.start, interval.end) == ('chr1', 10, 20)


def test_bigwig_density_reads_requested_coordinates_in_strand_order(guide, tmp_path):
    import pyBigWig
    positive, negative = tmp_path / 'positive.bw', tmp_path / 'negative.bw'
    for path, values in [(positive, [1.0, 2.0, 3.0, 4.0]), (negative, [-10.0, -20.0, -30.0, -40.0])]:
        with pyBigWig.open(str(path), 'w') as handle:
            handle.addHeader([('chr1', 4)])
            handle.addEntries(['chr1'] * 4, [0, 1, 2, 3], ends=[1, 2, 3, 4], values=values)
    density = guide.ReadDensity(str(positive), str(negative), name='synthetic')
    try:
        assert density.values('chr1', 1, 3, '+') == [2.0, 3.0]
        assert density.values('chr1', 1, 3, '-') == [-30.0, -20.0]
    finally:
        density.pos.close()
        density.neg.close()
