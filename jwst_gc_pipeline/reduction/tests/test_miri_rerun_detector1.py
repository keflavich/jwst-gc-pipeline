"""A MIRI reduction can rerun Detector1 after an earlier run rewrote the
association with ``_align.fits`` members."""
from pathlib import Path

import pytest

pytest.importorskip('jwst')

STEM = 'jw03571005001_02101_00001_mirimage'


@pytest.mark.parametrize('suffix', ['cal', 'align'])
def test_member_resolves_to_its_cal_file(suffix):
    from jwst_gc_pipeline.reduction.PipelineMIRI import cal_member_name
    assert cal_member_name(f'{STEM}_{suffix}.fits') == f'{STEM}_cal.fits'


def test_other_products_are_refused():
    from jwst_gc_pipeline.reduction.PipelineMIRI import cal_member_name
    with pytest.raises(ValueError, match='neither _cal nor _align'):
        cal_member_name(f'{STEM}_rate.fits')


def test_detector1_loop_uses_the_resolved_name():
    src = (Path(__file__).parents[1] / 'PipelineMIRI.py').read_text()
    loop = src[src.index('for member in members:'):src.index('Detector1Pipeline.call(')]
    assert "cal_name = cal_member_name(member['expname'])" in loop
