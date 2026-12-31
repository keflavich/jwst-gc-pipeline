"""The merged table must not depend on which worker finishes first (#1516).

``combine_singleframe_chunked`` fits its sky tiles in parallel and used to stack
them in completion order.  Two runs with the same code and inputs then gave the
same rows in a different order: 10678 o063 m2 F212N/nrcb against the production
table of 2026-12-27 differed only by a permutation of its four tile blocks.
"""
import inspect
import random
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table

from jwst_gc_pipeline.photometry import cataloging as CAT
from jwst_gc_pipeline.photometry import merge_catalogs as MC

RA0, DEC0 = 266.5, -28.8
COSD = np.cos(np.deg2rad(DEC0))
N_SIDE = 12


@pytest.fixture
def frames(tmp_path):
    """Three exposures of one 12x12 star grid (1.5" spacing), 1 mas jitter."""
    sci = tmp_path / 'order_sci.fits'
    fits.HDUList([fits.PrimaryHDU(),
                  fits.ImageHDU(data=np.zeros((4, 4)), name='SCI')]).writeto(sci)
    rng = np.random.default_rng(1516)
    x, y = (1.5 * g.ravel() for g in np.mgrid[0:N_SIDE, 0:N_SIDE])
    flux = rng.uniform(100, 1000, x.size)
    out = []
    for f in range(3):
        dx, dy = rng.normal(0, 1e-3, (2, x.size))
        t = Table()
        t['id'] = np.arange(1, x.size + 1)
        t['skycoord'] = SkyCoord((RA0 + (x + dx) / 3600 / COSD) * u.deg,
                                 (DEC0 + (y + dy) / 3600) * u.deg, frame='icrs')
        t['flux'] = flux.astype('float32')
        t['dflux'] = np.full(x.size, 10.0, dtype='float32')
        t['qf'] = np.full(x.size, 1.0, dtype='float32')
        t['fracflux'] = np.full(x.size, 0.9, dtype='float32')
        t.meta.update(exposure=f + 1, MODULE='nrca', filter='f405n', FILENAME=str(sci),
                      ra_offset=0.0 * u.arcsec, dec_offset=0.0 * u.arcsec)
        out.append(t)
    return out


def _assert_same_rows_in_same_order(a, b):
    assert len(a) == len(b)
    assert a.colnames == b.colnames
    np.testing.assert_array_equal(a['skycoord_avg'].ra.deg, b['skycoord_avg'].ra.deg)
    np.testing.assert_array_equal(a['skycoord_avg'].dec.deg, b['skycoord_avg'].dec.deg)
    np.testing.assert_array_equal(np.asarray(a['flux_avg']), np.asarray(b['flux_avg']))


def test_row_order_when_workers_finish_in_reverse(frames, monkeypatch):
    serial = MC.combine_singleframe_chunked(frames, n_chunks=4, workers=1)
    assert len(serial) == N_SIDE ** 2

    # Threads stand in for the processes, so that the test controls the order:
    # every tile waits for the next one, and the first tile finishes last.
    real = MC._combine_chunk_worker
    tiles = []
    monkeypatch.setattr(MC, '_combine_chunk_worker',
                        lambda job: tiles.append(job[1]) or real(job))
    MC.combine_singleframe_chunked(frames, n_chunks=4, workers=1)
    assert len(tiles) == 4
    done = {bounds: threading.Event() for bounds in tiles}
    finished = []

    def last_tile_first(job):
        i = tiles.index(job[1])
        if i + 1 < len(tiles):
            assert done[tiles[i + 1]].wait(60)
            time.sleep(0.2)   # let the caller see the tiles one by one
        result = real(job)
        finished.append(i)
        done[job[1]].set()
        return result

    monkeypatch.setattr(MC, '_combine_chunk_worker', last_tile_first)
    monkeypatch.setattr(MC, 'ProcessPoolExecutor', ThreadPoolExecutor)
    parallel = MC.combine_singleframe_chunked(frames, n_chunks=4, workers=4)
    assert finished == [3, 2, 1, 0]
    _assert_same_rows_in_same_order(parallel, serial)


def test_in_frame_order_restores_the_scan_order():
    scan = [f'jw0_{i:05d}_crf.fits' for i in (3, 1, 2, 5, 4, 0)]
    done = scan[:]
    random.Random(1516).shuffle(done)
    assert done != scan
    assert CAT.in_frame_order(done, scan) == scan
    # a shard or a cutout covers part of the scan
    assert CAT.in_frame_order([scan[4], scan[1]], scan) == [scan[1], scan[4]]
    assert CAT.in_frame_order([], scan) == []


def test_frames_are_ordered_before_they_are_cached():
    """The order has to be restored after the fits and before the first reader."""
    src = inspect.getsource(CAT.run_manual_pipeline)
    call = 'overlapping_now = in_frame_order(overlapping_now, all_frames)'
    assert src.count(call) == 1
    assert (src.index('for fut in as_completed(futures):')
            < src.index(call)
            < src.index('frame_cache[(module, filt)] = overlapping_now'))
