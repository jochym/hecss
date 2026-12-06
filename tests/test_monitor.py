"""Tests for plotting and smoothing helpers in hecss.monitor."""

import numpy as np
import pytest

from hecss import monitor
from hecss.monitor import build_bnd_lst, ewma, moving_average


def test_acceptance_history_counts_index_changes(monkeypatch):
    captured = {}
    monkeypatch.setattr(monitor, "plot", lambda y: captured.setdefault("y", y))
    smpl = [(0, 0, None, None, None), (1, 1, None, None, None),
            (2, 1, None, None, None), (3, 2, None, None, None)]
    monitor.plot_acceptance_history(smpl)
    assert np.allclose(captured["y"], [100.0, 50.0, 200.0 / 3.0])


def test_moving_average():
    values = np.arange(10.0)
    result = moving_average(values, 3)
    assert result.shape == (8,)
    assert np.allclose(result[:2], [1.0, 2.0])


def test_ewma_matches_recursive_filter():
    values = np.array([1.0, 2.0, 3.0, 0.5])
    alpha = 2 / (3 + 1)
    expected = np.empty(len(values))
    y = values[0]
    for i, x in enumerate(values):
        if i:
            y = alpha * x + (1 - alpha) * y
        expected[i] = y
    assert np.allclose(ewma(values, 3), expected)


def test_ewma_long_run_tracks_a_step_change():
    values = np.concatenate([np.zeros(100), np.ones(100)])
    result = ewma(values, 10)
    assert result[0] == 0.0
    assert result[-1] > 0.9
    assert np.all(np.diff(result) >= -1e-12)


def test_build_bnd_lst_stops_on_failed_fit(monkeypatch, tmp_path):
    monkeypatch.setattr(monitor, 'get_dfset_len', lambda fn: 1)
    monkeypatch.setattr(
        monitor, 'run_alamode', lambda **kwargs: (False, None, None, None, None)
    )
    loaded = []
    monkeypatch.setattr(monitor, 'loadtxt', lambda *a, **k: loaded.append(a))

    with pytest.raises(RuntimeError, match='ALAMODE failed'):
        build_bnd_lst(directory=str(tmp_path))

    assert not loaded
