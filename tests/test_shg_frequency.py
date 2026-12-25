"""Exercise the SHG wrapper with a solver that returns its sampled frequencies."""
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pytest

from pyatb.berry import shg


@pytest.fixture
def model(tmp_path, monkeypatch):
    monkeypatch.setattr(shg, "timer", Mock())
    monkeypatch.setattr(shg, "OUTPUT_PATH", str(tmp_path))
    monkeypatch.setattr(shg, "RUNNING_LOG", tmp_path / "running.log")
    return SimpleNamespace(nspin=4, max_kpoint_num=10, tb_solver=SimpleNamespace(),
                           direct_to_cartesian_kspace=lambda v: v)


@pytest.mark.parametrize("method", [0, 1])
@pytest.mark.parametrize("start,end,step,expected", [
    (0.5, 1.5, 0.25, [0.5, 0.75, 1, 1.25, 1.5]),
    (0.1, 0.3, 0.1, [0.1, 0.2, 0.3]),
    (1, 1, 0.25, [1]),
    (0.5, 1.4, 0.25, [0.5, 0.75, 1, 1.25]),
    (0.1, 0.29999999, 0.1, [0.1, 0.2]),
    (0.5, 0.6, 0.25, [0.5]),
    (1.1, 1.101, 0.001, [1.1, 1.101]),
    (0.5, 0.500001, 0.000001, [0.5, 0.500001]),
])
def test_shg_grid(model, method, start, end, step, expected):
    def sample(mode, eta, count, delta, first, fermi, nk, kpoints, scan_end=None):
        assert count == len(expected)
        assert delta == step
        assert scan_end == end
        axis = first + np.arange(count) * delta
        np.testing.assert_allclose(axis, expected, rtol=1e-14)
        return np.tile((1 + 2j) * axis, (27, 1))

    model.tb_solver.get_second_harmonic = sample
    calc = shg.Second_Harmonic_Generation(model, 0.05, 0, [start, end], step)
    calc.calculate_shg(method, np.ones(3, dtype=int))
    axis = np.asarray(expected)
    values = (1 + 2j) * axis * shg.elem_charge_SI**3 / shg.hbar_SI**2 / 2e10 / (2*np.pi)**3
    if method == 1:
        values /= axis**3 * (2*np.pi)**3
    for part in ("real", "imag"):
        data = np.loadtxt(Path(calc.output_path, f"shg_{part}.dat"), ndmin=2)
        np.testing.assert_array_equal(data[:, 0], axis)
        np.testing.assert_allclose(data[:, 1:], np.tile(getattr(values, part), (27, 1)).T,
                                   rtol=1e-8, atol=0)


@pytest.mark.parametrize("start,end,step", [
    (1, 0, 0.1), (0, 1, 0), (1, 1, -1), (0, np.inf, 1), (np.nan, 1, 1), (0, 1, np.inf),
])
def test_invalid_grid(model, start, end, step):
    with pytest.raises(ValueError):
        shg.Second_Harmonic_Generation(model, 0.05, 0, [start, end], step)


@pytest.mark.parametrize("bounds,step", [
    ([0, 0], 0.25), ([0, 1], 0.1), ([-0.5, 0.6], 0.25), ([-0.3, 0.3], 0.1),
])
def test_method1_zero_frequency(model, bounds, step):
    with pytest.raises(ValueError, match="zero frequency"):
        shg.Second_Harmonic_Generation(model, 0.05, 0, bounds, step, method=1)
    calc = shg.Second_Harmonic_Generation(model, 0.05, 0, bounds, step)
    with pytest.raises(ValueError, match="zero frequency"):
        calc.calculate_shg(1, np.ones(3, dtype=int))


@pytest.mark.parametrize("method,energy", [(0, 0.), (1, 1.)])
def test_single_frequency_plot(model, monkeypatch, method, energy):
    pytest.importorskip("matplotlib")
    monkeypatch.setenv("MPLBACKEND", "Agg")
    model.tb_solver.get_second_harmonic = Mock(return_value=np.ones((27, 1), complex))
    calc = shg.Second_Harmonic_Generation(model, 0.05, 0, [energy, energy], 0.25)
    calc.calculate_shg(method, np.ones(3, dtype=int))
    calc.print_plot_script()
    assert (Path(calc.output_path) / "shg.pdf").stat().st_size > 0
