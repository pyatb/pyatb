"""The pre-runtime timer stub must satisfy the runtime timer's call surface."""

from __future__ import annotations

from copy import deepcopy

import pyatb


MINIMAL_INPUT = """INPUT_PARAMETERS
{
    nspin 1
    package ABACUS
    fermi_energy 0
    fermi_energy_unit eV
    HR_route data-HR-sparse_SPIN0.csr
    SR_route data-SR-sparse_SPIN0.csr
    HR_unit Ry
    rR_unit Bohr
}
LATTICE
{
    lattice_constant 1
    lattice_constant_unit Angstrom
    lattice_vector 1 0 0 0 1 0 0 0 1
}
"""


def test_noop_timer_exposes_the_runtime_timer_methods():
    timer = pyatb._NoOpTimer()
    for name in ("program_start", "program_end", "moment", "start", "end", "print_all"):
        assert callable(getattr(timer, name))


def test_read_input_works_before_runtime_initialization(tmp_path, monkeypatch):
    """Regression: parsing used to raise AttributeError on ``timer.start``.

    The module-level ``timer`` is replaced by a real one once any test calls
    ``initialize_runtime``, so the pre-runtime condition is recreated
    explicitly instead of depending on import order.
    """
    from pyatb.io import input as pyatb_input

    monkeypatch.setattr(pyatb_input, "timer", pyatb._NoOpTimer(), raising=False)
    # The CLI parser consumes its schema and switch table in place. This
    # process also runs other parser tests, unlike a single CLI invocation.
    monkeypatch.setattr(pyatb_input, "INPUT", deepcopy(pyatb_input.INPUT))
    monkeypatch.setattr(pyatb_input, "function_switch", dict(pyatb_input.function_switch))
    monkeypatch.setattr(pyatb_input, "OUTPUT_PATH", str(tmp_path))
    monkeypatch.chdir(tmp_path)

    input_path = tmp_path / "Input"
    input_path.write_text(MINIMAL_INPUT, encoding="utf-8")

    pyatb_input.read_input(str(input_path))  # must not raise AttributeError
