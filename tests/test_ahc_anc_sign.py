"""Regression tests for the charge Hall and Nernst sign conventions."""

import ast
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from mpi4py import MPI
from scipy.constants import eV, k
from scipy.integrate import simpson

from pyatb.berry import ahc, anc
from pyatb.constants import elem_charge_SI, hbar_SI
from pyatb.integration import grid_integrate_3d
from pyatb.tb import tb


def two_band(mass=None, swap_xy=False):
    """H = sin(kx) sx + sin(ky) sy + dz sz, with lattice spacing 1 angstrom."""
    order = [1, 0, 2] if swap_xy else [0, 1, 2]
    lattice = np.eye(3)[order]
    model = tb(nspin=4, lattice_constant=1.0, lattice_vector=lattice)
    model.basis_num = 2
    r = np.array([[0, 0, 0], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]])
    # Relabel translations too, so R in Cartesian coordinates stays unchanged.
    r = r[:, order].copy()
    # Upper triangle in the order 00, 01, 11.
    h = np.zeros((len(r), 3), complex)
    h[0] = [1, 0, -1]
    h[1:, 1] = [-0.5j, 0.5j, -0.5, 0.5]
    if mass is not None:
        # dz = mass + cos(kx) + cos(ky).
        h[0] = [mass, 0, -mass]
        h[1:, 0], h[1:, 2] = 0.5, -0.5
    s = np.zeros_like(h)
    s[0] = [1, 0, 1]
    zero = np.zeros_like(h)
    model.tb_solver.set_HSR(len(r), r, 2, h, s)
    model.tb_solver.set_rR(zero, zero, zero)
    return model


# The public repository's source-only pytest harness installs an MPI stub.
requires_native = unittest.skipUnless(
    hasattr(MPI, "COMM_SELF"), "Run native tests with unittest or pytest --noconftest"
)


class HallSignTest(unittest.TestCase):
    def setUp(self):
        out = tempfile.TemporaryDirectory()
        self.addCleanup(out.cleanup)
        comm = getattr(MPI, "COMM_SELF", MPI.COMM_WORLD)
        for module in (ahc, anc, grid_integrate_3d):
            context = patch.multiple(
                module, RANK=0, SIZE=1, COMM=comm,
                OUTPUT_PATH=out.name, RUNNING_LOG=str(Path(out.name) / "running.log"),
            )
            context.start()
            self.addCleanup(context.stop)
        self.grid = np.ones(3, dtype=int)
        # At Gamma the lower band has Omega_xy = -2 Im(1 * -i) / 2**2 = +1/2.
        self.scale = elem_charge_SI**2 / hbar_SI * 1e8  # S/cm for a = 1 angstrom
        self.expected = [0.0, 0.0, -0.5 * self.scale]

    @requires_native
    def test_direct_and_kubo_ahc(self):
        calc = ahc.AHC(two_band())
        calc.set_integrate_grid(self.grid, self.grid, np.inf)
        for method in (0, 1):
            with self.subTest(method=method):
                result = calc.get_ahc(fermi_energy=0.0, method=method)
                np.testing.assert_allclose(result, self.expected, atol=1e-10)

    @requires_native
    def test_chern_plateau_and_cell_orientation(self):
        # A = i<u|grad u>. The occupied band has C = -mass for mass = +/-1.
        # For layer spacing 1 angstrom the target is -C * (e^2/h) * 1e8 S/cm.
        grid = np.array([40, 40, 1])
        for mass in (-1, 1):
            expected = [0.0, 0.0, mass * self.scale / (2 * np.pi)]
            for swapped in (False, True):
                with self.subTest(mass=mass, swap_xy=swapped):
                    model = two_band(mass=mass, swap_xy=swapped)
                    calc = ahc.AHC(model)
                    calc.set_integrate_grid(grid, self.grid, np.inf)
                    for method in (0, 1):
                        result = calc.get_ahc(fermi_energy=0.0, method=method)
                        np.testing.assert_allclose(result, expected, rtol=1e-8, atol=1e-10)
                    # Finite eta regularizes the velocity sum, so allow for broadening.
                    spectrum = anc.ANC(model)
                    spectrum.set_parameters(0.0, np.array([-0.1, 0.1]), 0.1, 1e-4, grid)
                    np.testing.assert_allclose(spectrum.get_anc()[1], expected, rtol=1e-6, atol=1e-10)

    def test_adaptive_sign_and_tolerance(self):
        # This test only needs the lattice and the integral of a fixed curvature.
        for z in (1.0, -1.0):
            lattice = np.diag([1.0, 1.0, z])
            model = tb(nspin=4, lattice_constant=1.0, lattice_vector=lattice)
            calc = ahc.AHC(model)
            calc.set_integrate_adaptive(1e-3, 1e-2, self.grid)
            with patch.object(ahc, "adaptive_integral") as integrator:
                integrator.return_value.ans = np.array([0.0, 0.0, 0.5])
                result = calc.get_ahc(fermi_energy=0.0, method=0)
                np.testing.assert_allclose(result, self.expected)
                np.testing.assert_allclose(integrator.return_value.eps_abs, 1e-3 / self.scale)

    @requires_native
    def test_anc_hall_spectrum(self):
        calc = anc.ANC(two_band())
        calc.set_parameters(0.0, np.array([-0.1, 0.1]), 0.1, 1e-6, self.grid)
        calc.get_anc()
        data = np.loadtxt(Path(calc.output_path) / "sigma_mu.dat")
        np.testing.assert_allclose(data[1, 1:], self.expected, rtol=1e-6, atol=1e-10)

    def test_generated_mott_integral(self):
        model = tb(nspin=4, lattice_constant=1.0, lattice_vector=np.diag([1.0, 1.0, -1.0]))
        calc = anc.ANC(model)
        calc.set_parameters(0.0, np.array([-0.5, 0.5]), 0.01, 1e-6, self.grid)
        with patch("subprocess.run"):
            calc.print_plot_script()
        # Extract the generated integral and layer factors without plot or file I/O.
        path = Path(calc.output_path) / "plot_anc.py"
        tree = ast.parse(path.read_text(encoding="utf-8"))
        factors = {"alpha_factor_2D", "sigma_factor_2D"}
        tree.body = [
            node for node in tree.body
            if (isinstance(node, ast.FunctionDef) and node.name == "anc_integral")
            or (isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
                and node.targets[0].id in factors)
        ]
        scope = {"np": np, "k_b": k / eV, "simpson": simpson, "R_inv": 1.0}
        exec(compile(tree, str(path), "exec"), scope)
        for name in factors:
            self.assertEqual(scope[name], 1e-8)
        energy = np.linspace(-0.5, 0.5, 1001)
        # Unit positive slope in S/(cm eV) gives negative alpha in A/(cm K).
        temperature = 100.0
        alpha = scope["anc_integral"](energy, 1.0 + energy, 0.0, temperature)
        expected = -(np.pi**2 / 3) * (k / eV)**2 * temperature
        np.testing.assert_allclose(alpha, expected, rtol=1e-9)


if __name__ == "__main__":
    unittest.main()
