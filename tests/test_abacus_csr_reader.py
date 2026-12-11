"""Reader contracts derived from ABACUS legacy and HContainer CSR layouts."""
import numpy as np
import pytest

from pyatb.constants import Ry_to_eV, Ang_to_Bohr
from pyatb.io.abacus_read_xr import abacus_readHR, abacus_readSR, abacus_readrR


def matrix_text(modern, complex_values=False):
    values = '(1,0) (2, 3)\n(2,-3) (4,0)' if complex_values else '1 2\n3 4'
    if not modern:
        values = values.replace('\n', ' ')
        # Legacy zero-nnz blocks have no CSR payload.
        return ('STEP: 0\nMatrix Dimension of H(R): 2\nMatrix number of H(R): 2\n'
                '0 0 0 0\n1 0 -1 4\n' + values + '\n0 1 0 1\n0 2 4\n')
    return (' --- Ionic Step 1 ---\n # print H matrix in real space H(R)\n'
            ' 1 # number of spin directions\n 1 # spin index\n'
            ' 2 # number of localized basis\n 2 # number of Bravais lattice vector R\n\n'
            'user_defined_lattice\n1\n1 0 0\n0 1 0\n0 0 1\nSi\n2\nDirect\n0 0 0\n0.25 0.25 0.25\n'
            '# CSR Format\n# explanation\n\n0 0 0 0\n# CSR values\n\n'
            '# CSR column indices\n\n# CSR row pointers\n0 0 0\n'
            '1 0 -1 4\n# CSR values\n' + values + '\n# CSR column indices\n0 1\n0 1\n'
            '# CSR row pointers\n0 2\n4\n')


@pytest.mark.parametrize('modern', [False, True])
@pytest.mark.parametrize('nspin', [1, 2, 4])
@pytest.mark.parametrize('kind', ['H', 'S'])
def test_reads_both_formats_with_units_spin_and_zero_block(tmp_path, modern, nspin, kind):
    path = tmp_path / 'arbitrary-name.csr'
    path.write_text(matrix_text(modern, nspin == 4))
    if kind == 'H':
        result = abacus_readHR(nspin, str(path), 'Ry')
        factor = Ry_to_eV
    else:
        result = abacus_readSR(nspin, str(path))
        factor = 1
    assert result.des == kind and result.basis_num == 2 and result.R_num == 2
    np.testing.assert_array_equal(result.R_direct_coor, [[0, 0, 0], [1, 0, -1]])
    expected = np.array([[0, 0, 0], [1, 2+3j if nspin == 4 else 2, 4]]) * factor
    np.testing.assert_allclose(result.XR.toarray(), expected, rtol=0, atol=0)


@pytest.mark.parametrize('change', ['empty', 'truncated', 'extra_values', 'bad_columns', 'bad_pointers'])
def test_rejects_malformed_modern_matrix(tmp_path, change):
    text = matrix_text(True)
    if change == 'empty': text = ''
    if change == 'truncated': text = text.rsplit('4', 1)[0]
    if change == 'extra_values': text = text.replace('1 2\n3 4', '1 2 3 4 5')
    if change == 'bad_columns': text = text.replace('0 1\n0 1', '0 2\n0 1')
    if change == 'bad_pointers': text = text.replace('0 2\n4', '0 3\n2')
    path = tmp_path / 'bad.csr'
    path.write_text(text)
    with pytest.raises(ValueError):
        abacus_readHR(1, str(path), 'eV')


def test_legacy_position_matrix_units_and_empty_component(tmp_path):
    path = tmp_path / 'rr.csr'
    path.write_text('STEP: 0\nMatrix Dimension of r(R): 2\nMatrix number of r(R): 1\n'
                    '0 0 0\n2\n1 2\n0 1\n0 1 2\n0\n2\n3 4\n0 1\n0 1 2\n')
    result = abacus_readrR(str(path), 'Bohr')
    for matrix, expected in zip(result, [[1, 0, 2], [0, 0, 0], [3, 0, 4]]):
        np.testing.assert_allclose(matrix.XR.toarray()[0], np.array(expected)/Ang_to_Bohr)


def test_alignment_keeps_inputs_and_rejects_ambiguous_coordinates():
    from scipy.sparse import csc_matrix
    from pyatb.tb.multixr import multiXR
    from pyatb.io.abacus_read_xr import _align_abacus_R

    h, s = multiXR('H'), multiXR('S')
    h.set_XR(1, np.array([[0,0,0]]), 1, csc_matrix([[2.0]]))
    s.set_XR(1, np.array([[1,0,0]]), 1, csc_matrix([[3.0]]))
    aligned = _align_abacus_R(h, s)
    assert h.R_num == s.R_num == 1
    np.testing.assert_array_equal(h.XR.toarray(), [[2]])
    np.testing.assert_array_equal(s.XR.toarray(), [[3]])
    np.testing.assert_array_equal(aligned[0].XR.toarray(), [[2],[0]])
    np.testing.assert_array_equal(aligned[1].XR.toarray(), [[0],[3]])
    s.set_XR(2, np.array([[0,0,0],[0,0,0]]), 1, csc_matrix([[3.0],[4.0]]))
    with pytest.raises(ValueError, match='duplicate R'):
        _align_abacus_R(h, s)
    s.set_XR(1, np.array([[0,0,0]]), 2, csc_matrix([[1,0,1]]))
    with pytest.raises(ValueError, match='basis dimensions'):
        _align_abacus_R(h, s)
