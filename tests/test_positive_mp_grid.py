from copy import deepcopy

import numpy as np
import pytest

from pyatb.io import input as input_reader
from pyatb.kpt.kpoint_generator import mp_generator


@pytest.mark.parametrize("grid", [
    (-1, -1, 5), (1, 0, 2), (1.5, 1, 5), (1., 1., 5.),
    (True, 1, 5), (np.bool_(True), 1, 5), (1, 2), (1, 2, 3, 4), None,
])
def test_mp_generator_checks_each_dimension(grid):
    with pytest.raises(ValueError, match="grid must contain exactly three positive integers"):
        mp_generator(2, np.zeros(3), *np.eye(3), grid)


def test_mp_generator_preserves_valid_batch_order():
    generator = mp_generator(2, np.zeros(3), *np.eye(3), np.array([1, 2, 2]))
    assert generator.total_kpoint_num == 4
    np.testing.assert_array_equal(np.concatenate(list(generator)),
                                  [[0, 0, 0], [0, 0, .5], [0, .5, 0], [0, .5, .5]])


@pytest.mark.parametrize("block, options, key, following", [
    ("OPTICAL_CONDUCTIVITY", "occ_band 1", "grid", "method 1"),
    ("BAND_STRUCTURE", "kpoint_mode mp", "mp_grid", "wf_collect 0"),
])
@pytest.mark.parametrize("value", ["-1 -1 5", "1 0 5", "1.5 1 5", "1.0 1 5", "1 2", "1 2 3 4", "1 2 3"])
def test_input_preserves_valid_grids_and_rejects_malformed_rows(
    block, options, key, following, value, tmp_path, monkeypatch,
):
    monkeypatch.setattr(input_reader, "INPUT", deepcopy(input_reader.INPUT))
    monkeypatch.setattr(input_reader, "function_switch", dict(input_reader.function_switch))
    path = tmp_path / "Input"
    path.write_text(f"{block} {{ {options} {key} {value} {following} }}\n")
    if value == "1 2 3":
        input_reader.update_INPUT(path)
        assert input_reader.INPUT[block][key] == [1, 2, 3]
    else:
        with pytest.raises(ValueError, match=f"{key} must contain exactly three positive integers"):
            input_reader.update_INPUT(path)
