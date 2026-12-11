"""Exercise the real entry wrapper without importing the full native runtime."""
import ast
from pathlib import Path
from types import SimpleNamespace

import pytest


class GroupAborted(Exception):
    pass


@pytest.mark.parametrize("broken_log", [False, True])
def test_precompute_failure_aborts_even_if_logging_fails(broken_log):
    source = Path(__file__).resolve().parents[1] / "src/pyatb/main.py"
    tree = ast.parse(source.read_text())
    wrapper = next(node for node in tree.body
                   if isinstance(node, ast.FunctionDef) and node.name == "main")

    def failing_matrix_read():
        raise OSError("rank-specific CSR failure")

    def abort(code):
        raise GroupAborted(code)

    class BrokenStderr:
        def write(self, data):
            raise OSError("log quota exceeded")

    env = {"_main": failing_matrix_read, "RANK": 1, "SIZE": 2,
           "COMM": SimpleNamespace(Abort=abort),
           "sys": SimpleNamespace(stderr=BrokenStderr() if broken_log else None)}
    exec(compile(ast.Module(body=[wrapper], type_ignores=[]), str(source), "exec"), env)
    with pytest.raises(GroupAborted):
        env["main"]()
