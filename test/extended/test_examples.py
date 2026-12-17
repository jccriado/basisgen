"""What a new user runs first: the scripts in `examples/` and the code
blocks of `README.md` and `v2_README.md`, as written.

Each script runs in its own interpreter (the one that runs the tests) and
must exit without error; the blocks of a README run in order in one
namespace, in a temporary directory.
"""

import contextlib
import io
import json
import os
import pathlib
import re
import subprocess
import sys
import warnings

import pytest

from basisgen.matching import check
from basisgen.serialization import validate

from .common import case

ROOT = pathlib.Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples"

SCRIPTS = [
    # (script, text expected in the output, extended)
    ("simple.py", "Total: 11", False),
    ("field_strength_tensors.py", "(BL)^4: 1", False),
    ("vector.py", "(W)^2 D^2", False),
    ("coefficients.py", "", False),
    ("standard_model.py", "(phi)^6: 1", False),
    ("SU5_GUT_scalar_potential.py", "(Phi)^4: 2", True),
]


def run_script(script, *arguments, cwd=EXAMPLES):
    environment = dict(os.environ, PYTHONPATH=str(ROOT))
    return subprocess.run(
        [sys.executable, str(EXAMPLES / script), *map(str, arguments)],
        cwd=str(cwd), env=environment, capture_output=True, text=True, timeout=900,
    )


def test_every_example_is_tested():
    scripts = {path.name for path in EXAMPLES.glob("*.py") if path.name[0] not in ".#"}
    assert scripts == {name for name, _, _ in SCRIPTS} | {"quickstart.py"}


@pytest.mark.parametrize("script, expected", [
    case(script, expected, ext=ext, id=script) for script, expected, ext in SCRIPTS
])
def test_example(script, expected):
    result = run_script(script)
    assert result.returncode == 0, result.stderr[-2000:]
    assert expected in result.stdout


@pytest.mark.parametrize("dimension", [4, pytest.param(6, marks=pytest.mark.extended)])
def test_quickstart(tmp_path, dimension):
    result = run_script("quickstart.py", tmp_path, dimension)
    assert result.returncode == 0, result.stderr[-2000:]
    written = {path.name for path in tmp_path.iterdir()}
    assert written == {
        "basis.txt", "basis.tex", "basis.json", "problem.json",
        "SingletUV.fr", "SingletUV_operators.json",
    }
    basis = json.loads((tmp_path / "basis.json").read_text())
    assert validate(basis) == []
    problem = json.loads((tmp_path / "problem.json").read_text())
    check(problem)
    assert problem["heavy"] == ["Phi"]
    assert validate(problem["uv"]["document"]) == [] and validate(problem["eft"]["document"]) == []
    for name in written:
        assert (tmp_path / name).read_text().strip(), name


def test_quickstart_without_arguments():
    """Without the output directory the script stops with its usage."""
    result = run_script("quickstart.py")
    assert result.returncode != 0
    assert "usage" in result.stderr and "Traceback" not in result.stderr


def blocks(readme):
    return re.findall(r"```python\n(.*?)```", (ROOT / readme).read_text(), re.S)


def run_block(readme, index, namespace):
    code = compile(blocks(readme)[index], "%s[block %d]" % (readme, index), "exec")
    with contextlib.redirect_stdout(io.StringIO()) as output, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        exec(code, namespace)
    return output.getvalue()


class TestReadme:
    def test_v1_readme(self):
        assert len(blocks("README.md")) == 2
        output = run_block("README.md", 0, {})
        assert "Total: 11" in output
        output = run_block("README.md", 1, {})
        assert "(BL)^4" in output

    def test_v2_readme(self, tmp_path, monkeypatch):
        """The blocks that are complete code, in order: the fields, the
        basis and its outputs, the FeynRules model, the SM extension, the
        counterterms."""
        monkeypatch.chdir(tmp_path)
        assert len(blocks("v2_README.md")) == 7
        namespace = {}
        run_block("v2_README.md", 0, namespace)
        text = run_block("v2_README.md", 1, namespace)
        assert "==" in text and validate(namespace["doc"]) == []
        run_block("v2_README.md", 2, namespace)
        assert (tmp_path / "out" / "fr" / "MyEFT.fr").read_text()
        assert namespace["doc"]["theory"]["terms"]
        eft = namespace["eft"]
        run_block("v2_README.md", 4, namespace)
        assert validate(namespace["doc"]) == []
        namespace["eft"] = eft
        run_block("v2_README.md", 6, namespace)
        assert namespace["ct"] is not None and namespace["sp"] is not None

    def test_v2_readme_theories(self, tmp_path, monkeypatch):
        """The block of the theories, for a document of dimension 4 (and
        `names` given)."""
        monkeypatch.chdir(tmp_path)
        namespace = {"names": {}}
        run_block("v2_README.md", 0, namespace)
        namespace["doc"] = namespace["eft"].explicit_operators(4, ibp=True).to_document(hermiticity=True)
        run_block("v2_README.md", 3, namespace)
        assert namespace["doc"]["theory"]["terms"]

    @pytest.mark.extended
    def test_v2_readme_as_written(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        namespace = {}
        for index in range(len(blocks("v2_README.md"))):
            run_block("v2_README.md", index, namespace)
