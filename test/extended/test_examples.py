"""What a new user runs first: the quickstart of `README.md` (also the
landing page of the documentation), the examples page of the documentation
(`docs/pages/examples.py`) and `examples/quickstart.py`, as written.

In the pages, the code blocks of each `##` section run in order in one
namespace, in a temporary directory, and each must print the text block
under it, where a line `...` stands for any number of lines. The
`python-console` blocks run as doctests.
"""

import contextlib
import doctest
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

ROOT = pathlib.Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples"
EXAMPLES_PAGE = ROOT / "docs" / "pages" / "examples.py"

FENCE = re.compile(r"^```([\w-]*)\n(.*?)^```\n", re.S | re.M)


def sections(text):
    """The examples of a page: a list of (title, blocks), one per `##`
    section (the text before the first one is a section titled ""):
    `blocks` is a list of (language, code, expected output), the output the
    text block right after a python block, or None."""
    out = [("", [])]
    position = 0
    for match in FENCE.finditer(text):
        for title in re.findall(r"^## (.*)$", text[position:match.start()], re.M):
            out.append((title, []))
        position = match.end()
        language, code = match.groups()
        blocks = out[-1][1]
        if language == "text" and blocks and blocks[-1][0] == "python" and blocks[-1][2] is None:
            blocks[-1] = (blocks[-1][0], blocks[-1][1], code)
        else:
            blocks.append((language, code, None))
    return [(title, blocks) for title, blocks in out if blocks]


def page_sections(path):
    return sections(path.read_text())


def run(code, namespace, name):
    with contextlib.redirect_stdout(io.StringIO()) as output, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        exec(compile(code, name, "exec"), namespace)
    return output.getvalue()


def matches(output, expected):
    """Whether `output` is `expected`, each of its lines `...` standing for
    any number of lines."""
    pattern = "".join(
        r"(?:.*\n)*?" if line == "..." else re.escape(line) + r"\n"
        for line in expected.splitlines()
    )
    return re.fullmatch(pattern, output) is not None


def run_section(title, blocks, check_output=True):
    """Run the blocks of a section; the outputs of its python blocks."""
    namespace, outputs = {}, []
    for index, (language, code, expected) in enumerate(blocks):
        name = "{} [block {}]".format(title or "page", index)
        if language == "python":
            output = run(code, namespace, name)
            outputs.append(output)
            if check_output and expected is not None:
                assert matches(output, expected), "{}: printed\n{}".format(name, output)
        elif language == "python-console":
            test = doctest.DocTestParser().get_doctest(code, namespace, name, None, 0)
            runner = doctest.DocTestRunner(optionflags=doctest.NORMALIZE_WHITESPACE)
            with contextlib.redirect_stdout(io.StringIO()) as report:
                runner.run(test, clear_globs=False)
            assert runner.failures == 0, report.getvalue()
            namespace.update(test.globs)  # a doctest runs in a copy
    return outputs


EXAMPLE_SECTIONS = page_sections(EXAMPLES_PAGE)


@pytest.mark.parametrize(
    "title, blocks", EXAMPLE_SECTIONS, ids=[title for title, _ in EXAMPLE_SECTIONS]
)
def test_examples_page(title, blocks, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    run_section(title, blocks)


def test_examples_page_sections():
    titles = [title for title, _ in EXAMPLE_SECTIONS]
    assert titles == [
        "Groups and representations", "Operator bases",
        "Documents, Lagrangians and output", "Matching problems",
    ]


def test_readme_quickstart(tmp_path, monkeypatch):
    """The quickstart of the README prints the output shown under it, and
    its overview of the interface runs."""
    monkeypatch.chdir(tmp_path)
    sections = dict(page_sections(ROOT / "README.md"))
    assert list(sections) == ["Installation", "Quickstart", "Web app"]
    (language, _, expected), (overview_language, _, _) = sections["Quickstart"]
    assert language == overview_language == "python" and expected
    run_section("Quickstart", sections["Quickstart"])


def test_readme_overview(tmp_path, monkeypatch):
    """The values that the comments of the overview of the README give
    are those of the expressions they follow."""
    monkeypatch.chdir(tmp_path)
    _, (_, code, _) = dict(page_sections(ROOT / "README.md"))["Quickstart"]
    namespace = {}
    run(code, namespace, "overview")
    assert sorted(path.name for path in tmp_path.iterdir()) == ["basis.json", "matching.json"]

    def value(start):
        line, = [line for line in code.splitlines() if line.startswith(start)]
        expression, comment = re.split(r"\s{2,}# ", line)
        return expression, comment

    namespace = {}
    for line in code.splitlines():  # before the edit of the problem
        if line.startswith("problem = problem.edit"):
            break
        exec(line, namespace)
    for start, shown in [
        ("octet * octet", str),
        ("(octet * octet * octet)", str),
        ("basis.count()", lambda count: "{} operators".format(count)),
        ("basis.count(flavors=True)", lambda count: "{} flavor components".format(count)),
    ]:
        expression, comment = value(start)
        assert shown(eval(expression, namespace)) == comment, start
    expression, comment = value("bg.singlets")
    assert all(name in str(eval(expression, namespace)) for name in ["f^ABC", "d^ABC"])
    assert "f^ABC and d^ABC" in comment
    expression, comment = value("basis.count(by_class=True)")
    assert comment == "for each class: {(H^2 H*^2, 2): 4, ...}"
    H = namespace["H"]
    assert eval(expression, namespace)[H**2 * H.conjugate**2, 2] == 4
    expression, comment = value("problem.parameters()")
    assert comment == "['MSigma', 'mH', 'lamSigma3x1', ...]"
    assert eval(expression, namespace)[:3] == ["MSigma", "mH", "lamSigma3x1"]
    assert {"lamHHcSigmax1", "lamSigma3x1"} <= set(eval(expression, namespace))


def test_landing_page_includes_the_readme():
    page = (ROOT / "docs" / "pages" / "home.py").read_text()
    assert ".. include:: ../../README.md" in page


def run_script(script, *arguments, cwd=EXAMPLES):
    environment = dict(os.environ, PYTHONPATH=str(ROOT))
    return subprocess.run(
        [sys.executable, str(EXAMPLES / script), *map(str, arguments)],
        cwd=str(cwd), env=environment, capture_output=True, text=True, timeout=900,
    )


def test_every_example_is_tested():
    scripts = {path.name for path in EXAMPLES.glob("*.py") if path.name[0] not in ".#"}
    assert scripts == {"quickstart.py"}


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
