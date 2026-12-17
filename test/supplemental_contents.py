"""Field contents of the symmetry-restoring SMEFT counterterms of
arXiv:2507.19589 (test-only tool, for `test_counterterms.TestSupplemental`).

The supplemental material of the paper (ancillary file `Supplemental.tex`
of v2, https://arxiv.org/src/2507.19589v2/anc/Supplemental.tex) lists the
counterterms in the identity limit Omega -> 1 (its Sec. 2: d = 4, the
Weinberg operator and d = 6) in LaTeX. This module reads that section and
gives the field content (fields and number of derivatives) of every
term; the test checks that each content is complete in the counterterm
basis. Run

    python -m test.supplemental_contents Supplemental.tex

to print the contents in the form of `test_counterterms.SUPPLEMENTAL`.

Names: q, u, d, l, e (fermions; + "c" for the conjugates), H, Hc (the
Higgs and its conjugate; H~ = eps H*), AB, AW, AG (gauge fields), FB,
FW, FG (field strengths, also dual), D (derivatives, covariant or
partial; the arrow derivative counts 1).
"""

import re
import sys
from collections import Counter
from fractions import Fraction

SECTION = r"\section{Symmetry-restoring counterterms in the SMEFT}"
NEXT_SECTION = r"\section{Spurion-dependent symmetry-restoring counterterms}"

HYPERCHARGES = {
    "q": Fraction(1, 6), "u": Fraction(2, 3), "d": Fraction(-1, 3),
    "l": Fraction(-1, 2), "e": Fraction(-1), "H": Fraction(1, 2),
}


def _group_end(text, i, open_="{", close="}"):
    """Index past the group that starts at text[i] == open_."""
    depth = 0
    for j in range(i, len(text)):
        if text[j] == open_:
            depth += 1
        elif text[j] == close:
            depth -= 1
            if depth == 0:
                return j + 1
    raise ValueError("unbalanced group: " + text[i:i + 50])


def _scripts_end(text, j):
    """Index past the sub/superscripts that follow position j."""
    while True:
        k = j
        while k < len(text) and text[k] == " ":
            k += 1
        if k + 1 >= len(text) or text[k] not in "_^":
            return j
        if text[k + 1] == "{":
            j = _group_end(text, k + 1)
        elif text[k + 1] == "\\":
            j = k + 1 + re.match(r"\\[a-zA-Z]+", text[k + 1:]).end()
        else:
            j = k + 2


# coefficients and invariant tensors (dropped with their scripts)
_COEFFICIENT = re.compile("|".join([
    r"\\bar\{\\mathcal\{C\}\}", r"\\mathcal\{C\}", r"\\bar\{y\}_[ude]", r"y_[ude]",
    r"g_[YLs]", r"\\delta", r"\\frac", r"t\^", r"T\^", r"d\^\{ABC\}", r"f\^\{ABC\}",
    r"\\varepsilon[\^_]\{(?:IJK|ij|jk|ik)\}", r"\\tr", r"\\gamma",
    r"\\sigma\^\{\\bar", r"\\varepsilon\^\{\\bar",
]))


def _remove_coefficients(text):
    out, i = [], 0
    while i < len(text):
        match = _COEFFICIENT.match(text, i)
        if not match:
            out.append(text[i])
            i += 1
            continue
        token, j = match.group(0), match.end()
        if token.startswith((r"\sigma", r"\varepsilon^{\bar")):
            j = _group_end(text, text.index("{", i))
        elif token == r"\tr":
            j = text.index(r"\}", text.index(r"\{", j)) + 2
        elif token in ("t^", "T^"):
            j = _group_end(text, j)
        elif token == r"\frac":
            j = _group_end(text, _group_end(text, j))
        out.append(" ")
        i = _scripts_end(text, j)
    text = "".join(out)
    # what is left of parenthesized coefficients, (C^{(1)}_{Hq})^{rt}
    text = re.sub(r"\(\s*\{?\(\d\)\}?\s*\)", " ", text)
    return re.sub(r"\(\s*\)(\^\{[a-z]+\})?", " ", text)


def _split_terms(text):
    """Split at the + and - outside brackets; \\Big[ \\Big] become [ ]."""
    text = text.replace(r"\Big[", "[").replace(r"\Big]", "]")
    terms, depth, current = [], 0, ""
    for c in text:
        depth += c in "({["
        depth -= c in ")}]"
        if c in "+-" and depth == 0:
            terms.append(current)
            current = ""
        else:
            current += c
    terms.append(current)
    return [term for term in terms if term.strip()]


_FIELD = re.compile(
    r"\\slashed\{\\overline\{(?P<slashed>[BWG])\}\}"
    r"|\\overline\{(?P<bar>q|u|d|\\ell|e)\}"
    r"|(?P<tilde_dagger>(?:\\widetilde|\\tilde)\{H\}\^\{\\dagger\})"
    r"|(?P<tilde>(?:\\widetilde|\\tilde)\{H\})"
    r"|(?:\\widetilde|\\tilde)\{(?P<dual>[BWG])\}"
    r"|(?P<dagger>H\^\{\\dagger\})"
    r"|(?P<box>\\partial\^\{2\})"
    r"|(?P<derivative>\\overset\{\\leftrightarrow\}\{\\partial\}|\\partial|D_\{)"
    r"|(?<![a-zA-Z\\])(?P<fermion>q|u|d|\\ell|e)(?=[_^])"
    r"|(?<![a-zA-Z\\])(?P<boson>[BWG])(?=[_^])"
    r"|(?<![a-zA-Z\\])(?P<higgs>H)(?![a-zA-Z])"
)
_LORENTZ = re.compile(r"\\bar\{?\s*\\(?:mu|nu|rho|sigma)")


def _fields(text):
    out = Counter()
    for match in _FIELD.finditer(text):
        kind = match.lastgroup
        value = match.group(kind)
        if kind == "slashed":
            out["A" + value] += 1
        elif kind == "bar":
            out[value.replace(r"\ell", "l") + "c"] += 1
        elif kind in ("tilde_dagger", "higgs"):
            out["H"] += 1
        elif kind in ("tilde", "dagger"):
            out["Hc"] += 1
        elif kind == "dual":
            out["F" + value] += 1
        elif kind == "box":
            out["D"] += 2
        elif kind == "derivative":
            out["D"] += 1
        elif kind == "fermion":
            out[value.replace(r"\ell", "l")] += 1
        else:  # B, W, G: gauge field or field strength, by its Lorentz indices
            scripts = text[match.end():_scripts_end(text, match.end())]
            n_indices = len(_LORENTZ.findall(scripts))
            power = 2 if re.search(r"(\\,|\{)\s*2\}", scripts) else 1  # W_mu^{I 2}
            if n_indices not in (1, 2):
                raise ValueError("cannot read " + text[match.start():match.start() + 40])
            out[("A" if n_indices == 1 else "F") + value] += power
    return out


def _term_contents(term):
    """The contents of a term: brackets with fields in them are sums of
    operators."""
    rest, groups, i = "", [], 0
    while i < len(term):
        if term[i] == "[":
            j = _group_end(term, i, "[", "]")
            inner = term[i + 1:j - 1]
            if sum(_fields(inner).values()):
                groups.append(inner)
            i = j
        else:
            rest += term[i]
            i += 1
    out = [_fields(rest)]
    for group in groups:
        inner = [c for t in _split_terms(group) for c in _term_contents(t)]
        out = [a + b for a in out for b in inner]
    return out


def hypercharge(content):
    return sum(
        (-1 if name.endswith("c") else 1) * HYPERCHARGES[name.rstrip("c")] * n
        for name, n in content.items()
        if name.rstrip("c") in HYPERCHARGES
    )


def term_contents(text):
    """[(equation label, content Counter)] for every term of Sec. 2 of the
    supplemental material (LaTeX source `text`)."""
    text = text[text.index(SECTION):text.index(NEXT_SECTION)]
    out = []
    for equation in re.split(r"\\Delta\s*&S_", text)[1:]:
        label, body = equation.split("=", 1)
        for stop in (r"\end{align}", r"\\[3.0 ex]"):
            body = body.split(stop)[0]
        body = body.replace(r"\nonumber", " ").replace(r"\\[0.8 ex]", " ").replace("&", " ")
        body = _remove_coefficients(body)
        body = re.sub(r"(\([^()]*\))\^\{ ?2\}", r"\1\1", body)  # (H^dagger H)^2
        for term in _split_terms(body):
            for content in _term_contents(term):
                if not sum(content.values()):  # Delta S = 0
                    continue
                if hypercharge(content) == -1 and content["Hc"]:
                    # (ubar d H~ q) stands for (ubar d H~^dagger q)
                    content["Hc"] -= 1
                    content["H"] += 1
                if hypercharge(content):
                    raise ValueError("content with hypercharge: %s" % dict(content))
                out.append((label.strip(), +content))
    return out


def contents(text):
    """The distinct contents, as sorted (name, power) tuples."""
    return sorted({tuple(sorted(content.items())) for _, content in term_contents(text)})


def main(path):
    with open(path) as file:
        found = contents(file.read())
    for content in found:
        print("    {!r},".format(" ".join(
            name if n == 1 else "{}^{}".format(name, n) for name, n in content
        )))
    print("# {} contents".format(len(found)), file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1])
