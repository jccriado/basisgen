"""Build the documentation of BasisGen with pdoc.

    pip install -e '.[docs]'
    python docs/build_api.py [OUTPUT_DIRECTORY]

writes a static HTML site to OUTPUT_DIRECTORY (default `build/api`); open
its `index.html`. The site has

- the pages (`PAGES`): the modules of `pages/`, which are only a docstring.
  The landing page, `home.py`, includes the description, installation and
  quickstart of `README.md` (between `<!-- landing -->` markers);
  `examples.py` has the examples, `conventions.py` the conventions and
  limitations, and `document_format.py` includes the specification of the
  operator documents (`operator_format/README.md`);
- the web app, in `app/` (`basisgen.webapp.build`): a static site, which
  runs BasisGen in the browser;
- the API (`MODULES`): what a script uses. The package (the names of
  `basisgen.__all__`), the classes of the results of its functions and
  methods, each on the page of its module, and the Standard Model. A page
  has the names listed for it in `MODULES`, not all of its module's
  `__all__`: the rest of a module is documented in its source.

`api_templates/` changes pdoc's templates: the site opens on the landing
page, and the sidebar of every page shows the whole site (the pages with
their sections, and the modules of the API), and the subsections or the
members (classes, functions, variables) of the page itself.
"""

import importlib
import importlib.metadata
import pathlib
import re
import sys

import markupsafe
import pdoc
import pdoc.render_helpers

ROOT = pathlib.Path(__file__).resolve().parent.parent

# {module name: title}, in the order of the sidebar; the first is the
# landing page.
PAGES = {
    "home": "BasisGen",
    "examples": "Examples",
    "conventions": "Conventions and limitations",
    "document_format": "Document format",
}

# {module: the names of its page}, in the order of the sidebar; None for
# the names of the module's `__all__` (and those of `EXTRA`). First the package, then the classes
# of the results of its functions and methods, in the order of the package
# docstring (group theory; the bases and the matching problems of an EFT),
# then the Standard Model.
MODULES = {
    "basisgen": None,
    "basisgen.group_theory": ["Irrep", "IrrepCounter", "Singlets", "Singlet"],
    "basisgen.explicit_basis": ["ExplicitBasis"],
    "basisgen.four_dimensions": ["FourDimensionalBasis", "ClassRelations", "Choice"],
    "basisgen.matching": ["MatchingProblem"],
    "basisgen.standard_model": None,
}

# {module: names added to those of its `__all__`}: the classes of results
# that have no page of their own.
EXTRA = {"basisgen": ["FieldContent"]}

# {name where a class is defined: name with which its page documents it},
# for the classes on the page of a module that takes them from another:
# pdoc writes a class in a signature with the module that defines it.
ALIASES = {
    "basisgen.representations.Irrep": "basisgen.group_theory.Irrep",
    "basisgen.representations.IrrepCounter": "basisgen.group_theory.IrrepCounter",
}

DOCFORMAT = "markdown"


def sections(module):
    """The sections of the docstring of `module`, as pdoc renders it: a
    list of (id, title, subsections), the subsections a list of (id,
    title)."""
    markdown = pdoc.render_helpers.to_markdown(module.docstring, module, DOCFORMAT)
    html = pdoc.render_helpers.to_html(markdown)
    result = []
    for level, anchor, title in re.findall(r'<h([23]) id="([^"]+)">(.*?)</h\1>', html):
        title = re.sub(r"<[^>]+>", "", title)
        if level == "2":
            result.append((anchor, title, []))
        elif result:
            result[-1][2].append((anchor, title))
    return result


def select_names():
    """Give each module of `MODULES` the names of its page as its
    `__all__`, which is what pdoc documents (in this process only)."""
    for name, names in MODULES.items():
        module = importlib.import_module(name)
        if names is None:
            names = list(module.__all__) + EXTRA.get(name, [])
        missing = [member for member in names if not hasattr(module, member)]
        if missing:
            raise ValueError("{} has no {}".format(name, ", ".join(missing)))
        module.__all__ = list(names)


def _spans(name):
    """`name` as pdoc's highlighted signatures write it."""
    return markupsafe.Markup('<span class="o">.</span>'.join(
        '<span class="n">{}</span>'.format(part) for part in name.split(".")
    ))


def linkify_with_aliases(linkify):
    """pdoc's `linkify`, with the classes of `ALIASES` written (and so
    linked) with the names of their pages."""

    @pdoc.render_helpers.pass_context
    def wrapper(context, code, *args, **kwargs):
        for defined, documented in ALIASES.items():
            code = code.replace(_spans(defined), _spans(documented))
            code = code.replace(defined, documented)
        return linkify(context, code, *args, **kwargs)

    return wrapper


def configure():
    pdoc.render.configure(
        docformat=DOCFORMAT,
        footer_text="BasisGen {}".format(importlib.metadata.version("basisgen")),
        math=True,  # $...$ and $$...$$ in docstrings, rendered by MathJax
        search=True,
        show_source=False,
        template_directory=ROOT / "docs" / "api_templates",
    )
    pdoc.render.env.globals.update(
        site_pages=PAGES, site_modules=MODULES, page_sections=sections,
    )
    pdoc.render.env.filters["linkify"] = linkify_with_aliases(
        pdoc.render_helpers.linkify
    )


def main(argv):
    select_names()
    configure()
    output = pathlib.Path(argv[0]) if argv else ROOT / "build" / "api"
    pages = [ROOT / "docs" / "pages" / (name + ".py") for name in PAGES]
    sys.dont_write_bytecode = True  # no __pycache__ in docs/pages
    pdoc.pdoc(*pages, *MODULES, output_directory=output)
    # the pages of modules that an earlier build documented
    for page in (output / "basisgen").glob("*.html"):
        if "basisgen." + page.stem not in MODULES:
            page.unlink()
    print("wrote", output / "index.html")
    # the web app, which runs BasisGen in the browser (basisgen.webapp)
    from basisgen import webapp

    print("wrote", webapp.build(output / "app") / "index.html")


if __name__ == "__main__":
    main(sys.argv[1:])
