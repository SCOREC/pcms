# Sphinx configuration for the PCMS documentation.
#
# Build from the repository root with:
#   pip install -r docs/requirements.txt
#   sphinx-build -b html docs docs/_build/html
#
# The C++ API is generated from include/ by Doxygen (XML only) and rendered
# with Breathe/Exhale. The Python API is rendered with autodoc from the compiled
# ``pcms`` module, which must be importable (e.g. on PYTHONPATH).

import pathlib
import subprocess

from docutils import nodes
from sphinx.util import logging

logger = logging.getLogger(__name__)

docs_dir = pathlib.Path(__file__).parent.resolve()
repo_root = docs_dir.parent

project = "PCMS"
author = "SCOREC"
copyright = "Rensselaer Polytechnic Institute"

extensions = [
    "breathe",
    "exhale",
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.mathjax",
]

source_suffix = {".rst": "restructuredtext", ".md": "markdown"}
exclude_patterns = ["_build", "_doxygen", "api", "release-notes"]
myst_enable_extensions = ["dollarmath"]
myst_heading_anchors = 2

html_theme = "sphinx_rtd_theme"
html_theme_options = {"navigation_depth": 2}
html_copy_source = False
html_static_path = ["_static"]
html_css_files = ["examples.css"]

# -- C++ API -----------------------------------------------------------------

# The Doxyfile at the repository root writes XML to docs/_doxygen/xml.
subprocess.run(["doxygen", "Doxyfile"], cwd=repo_root, check=True)

breathe_projects = {"pcms": str(docs_dir / "_doxygen" / "xml")}
breathe_default_project = "pcms"
breathe_default_members = ("members", "undoc-members")

exhale_args = {
    "containmentFolder": "./public_api",
    "rootFileName": "library_root.rst",
    "rootFileTitle": "C++ API",
    "doxygenStripFromPath": str(repo_root),
    "createTreeView": True,
    "fullToctreeMaxDepth": 1,
    "afterTitleDescription": (
        "For worked examples, see :doc:`../examples/README`."
    ),
    "exhaleExecutesDoxygen": False,
}

primary_domain = "cpp"

# The C API declares its handles as `typedef struct X X;`, which the C++
# domain reports as duplicate declarations.
suppress_warnings = ["duplicate_declaration.cpp"]

# -- Python API --------------------------------------------------------------

try:
    import pcms  # noqa: F401

    tags.add("pcms_python")  # noqa: F821 (provided by Sphinx)
    if not hasattr(pcms, "omega_h"):
        autodoc_mock_imports = ["pcms.omega_h"]
except ImportError:
    logger.warning(
        "the pcms Python module is not importable; the Python API page will "
        "be empty. Build PCMS with -DPCMS_ENABLE_PYTHON=ON and add it to "
        "PYTHONPATH."
    )
    autodoc_mock_imports = ["pcms"]


def link_example_api(app, doctree, docname):
    if app.builder.format != "html" or not docname.startswith("examples/"):
        return

    sections = [
        section for section in doctree.findall(nodes.section)
        if "api-used" in section["ids"]
    ]
    if not sections:
        return

    symbols = {}
    for domain in ("cpp", "py"):
        symbols[domain] = {
            name: (page, anchor)
            for name, _, _, page, anchor, _ in app.env.get_domain(domain).get_objects()
        }
    for section in sections:
        for table in section.findall(nodes.table):
            table["classes"].append("pcms-api-table")
            for row in next(table.findall(nodes.tbody)).findall(nodes.row):
                for entry, domain in zip(row.children, ("cpp", "py")):
                    for literal in list(entry.findall(nodes.literal)):
                        name = literal.astext().partition("(")[0]
                        if domain == "cpp" and not name.startswith("pcms::"):
                            name = f"pcms::{name}"
                        if name in symbols[domain]:
                            page, anchor = symbols[domain][name]
                            uri = app.builder.get_relative_uri(docname, page)
                            literal.replace_self(nodes.reference("", "", literal.deepcopy(),
                                                                 refuri=f"{uri}#{anchor}"))


def setup(app):
    app.connect("doctree-resolved", link_example_api)
