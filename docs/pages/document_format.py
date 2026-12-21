"""
.. include:: ../operator_format/README.md
   :start-line: 2
   :end-before: ## 6. Mapping to the current code
"""

# The page of the operator document format in the documentation
# (docs/build_api.py): pdoc renders this docstring, with the specification
# of docs/operator_format/README.md (its sections 1 to 5; the rest is about
# the code). pdoc expands `.. include::` only in reStructuredText
# docstrings; the rest of the text, Markdown, comes out unchanged.
__docformat__ = "restructuredtext"
