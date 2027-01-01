"""Render every ``cnvkit.py`` subcommand's ``--help`` output into the manual.

The ``cli-reference`` directive walks the argparse tree built in
:mod:`cnvlib.commands` and emits one section per command, each containing that
command's help text exactly as the terminal shows it, followed by the version
history of the command from :mod:`cli_history`.

Help text is inserted as a literal block, i.e. as an opaque text node rather
than as reStructuredText. CNVkit's help strings were written for an 80-column
terminal, not for publication: they contain glob patterns (``*.cnr``), option
names (``--diagram``) and quoted values with apostrophes, all of which docutils
would otherwise interpret as markup. Parsing them produces broken emphasis, en
dashes in place of option prefixes, and spurious definition lists -- silently,
in the case of the third-party extensions surveyed before this module was
written. A literal block cannot be misread, so the page is correct by
construction rather than by escaping every help string.
"""

from __future__ import annotations

import json
import os
from typing import TYPE_CHECKING

from cli_history import HISTORY_FILE, to_rst, walk_parsers
from docutils import nodes
from sphinx.util.docutils import SphinxDirective

from cnvlib.commands import AP

if TYPE_CHECKING:
    import argparse


def format_help(parser: argparse.ArgumentParser, prog: str) -> str:
    """Return `parser`'s help text as it would appear under the name `prog`.

    Two details of argparse have to be overridden for the result to be
    reproducible. It derives ``prog`` from ``sys.argv[0]``, which during a
    documentation build is the build tool, and it wraps help text to the
    caller's terminal, which would otherwise make the rendered page depend on
    the environment that happened to build it. Both are restored afterward,
    since the parser is a module-level singleton shared with whatever else
    imports :mod:`cnvlib.commands`.
    """
    old_prog = parser.prog
    old_columns = os.environ.get("COLUMNS")
    parser.prog = prog
    os.environ["COLUMNS"] = "80"
    try:
        return parser.format_help()
    finally:
        parser.prog = old_prog
        if old_columns is None:
            del os.environ["COLUMNS"]
        else:
            os.environ["COLUMNS"] = old_columns


class CliReference(SphinxDirective):
    """Emit the ``--help`` output and version history of each CNVkit subcommand."""

    has_content = False

    def run(self) -> list[nodes.Node]:
        self.env.note_dependency(str(HISTORY_FILE))
        history = json.loads(HISTORY_FILE.read_text())
        sections = []
        for names, parser in walk_parsers(AP):
            prog = f"cnvkit.py {names[0]}".strip()
            help_text = format_help(parser, prog)
            section = nodes.section(ids=[nodes.make_id(prog)], names=[prog])
            section += nodes.title(text=prog)
            block = nodes.literal_block(help_text, help_text)
            # Without an explicit lexer Pygments guesses, and colors fragments
            # of the help text as though they were Python source.
            block["language"] = "none"
            section += block
            section += self.parse_text_to_nodes(to_rst(history, names))
            sections.append(section)
        return sections


def setup(app):
    app.add_directive("cli-reference", CliReference)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
