import ast
from pathlib import Path

import totum


def test_the_stub_lists_every_given_name() -> None:
    stub = Path(totum.__file__).with_name("given.pyi")
    tree = ast.parse(stub.read_text(encoding="utf-8"))
    names = {
        alias.asname or alias.name
        for node in tree.body
        if isinstance(node, ast.ImportFrom) and node.module == "totum"
        for alias in node.names
    }

    assert names == set(totum.__all__)
