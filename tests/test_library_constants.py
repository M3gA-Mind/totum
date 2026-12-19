import ast
from pathlib import Path

LIBRARY = Path(__file__).parent.parent / "src/lib"
CONSTANTS = {
    "9.1093837139": "particles/particles.totum.py",
    "1.67262192595": "particles/particles.totum.py",
    "938.27208943": "particles/particles.totum.py",
    "6371.0084": "foundations/constants.totum.py",
    "6378.137": "foundations/constants.totum.py",
    "6356.752": "foundations/constants.totum.py",
    "6371.2": "foundations/constants.totum.py",
    "2.7255": "cosmos/expansion.totum.py",
    "0.02237": "cosmos/expansion.totum.py",
    "6.02214076": "foundations/constants.totum.py",
}


def test_no_constant_is_typed_twice_in_the_library() -> None:
    """Known constants, measured values, and reference data are entered only at their source."""
    found: dict[str, list[str]] = {number: [] for number in CONSTANTS}
    for path in LIBRARY.rglob("*.totum.py"):
        source = path.read_text(encoding="utf-8")
        tree = ast.parse(source, filename=str(path))
        docstrings = {
            id(parent.body[0].value)
            for parent in ast.walk(tree)
            if isinstance(parent, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef))
            and parent.body
            and isinstance(parent.body[0], ast.Expr)
            and isinstance(parent.body[0].value, ast.Constant)
            and isinstance(parent.body[0].value.value, str)
        }
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and id(node) not in docstrings:
                if isinstance(node.value, str):
                    text = node.value
                elif isinstance(node.value, (int, float)) and not isinstance(node.value, bool):
                    text = ast.get_source_segment(source, node) or str(node.value)
                else:
                    continue
                for number in CONSTANTS:
                    if number in text:
                        found[number].append(path.relative_to(LIBRARY).as_posix())

    for number, owner in CONSTANTS.items():
        assert found[number], f"{number} is no longer defined in the library"
        assert set(found[number]) == {owner}, (
            f"{number} is typed in {found[number]}, not only {owner}"
        )
