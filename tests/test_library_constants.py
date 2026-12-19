import ast
import re
from pathlib import Path

LIBRARY = Path(__file__).parent.parent / "src/lib"
CONSTANTS = {
    "299792458": "foundations/constants.totum.py",
    "6.62607015": "foundations/constants.totum.py",
    "1.602176634": "foundations/constants.totum.py",
    "1.380649": "foundations/constants.totum.py",
    "9.80665": "foundations/constants.totum.py",
    "6.67430": "foundations/constants.totum.py",
    "7.2973525643": "foundations/constants.totum.py",
    "8.8541878188": "foundations/constants.totum.py",
    "1.25663706127": "foundations/constants.totum.py",
    "5.29177210544": "foundations/constants.totum.py",
    "4.3597447222060": "foundations/constants.totum.py",
    "6.6524587051": "foundations/constants.totum.py",
    "42.577478461": "foundations/constants.totum.py",
    "1.883531627": "particles/particles.totum.py",
    "1.67492750056": "particles/particles.totum.py",
    "939.56542194": "particles/particles.totum.py",
    "1875.61294500": "particles/particles.totum.py",
    "1.3271244": "motion/orbits.totum.py",
    "6.957": "motion/orbits.totum.py",
    "3.828e26": "motion/orbits.totum.py",
    "5772": "foundations/constants.totum.py",
    "3.986004": "motion/orbits.totum.py",
    "6378.1": "motion/orbits.totum.py",
    "1.2668653": "motion/orbits.totum.py",
    "71492": "motion/orbits.totum.py",
    "384400": "motion/orbits.totum.py",
    "0.04838624": "motion/orbits.totum.py",
    "365.256": "motion/orbits.totum.py",
    "86164.0905": "foundations/constants.totum.py",
    "8.0365e37": "foundations/constants.totum.py",
    "64.2295": "chemistry/weak_attractions.totum.py",
    "0.3761": "chemistry/weak_attractions.totum.py",
    "1089.92": "cosmos/expansion.totum.py",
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
    # Match whole mantissas without matching digits inside a different number.
    numbers = "|".join(re.escape(number) for number in CONSTANTS)
    literal = re.compile(rf"(?<![\d.])(?:{numbers})(?![\d.])")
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
                location = f"{path.relative_to(LIBRARY).as_posix()}:{node.lineno}"
                for match in literal.finditer(text.replace("_", "")):
                    found[match[0]].append(location)

    problems = [
        f"{number} belongs once in {owner}; found {locations}"
        for number, owner in CONSTANTS.items()
        if len(locations := found[number]) != 1 or locations[0].rsplit(":", 1)[0] != owner
    ]
    assert not problems, "\n".join(problems)
