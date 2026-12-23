import ast
import re
from decimal import Decimal
from pathlib import Path

LIBRARY = Path(__file__).parent.parent / "src/lib"
CONSTANTS = {
    "299792458": "foundations/constants.totum.py",
    "6.62607015e-34": "foundations/constants.totum.py",
    "1.602176634e-19": "foundations/constants.totum.py",
    "1.380649e-23": "foundations/constants.totum.py",
    "9.80665": "foundations/constants.totum.py",
    "6.67430e-11": "foundations/constants.totum.py",
    "7.2973525643e-3": "foundations/constants.totum.py",
    "8.8541878188e-12": "foundations/constants.totum.py",
    "1.25663706127e-6": "foundations/constants.totum.py",
    "5.29177210544e-11": "foundations/constants.totum.py",
    "4.3597447222060e-18": "foundations/constants.totum.py",
    "6.6524587051e-29": "foundations/constants.totum.py",
    "42.577478461": "foundations/constants.totum.py",
    "1.883531627e-28": "particles/particles.totum.py",
    "1.67492750056e-27": "particles/particles.totum.py",
    "939.56542194": "particles/particles.totum.py",
    "1875.61294500": "particles/particles.totum.py",
    "1.3271244e20": "motion/orbits.totum.py",
    "6.957e8": "motion/orbits.totum.py",
    "3.828e26": "motion/orbits.totum.py",
    "5772": "foundations/constants.totum.py",
    "3.986004e14": "motion/orbits.totum.py",
    "6378.1": "motion/orbits.totum.py",
    "1.2668653e17": "motion/orbits.totum.py",
    "71492": "motion/orbits.totum.py",
    "384400": "motion/orbits.totum.py",
    "0.0549": "motion/orbits.totum.py",
    "0.04838624": "motion/orbits.totum.py",
    "365.256": "motion/orbits.totum.py",
    "6378137": "foundations/constants.totum.py",
    "298.257223563": "foundations/constants.totum.py",
    "0.2454": "cosmos/expansion.totum.py",
    "0.322997448918": "cosmos/gravitational_waves.totum.py",
    "8.9875517923e9": "fields/electrostatics.totum.py",
    "7.292115e-5": "foundations/constants.totum.py",
    "0.3308": "foundations/constants.totum.py",
    "648000": "foundations/constants.totum.py",
    "86164.0905": "foundations/constants.totum.py",
    "8.0365e37": "foundations/constants.totum.py",
    "64.2295": "chemistry/weak_attractions.totum.py",
    "0.3761": "chemistry/weak_attractions.totum.py",
    "1089.92": "cosmos/expansion.totum.py",
    "9.1093837139e-31": "particles/particles.totum.py",
    "1.67262192595e-27": "particles/particles.totum.py",
    "938.27208943": "particles/particles.totum.py",
    "6371.0084": "foundations/constants.totum.py",
    "6378.137": "foundations/constants.totum.py",
    "6356.752": "foundations/constants.totum.py",
    "6371.2": "foundations/constants.totum.py",
    "2.7255": "cosmos/expansion.totum.py",
    "0.02237": "cosmos/expansion.totum.py",
    "6.02214076e23": "foundations/constants.totum.py",
}


def test_no_constant_is_typed_twice_in_the_library() -> None:
    """Known constants, measured values, and reference data are entered only at their source."""
    # Compare whole decimals, including equivalent scientific notation, and skip
    # the uncertainty in measured numbers when reading their central value.
    literal = re.compile(r"(?<![\d.])(\d+(?:\.\d*)?|\.\d+)(?:\(\d+\))?([eE][+-]?\d+)?")
    watched = {Decimal(number): number for number in CONSTANTS}
    # A mantissa can also be typed by itself and scaled separately.
    watched.update({Decimal(number.split("e")[0]): number for number in CONSTANTS if "e" in number})
    found: dict[str, list[str]] = {number: [] for number in CONSTANTS}
    for path in sorted(LIBRARY.rglob("*.totum.py")):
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
                for mantissa, exponent in literal.findall(text.replace("_", "")):
                    if (number := watched.get(Decimal(mantissa + exponent))) is not None:
                        found[number].append(location)

    problems = [
        f"{number} belongs once in {owner}; found {locations}"
        for number, owner in CONSTANTS.items()
        if len(locations := found[number]) != 1 or locations[0].rsplit(":", 1)[0] != owner
    ]
    assert not problems, "\n".join(problems)


def test_no_library_unknown_is_named_pi() -> None:
    """The certificate checker refuses a proofs file in which an unknown is named pi while the
    angle pi also appears, and it reads the proofs of a whole partition at once. An unknown named
    pi in one program therefore breaks whichever partition it lands in beside a proof that uses
    the angle, so it is refused here, in every program, before the partitions are drawn."""
    named = [
        f"{path.relative_to(LIBRARY)}:{number}"
        for path in sorted(LIBRARY.rglob("*.totum.py"))
        for number, line in enumerate(path.read_text().splitlines(), 1)
        if re.search(r"""unknown\(\s*["']pi["']""", line)
    ]
    assert not named, f"name the circle constant something other than pi: {named}"
