"""Writes what Totum says about every choice a visitor can make in the hydrogen and orbit scenes.

The front page shows these answers at once, without downloading Python. Run this after changing a
program below: `uv run python site/scripts/scenes.py`. A test checks that nothing is out of date.
"""

import json
from contextlib import chdir, redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory

from totum.checking.checker import check
from totum.cli import main

ANSWERS = Path(__file__).parent.parent / "src/lib/scenes/answers.json"

GLOW = """\
# The hydrogen atom, from the library, with a nucleus of one proton.
hydrogen_atom = use("hydrogen")
atom = use("isotopes").isotope(H, 1)

# The light it gives off when its electron falls from one level to another.
light = hydrogen_atom.wavelength({}, {}, atom)

# Red light has a wavelength between 620 and 750 nanometres.
assert quantity("620 nm") < light < quantity("750 nm"), "this light is not red"
"""

ORBIT = """\
# Orbits, from the library, and the Earth to throw from.
orbits = use("orbits")
earth = orbits.earth

# Thrown sideways, 1000 km above the ground.
start = earth.radius + quantity("1000 km")
speed = quantity("{} km/s")

# At this speed, the far side of the orbit just touches the ground.
slowest = sqrt(2 * earth.pull * earth.radius / (start * (start + earth.radius)))

# Fast enough to miss the ground, and too slow to leave for good.
assert speed > slowest, "it hits the ground"
assert speed < orbits.escape_speed(earth.pull, start), "it never comes back"
"""


def answers() -> dict[str, object]:
    """Each program, and the exact words of the checker for each choice."""
    jumps = [(upper, lower) for upper in range(2, 7) for lower in range(1, upper)]
    glow = {f"{upper} {lower}": GLOW.format(upper, lower) for upper, lower in jumps}
    orbit = {str(speed): ORBIT.format(speed) for speed in range(4, 13)}
    said = {"glow": _ask("glow", glow), "orbit": _ask("orbit", orbit)}
    waves = {
        choice: round(float(check(source).names["light"].value) * 1e9, 1)
        for choice, source in glow.items()
    }
    return {
        "glow": {"program": GLOW, "says": said["glow"], "nanometres": waves},
        "orbit": {"program": ORBIT, "says": said["orbit"]},
    }


def _ask(name: str, sources: dict[str, str]) -> dict[str, str]:
    """Check all the programs with the `totum` command, in one run."""
    output = StringIO()
    with TemporaryDirectory() as folder, chdir(folder):
        files = {}
        for choice, source in sources.items():
            place = choice.replace(" ", "-")
            Path(place).mkdir()
            files[choice] = Path(place, f"{name}.totum.py")
            files[choice].write_text(source, encoding="utf-8")
        with redirect_stdout(output), redirect_stderr(output):
            main([str(file) for file in files.values()])
    lines = output.getvalue().splitlines()
    return {
        choice: "\n".join(
            line.removeprefix(f"{file.parent}/")
            for line in lines
            if line.startswith(f"{file.parent}/")
        )
        for choice, file in files.items()
    }


def text() -> str:
    """The answers, as the file that the site reads."""
    return json.dumps(answers(), indent=2) + "\n"


if __name__ == "__main__":
    ANSWERS.write_text(text(), encoding="utf-8")
