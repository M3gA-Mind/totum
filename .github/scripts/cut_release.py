"""Raises the version, tags it, and starts the Release workflow. Can pick up where a run stopped.

The workflow "Cut a release" runs this. A release is several steps that cannot be undone together:
push the version commit and its tag, then start the Release workflow. A push made with the
workflow's own token starts no CI, so the version commit never has a green run, and a run that
stopped after the push could not simply be started again, since it asks for CI on the last commit
of `main`. So each run first looks at where things stand, and does only what is missing:

* The last commit of `main` is a version commit that this script made: it was already pushed. CI
  must have passed on the commit before it, the version commit may change nothing but the version,
  and the Release workflow runs every check again on the tag before it publishes. Make the tag if
  it is missing, and start the Release workflow if it has no run on the tag yet.
* Anything else: CI must have passed on the last commit of `main`. Raise the version, then
  commit, tag, and push the two together or not at all.

Nothing here bumps twice, moves a tag, or starts a second Release run on one tag. Every command is
run without a shell, so nothing from outside is read as part of one.
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
from dataclasses import dataclass

BUMPS = ("patch", "minor", "major")
BOT_EMAIL = "41898282+github-actions[bot]@users.noreply.github.com"
VERSION_FILES = frozenset({"pyproject.toml", "uv.lock"})
SUBJECT = re.compile(r"Set the version to (\d+\.\d+\.\d+)")


@dataclass(frozen=True)
class Bump:
    """A commit, with what is needed to tell whether this script made it."""

    subject: str
    email: str
    files: frozenset[str]
    version: str
    """The version that `pyproject.toml` has in this commit."""


@dataclass(frozen=True)
class State:
    """Everything that decides what to do, read before anything is changed."""

    bump: str
    head_passed: bool
    """CI passed on the last commit of `main`."""
    last: Bump
    """The last commit of `main`."""
    before_last_passed: bool
    """CI passed on the commit before it."""
    tag_at_last: bool | None
    """None if that version has no tag, else whether the tag is on the last commit."""
    release_runs: int
    """How many runs the Release workflow has on that tag."""


@dataclass(frozen=True)
class Plan:
    """What to do, in order. `refuse` is why nothing can be done."""

    steps: tuple[str, ...] = ()
    refuse: str = ""


def version_commit(commit: Bump) -> str | None:
    """The version that this commit set, if it is exactly what this script makes, else None."""
    found = SUBJECT.fullmatch(commit.subject)
    if (
        found is None
        or commit.email != BOT_EMAIL
        or not commit.files
        or not commit.files <= VERSION_FILES
        or commit.version != found[1]
    ):
        return None
    return found[1]


def plan(state: State) -> Plan:
    """Decide what is left to do. The steps are `bump`, `tag`, `release`, in that order."""
    if state.bump not in BUMPS:
        return Plan(refuse=f"The bump is {state.bump!r}. Use one of: {', '.join(BUMPS)}.")
    version = version_commit(state.last)
    if version is None:
        if not state.head_passed:
            return Plan(
                refuse="CI has not passed on the last commit of main. "
                "Wait for it or fix it, then try again."
            )
        return Plan(steps=("bump", "release"))
    # The last commit is the one this script made, so a run before this one stopped after pushing.
    if not state.before_last_passed:
        return Plan(
            refuse=f"The last commit of main sets the version to {version}, but CI has not passed "
            "on the commit before it. Wait for it or fix it, then try again."
        )
    if state.tag_at_last is False:
        return Plan(
            refuse=f"The tag v{version} exists, but not on the last commit of main. "
            "Look at it by hand: a tag is never moved."
        )
    steps = ("tag",) if state.tag_at_last is None else ()
    if state.release_runs == 0:
        steps += ("release",)
    return Plan(steps=steps)


def run(*command: str) -> str:
    """Run one command, without a shell, and give what it printed. A failure stops the script."""
    done = subprocess.run(command, check=True, capture_output=True, text=True)
    return done.stdout.strip()


def passed(commit: str) -> bool:
    """Whether the CI workflow has a successful run on this commit."""
    count = run(
        *("gh", "run", "list", "--workflow", "ci.yml", "--commit", commit),
        *("--status", "success", "--json", "databaseId", "--jq", "length"),
    )
    return count != "0"


def read_commit(rev: str) -> Bump:
    """Read what tells a version commit from any other."""
    subject, email = run("git", "show", "-s", "--format=%s%n%ce", rev).split("\n")
    files = frozenset(run("git", "diff-tree", "--no-commit-id", "--name-only", "-r", rev).split())
    pyproject = run("git", "show", f"{rev}:pyproject.toml")
    found = re.search(r'^version = "([^"]+)"', pyproject, re.MULTILINE)
    return Bump(subject, email, files, found[1] if found else "")


def tag_commit(tag: str) -> str | None:
    """The commit that a tag on the remote points to, or None if there is no such tag."""
    lines = run("git", "ls-remote", "--tags", "origin", f"refs/tags/{tag}*").splitlines()
    peeled = {line.split("\t")[1]: line.split("\t")[0] for line in lines}
    return peeled.get(f"refs/tags/{tag}^{{}}") or peeled.get(f"refs/tags/{tag}")


def release_runs(tag: str) -> int:
    """How many runs of the Release workflow there are on this tag, whatever they came to."""
    count = run(
        *("gh", "run", "list", "--workflow", "release.yml", "--branch", tag),
        *("--limit", "100", "--json", "databaseId", "--jq", "length"),
    )
    return int(count)


def say(line: str) -> None:
    """Print a line, and put it on the summary of the run."""
    print(line)
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a", encoding="utf-8") as out:
            out.write(line + "\n")


def tag_it(tag: str, version: str) -> None:
    """Make the tag on the last commit and push it."""
    run("git", "tag", "-a", tag, "-m", f"Totum {version}")
    run("git", "push", "origin", f"refs/tags/{tag}")


def main() -> int:
    """Look at where things stand, then do what is missing."""
    bump = os.environ.get("BUMP", "")
    head = run("git", "rev-parse", "HEAD")
    last = read_commit("HEAD")
    done = version_commit(last)
    tag = f"v{done}" if done else ""
    at = tag_commit(tag) if tag else None
    state = State(
        bump=bump,
        head_passed=passed(head) if done is None else False,
        last=last,
        before_last_passed=passed(run("git", "rev-parse", "HEAD^")) if done else False,
        tag_at_last=None if at is None else at == head,
        release_runs=release_runs(tag) if tag and at else 0,
    )
    todo = plan(state)
    if todo.refuse:
        print(todo.refuse, file=sys.stderr)
        return 1
    if "bump" in todo.steps:
        run("uv", "version", "--bump", bump, "--no-sync")
        done = run("uv", "version", "--short")
        tag = f"v{done}"
        run("git", "config", "user.name", "github-actions[bot]")
        run("git", "config", "user.email", BOT_EMAIL)
        run("git", "commit", "-m", f"Set the version to {done}", "--", *sorted(VERSION_FILES))
        run("git", "tag", "-a", tag, "-m", f"Totum {done}")
        # Both or neither. It fails if main has moved on since the checks above.
        run("git", "push", "--atomic", "origin", "HEAD:refs/heads/main", f"refs/tags/{tag}")
    elif "tag" in todo.steps:
        assert done is not None
        run("git", "config", "user.name", "github-actions[bot]")
        run("git", "config", "user.email", BOT_EMAIL)
        tag_it(tag, done)
    if "release" in todo.steps:
        # GitHub starts no workflow for a tag that a workflow pushed, so this has to ask for it.
        run("gh", "workflow", "run", "release.yml", "--ref", tag)
        say(
            f"Cut {tag}. The Release workflow waits for approval before it publishes. "
            "If this run stops, start it again: it picks up where it stopped."
        )
    else:
        say(f"{tag} is already cut, and the Release workflow has run on it. Nothing to do.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
