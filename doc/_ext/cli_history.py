#!/usr/bin/env python3
"""Keep ``cli_history.json``, the record of what each release changed.

The file holds one section per release, oldest first, with up to three parts.

``arguments`` maps the command and option names that the release added, changed
or removed to a signature, or to null if they were removed. Replaying all
sections must give the command line of this source tree, so an option missing
from the record is an error rather than a gap in the manual. The first section
is the command line of 0.7.11, where the record starts, without the commands
removed in 0.8.0 and with each option under the current name of its command.

``notes`` describes each changed or removed name in a sentence, or is false
where the change makes no difference to users.

``behavior`` lists changes that the command line does not show, under the names
of the commands concerned, separated by commas. Only people can know these, so
only their form is checked.

Run without arguments to check the record, or with ``--update`` to write the
``arguments`` of the version in ``cnvlib/_version.py``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import TYPE_CHECKING

from packaging.version import Version

from cnvlib import __version__
from cnvlib.commands import AP

if TYPE_CHECKING:
    from collections.abc import Iterator

HISTORY_FILE = Path(__file__).with_name("cli_history.json")


def walk_parsers(
    parser: argparse.ArgumentParser, names: tuple[str, ...] = ("",)
) -> Iterator[tuple[tuple[str, ...], argparse.ArgumentParser]]:
    """Yield ``(names, parser)`` for `parser` and every subcommand.

    Deprecated command aliases are registered by assigning an existing parser
    to a second key in the subparser map, so ``genemetrics`` and ``gainloss``
    are one object under two names. Identity, not name, decides what is one
    command: it is yielded once, with its current name first.
    """
    yield names, parser
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            by_parser: dict[argparse.ArgumentParser, list[str]] = {}
            for name, subparser in action.choices.items():
                full_name = f"{names[0]} {name}".strip()
                by_parser.setdefault(subparser, []).append(full_name)
            for subparser, full_names in by_parser.items():
                yield from walk_parsers(subparser, tuple(full_names))


def signature(action: argparse.Action) -> str:
    """Describe what the command line accepts for `action`.

    The type and a default that is not a plain value are left out.
    """
    parts = [s for s in action.option_strings if not s.startswith("--")]
    parts.append("flag" if action.nargs == 0 else f"value{action.nargs or ''}")
    if action.nargs == 0:
        return " ".join(parts)
    if action.required:
        parts.append("required")
    if isinstance(action.default, (str, int, float)):
        parts.append(f"default={action.default}")
    if action.choices:
        parts.append("choices=" + ",".join(sorted(map(str, action.choices))))
    return " ".join(parts)


def parser_state() -> dict[str, str]:
    """Map each command and ``command --option`` to its signature.

    Every long spelling is a key of its own, so a new alias is an addition and a
    renamed option is an addition and a removal. Short spellings are part of the
    signature. Hidden options count as absent. Positional arguments are left
    out, since their names can change without an effect on users.
    """
    state = {}
    for names, parser in walk_parsers(AP):
        if parser is AP:
            continue
        state.update(dict.fromkeys(names, "command"))
        for action in parser._actions:
            if action.dest == "help" or action.help == argparse.SUPPRESS:
                continue
            long = [s for s in action.option_strings if s.startswith("--")]
            for spelling in long or action.option_strings:
                state[f"{names[0]} {spelling}"] = signature(action)
    return state


def replay(history: dict) -> dict[str, str]:
    """Return the command line that the sections of `history` add up to."""
    state = {}
    for section in history.values():
        state.update(section.get("arguments", {}))
    return {name: sig for name, sig in state.items() if sig is not None}


def difference(old: dict[str, str], new: dict[str, str]) -> dict[str, str | None]:
    """Return the entries that turn `old` into `new`, in parser order."""
    return {k: new.get(k) for k in [*new, *old] if old.get(k) != new.get(k)}


def without(history: dict, version: str) -> dict:
    return {v: section for v, section in history.items() if v != version}


def find_problems(history: dict, state: dict[str, str], version: str) -> list[str]:
    """Compare `history` with the command line `state` of `version`."""
    problems = []
    versions = [Version(v) for v in history]
    if versions != sorted(set(versions)) or versions[-1:] > [Version(version)]:
        problems.append("the sections are not in order, or later than this version")

    old = replay(without(history, version))
    expected = difference(old, state)
    section = history.get(version, {})
    recorded, notes = section.get("arguments", {}), section.get("notes", {})
    for name in [*expected, *(n for n in recorded if n not in expected)]:
        if name not in expected:
            problems.append(f"{name}: recorded, but equal to the previous release")
        elif name not in recorded or recorded[name] != expected[name]:
            if name not in old:
                change = "added"
            elif expected[name] is None:
                change = "removed"
            else:
                change = f"changed from '{old[name]}' to '{expected[name]}'"
            problems.append(f"{name}: {change}, but not recorded")
        elif name in old and notes.get(name, "") == "":
            problems.append(f"{name}: the note that describes the change is empty")

    for v, section in history.items():
        problems += [
            f"{name}: described in the notes of {v}, but not in its arguments"
            for name in section.get("notes", {})
            if name not in section.get("arguments", {})
        ]
        for commands, sentences in section.get("behavior", {}).items():
            if not isinstance(sentences, list):
                problems.append(f"{commands}: the value in {v} is not a list")
            problems += [
                f"{command}: described in {v}, but there is no such command"
                for command in commands.split(", ")
                if state.get(command) != "command"
            ]
    return problems


def update(history: dict, state: dict[str, str], version: str) -> dict:
    """Return `history` with the arguments of `version` rewritten.

    A note is kept as long as the signature it describes is the same.
    """
    old = replay(without(history, version))
    section = history.get(version, {})
    recorded, notes = section.get("arguments", {}), section.get("notes", {})
    arguments = difference(old, state)
    kept = {
        name: note
        for name, note in notes.items()
        if name in arguments and recorded.get(name) == arguments[name]
    }
    # Only a change of something that existed needs an explanation
    empty = {name: "" for name in arguments if name in old}
    parts = {**section, "arguments": arguments, "notes": {**empty, **kept}}
    return {**history, version: {name: part for name, part in parts.items() if part}}


def to_rst(history: dict, names: tuple[str, ...]) -> str:
    """Return one directive per release that changed the command called `names`.

    A command that is new in a release has a single entry there, which does not
    list its options.
    """
    directives = []
    start, *releases = history
    present = set(history[start]["arguments"])
    for version in releases:
        section = history[version]
        arguments, notes = section.get("arguments", {}), section.get("notes", {})
        is_new = present.isdisjoint(names)
        own = [k for k in arguments if k in names or k.startswith(f"{names[0]} -")]
        added = [f"``{k.split()[-1]}``" for k in own if k not in present | {*names}]
        sentences = [notes[k] for k in own if notes.get(k)]
        present |= {k for k in arguments if arguments[k] is not None}
        present -= {k for k in arguments if arguments[k] is None}
        if present.isdisjoint(names):
            continue
        if added and not is_new:
            sentences.insert(0, f"Added {', '.join(added)}.")
        for commands, changes in section.get("behavior", {}).items():
            if not {*names}.isdisjoint(commands.split(", ")):
                sentences += changes
        if sentences or is_new:
            bullet = "- " if len(sentences) > 1 else ""
            body = "\n".join(f"   {bullet}{sentence}" for sentence in sentences)
            kind = "versionadded" if is_new else "versionchanged"
            directives.append(f".. {kind}:: {version}\n\n{body}\n")
    return "\n".join(directives)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--update",
        action="store_true",
        help="Write the differences from the last release to the file.",
    )
    args = parser.parse_args(argv)
    version = Version(__version__).base_version
    history, state = json.loads(HISTORY_FILE.read_text()), parser_state()
    if args.update:
        history = update(history, state, version)
        text = json.dumps(history, indent=1, ensure_ascii=False)
        HISTORY_FILE.write_text(text + "\n")
    problems = find_problems(history, state, version)
    if problems:
        print(
            f"{HISTORY_FILE.name} does not match the command line of {version}:",
            *(f"  {problem}" for problem in problems),
            "To record added, changed and removed options, run",
            "    python doc/_ext/cli_history.py --update",
            f'and replace each empty note ("") of version {version} with a sentence',
            "for users, or with false if the change makes no difference to them.",
            sep="\n",
            file=sys.stderr,
        )
        return 1
    print(f"OK: {HISTORY_FILE.name} matches the {len(state)} names in {version}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
