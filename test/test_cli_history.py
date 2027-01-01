#!/usr/bin/env python
"""Tests for doc/_ext/cli_history.py, the version history of the command line.

``doc/_ext/`` is not an importable package, so the module is loaded by file path
as ``test_check_doc_cli`` does.
"""

import importlib.util
from pathlib import Path

import pytest

_SCRIPT = Path(__file__).resolve().parent.parent / "doc" / "_ext" / "cli_history.py"
_spec = importlib.util.spec_from_file_location("cli_history", _SCRIPT)
ch = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ch)

STATE = {"fix": "command", "fix --output": "-o value", "fix --gc": "flag"}
HISTORY = {"0.1": {"arguments": STATE}, "0.2": {}}


def test_committed_history_matches_parser():
    """Fails if an option was changed without recording it; see the message."""
    assert ch.main([]) == 0


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"fix --new": "flag"}, "fix --new: added"),
        ({"call": "command"}, "call: added"),
        ({"fix --gc": None}, "fix --gc: removed"),
        ({"fix --output": "value"}, "fix --output: changed from '-o value' to 'value'"),
    ],
)
def test_unrecorded_change(changes, message):
    """Each kind of change is reported, and --update records it."""
    state = {k: v for k, v in {**STATE, **changes}.items() if v is not None}
    (problem,) = ch.find_problems(HISTORY, state, "0.2")
    assert problem.startswith(message)

    updated = ch.update(HISTORY, state, "0.2")
    assert ch.replay(updated) == state
    remaining = ch.find_problems(updated, state, "0.2")
    if "added" in message:
        assert remaining == []
    else:
        # A person has to describe the change
        (name,) = changes
        assert remaining == [f"{name}: the note that describes the change is empty"]
        updated["0.2"]["notes"][name] = "Described."
        assert ch.find_problems(updated, state, "0.2") == []
        # Another update keeps the note, unless the option changes again
        assert ch.update(updated, state, "0.2") == updated
        again = ch.update(updated, {**state, name: "value+"}, "0.2")
        assert again["0.2"] == {"arguments": {name: "value+"}, "notes": {name: ""}}


def test_reverted_change_is_reported():
    history = {**HISTORY, "0.2": {"arguments": {"fix --new": "flag"}}}
    (problem,) = ch.find_problems(history, STATE, "0.2")
    assert problem == "fix --new: recorded, but equal to the previous release"
    assert ch.find_problems(ch.update(history, STATE, "0.2"), STATE, "0.2") == []


def test_new_version_starts_without_entries():
    """The first development version after a release needs no edit."""
    assert ch.find_problems(HISTORY, STATE, "0.3") == []


@pytest.mark.parametrize(
    "versions", [["0.1", "0.4"], ["0.1", "0.3", "0.2"], ["0.1", "0.10"]]
)
def test_misplaced_section(versions):
    history = {v: HISTORY.get(v, {}) for v in versions}
    (problem,) = ch.find_problems(history, STATE, "0.3")
    assert "not in order, or later than this version" in problem


def test_behavior_of_unknown_command():
    history = {**HISTORY, "0.2": {"behavior": {"fix, fxi": ["Differs."]}}}
    (problem,) = ch.find_problems(history, STATE, "0.2")
    assert problem.startswith("fxi: described in 0.2")


def test_note_without_argument():
    """Such a note is left over when the options of a renamed command are moved."""
    history = {**HISTORY, "0.2": {"notes": {"old --gc": "Described."}}}
    (problem,) = ch.find_problems(history, STATE, "0.2")
    assert problem.startswith("old --gc: described in the notes of 0.2")


def test_empty_history():
    """Every name is reported, instead of none."""
    assert len(ch.find_problems({}, STATE, "0.2")) == len(STATE)


def test_behavior_has_to_be_a_list():
    """A plain string would be rendered as one item per character."""
    history = {**HISTORY, "0.2": {"behavior": {"fix": "Differs."}}}
    assert ch.find_problems(history, STATE, "0.2") == [
        "fix: the value in 0.2 is not a list"
    ]


def test_to_rst():
    history = {
        "0.1": {"arguments": {"fix": "command", "old": "command"}},
        "0.2": {
            "arguments": {
                "fix --new": "-n flag",
                "other": "command",
                "other --x": "flag",
                "new": "command",
            },
            "notes": {"new": "Renamed from ``old``."},
            "behavior": {"fix, other, old": ["Differs."]},
        },
        "0.3": {"arguments": {"fix --new": None}, "notes": {"fix --new": False}},
        "0.4": {"arguments": {"fix --new": "flag"}},
    }
    assert ch.to_rst(history, ("fix",)) == (
        ".. versionchanged:: 0.2\n\n   - Added ``--new``.\n   - Differs.\n\n"
        ".. versionchanged:: 0.4\n\n   Added ``--new``.\n"
    )
    assert ch.to_rst(history, ("other",)) == ".. versionadded:: 0.2\n\n   Differs.\n"
    assert ch.to_rst(history, ("new", "old")) == (
        ".. versionchanged:: 0.2\n\n   - Renamed from ``old``.\n   - Differs.\n"
    )
