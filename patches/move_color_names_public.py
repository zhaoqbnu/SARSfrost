#!/usr/bin/env python3
"""Move DataStorage::color_names from private to public in a Bifrost checkout.

SARSfrost needs public access to DataStorage's color_names field (Bifrost's own
ColoredCDBG::getColorNames() already relies on this access from within Bifrost
itself, via a direct field read rather than a getter). Different Bifrost
releases spell the field's type differently ("vector<string>" vs
"std::vector<std::string>"), which breaks a plain unified diff across
versions, so this script relocates the line by pattern instead of by exact
text, using the also-public getNbColors() accessor (stable across versions)
as the insertion anchor.

Idempotent: running it again on an already-patched file is a silent no-op.
"""

import re
import sys

FIELD_RE = re.compile(r"^\s*(std::)?vector<\s*(std::)?string\s*>\s+color_names;\s*$")
GETTER_RE = re.compile(r"getNbColors\(\)\s*const\s*\{\s*return\s*color_names\.size\(\);\s*\}")


def main(path):
    with open(path) as f:
        lines = f.readlines()

    field_idx = next((i for i, l in enumerate(lines) if FIELD_RE.match(l)), None)
    getter_idx = next((i for i, l in enumerate(lines) if GETTER_RE.search(l)), None)

    if getter_idx is None:
        print(f"move_color_names_public.py: could not locate the getNbColors() anchor in {path}", file=sys.stderr)
        return 1

    if field_idx is None:
        # Not found where private fields normally live: either already moved
        # right after the getter (already patched), or the field itself is
        # spelled differently than expected.
        already_next = getter_idx + 1 < len(lines) and FIELD_RE.match(lines[getter_idx + 1].lstrip("\n"))
        if already_next:
            return 0
        print(f"move_color_names_public.py: could not locate the color_names field in {path}", file=sys.stderr)
        return 1

    if field_idx == getter_idx + 1:
        return 0  # already patched

    field_line = lines.pop(field_idx)
    if field_idx < getter_idx:
        getter_idx -= 1

    if not field_line.endswith("\n"):
        field_line += "\n"

    lines.insert(getter_idx + 1, field_line)

    with open(path, "w") as f:
        f.writelines(lines)

    return 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("usage: move_color_names_public.py <path-to-DataStorage.hpp>", file=sys.stderr)
        sys.exit(2)
    sys.exit(main(sys.argv[1]))
