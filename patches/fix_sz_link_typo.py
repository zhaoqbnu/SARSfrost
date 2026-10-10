#!/usr/bin/env python3
"""Fix a one-line upstream typo in Bifrost v1.0.6/v1.0.6.1's DataStorage copy
constructor: `o.sz_link[i]` should be `o.unitig_cs_link[i]` (sz_link is a local
variable in that function, not a member of `o`). Without this fix, any code
path that triggers DataStorage's copy constructor fails to compile.

This bug is specific to that narrow version range -- later releases (>=
v1.0.6.2, which also bumped the color-file format) don't have it, so this is
a no-op there. Safe to run on any version: it only touches the line if the
exact buggy text is present.
"""

import sys

NEEDLE = "o.sz_link[i].load()"
REPLACEMENT = "o.unitig_cs_link[i].load()"


def main(path):
    with open(path) as f:
        content = f.read()

    if NEEDLE not in content:
        return 0  # not present in this version -- nothing to do

    content = content.replace(NEEDLE, REPLACEMENT)

    with open(path, "w") as f:
        f.write(content)

    return 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("usage: fix_sz_link_typo.py <path-to-DataStorage.tcc>", file=sys.stderr)
        sys.exit(2)
    sys.exit(main(sys.argv[1]))
