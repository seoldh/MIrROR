#!/usr/bin/env python3
"""Start MIrROR from a copy of the repository, without installing it."""
import sys

if sys.version_info < (3, 7): # first of all, because very old versions cannot even read the other files
    sys.exit("MIrROR needs Python 3.7 or later, but it was started with Python %s (%s)" % (
             sys.version.split()[0], sys.executable))

from mirror_rrna.cli import main

if __name__ == "__main__":
    main()
