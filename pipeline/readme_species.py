#!/usr/bin/env python3
"""Point a species site's README at the species it actually holds.

  readme_species.py <site dir>

The README ships with every species, so the paragraph naming the species has
to be written per build rather than left as the one the first site had.
"""
import json
import re
import sys

SITE = sys.argv[1]
m = json.load(open(f"{SITE}/data/meta.json"))
name, acc = m["assembly"], ""
if " (" in name:
    name, acc = name.split(" (", 1)
    acc = ", " + acc.rstrip(")")

para = ("This repository covers *%s* (assembly %s%s): %s coding genes, %s "
        "guides, every one scanned against the whole %s Mb genome." % (
            m["species"], name, acc, f'{m["n_genes"]:,}',
            f'{m["n_guides_published"]:,}', f'{m["genome_mb"]:,}'))

p = f"{SITE}/README.md"
s = open(p).read()
s, n = re.subn(r"(?:The first release|This repository) covers \*[^*]+\*"
               r".*?genome\.", para, s, count=1, flags=re.S)
if n != 1:
    sys.exit("README: species paragraph not found in " + p)
s = s.replace("nothing in the site code is specific to *Bicyclus*",
              "nothing in the site code is specific to one species")
open(p, "w").write(s)
print("  " + para.split(":")[0])
