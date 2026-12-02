#!/usr/bin/env python3

import sys

input_file = sys.argv[1]

with open(input_file, "r") as f:
    next(f)  # Skip header

    for line in f:
        columns = line.rstrip("\n").split("\t")

        # Escape underscores for LaTeX
        columns = [col.replace("_", r"\_") for col in columns]

        # Join columns and append LaTeX line ending
        print(" & ".join(columns) + r" \\" )
