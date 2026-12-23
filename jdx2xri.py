#!/usr/bin/env python3
"""
Convert the FID from a 1D JCAMP-DX (.dx) file into a table of time, real, and
imaginary values (X, R, I).

The FID is saved without any processing, next to the .dx file. The new file has
the same name, with .dat added to the end. It has three columns, separated by
spaces: time (s), real, imaginary.

This is the same as jdx2csv.py, except that the columns are separated by spaces
instead of commas.

2D files must be split first, using jdx2Dto1D.sh.
"""

from jdx2csv import convert

if __name__ == '__main__':
    convert(__doc__, extension='.dat', separator=' ')
