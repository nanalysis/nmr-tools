#!/usr/bin/env python3
# Created by Pablo De Biase (pablodebiase@nanalysis.com)
"""
Convert the FID from a 1D JCAMP-DX (.dx) file into a comma separated values
(.csv) file.

The FID is saved without any processing, next to the .dx file. The new file has
the same name, with .csv added to the end. It has three columns: time (s), real,
imaginary.

To save the processed spectrum instead, use jdx2spec.py.

2D files must be split first, using jdx2Dto1D.sh.
"""

import argparse
import os
import sys


class DxError(ValueError):
    """The .dx file can't be converted. The message explains why."""


def to_floats(values, line_number):
    """
    Convert text from a .dx file into numbers
    :param values: List of strings to convert
    :param line_number: Where the text is in the file, for the error message
    :return: List of numbers
    """
    try:
        return [float(value) for value in values]
    except ValueError as error:
        raise DxError(f'Line {line_number}: {error}') from error


def time_step(delta_x, first_x, factor):
    """
    Get the time between points
    :param delta_x: The value of ##DELTAX, or None if it is not in the file
    :param first_x: The X value of the first point in each line of the real data,
        as a list of (index of the point, X value)
    :param factor: What to multiply the X values by to get seconds
    :return: The time between points, in seconds
    """
    # Use ##DELTAX if possible, since the X values in the data table are too far
    # apart in files from NMReady 3.1.0.x and earlier
    if delta_x:
        return delta_x
    if len(first_x) < 2:
        raise DxError('The time between points is missing (##DELTAX)')
    (index0, x0), (index1, x1) = first_x[:2]
    return (x1 - x0) / (index1 - index0) * factor


def read_fid(filename):
    """
    Read the time domain data from a 1D .dx file

    The real and the imaginary data are in separate tables. The first column is
    the X value of the first point in the line, and the other columns are the
    data points:

        ##DATA TABLE= (X++(R..R)), XYDATA
              0.00000000          45061          41973          38822 ...

    The numbers need to be multiplied by the values from ##FACTOR, which are in
    this order: time, real, imaginary.

    :param filename: The .dx file to read
    :return: Three lists of the same length: the time of each point in seconds,
        the real data, and the imaginary data
    """
    factors = [1.0, 1.0, 1.0]
    delta_x = None
    first_x = []
    real = []
    imag = []
    # The list that the current table is added to. None if not in a table.
    table = None
    with open(filename, encoding='utf-8', errors='replace') as dx:
        for line_number, line in enumerate(dx, start=1):
            if line.startswith('##'):
                # Split '##NAME=value'. Spaces in the name are ignored, so
                # '##DATA TABLE' is the same as '##DATATABLE'.
                name, _, value = line.partition('=')
                name = ''.join(name.split()).upper()
                value = value.strip()
                if name == '##FACTOR':
                    factors = to_floats(value.split(',')[:3], line_number)
                    if len(factors) < 3:
                        raise DxError(
                            f'Line {line_number}: ##FACTOR needs three values'
                        )
                elif name == '##DELTAX':
                    delta_x = to_floats([value], line_number)[0]
                elif name == '##DATATABLE':
                    if value.startswith('(T2++'):
                        raise DxError(
                            'This is a 2D file. Use jdx2Dto1D.sh to split it '
                            'into 1D files first.'
                        )
                    if value.startswith('(X++(R..R))'):
                        table = real
                    elif value.startswith('(X++(I..I))'):
                        table = imag
                    else:
                        table = None
                    if table:
                        raise DxError(
                            f'Line {line_number}: There is more than one FID '
                            'in this file'
                        )
                elif name in ('##END', '##ENDNTUPLES'):
                    break
            elif table is not None and not line.startswith('$$'):
                # Lines that start with '$$' are comments
                values = to_floats(line.split(), line_number)
                if not values:
                    continue
                if table is real:
                    first_x.append((len(real), values[0]))
                table.extend(values[1:])
    if not real:
        raise DxError('No FID found. Is this a 1D .dx file?')
    if len(real) != len(imag):
        raise DxError(
            f'There are {len(real)} real points, but {len(imag)} imaginary '
            'points. The file may be incomplete.'
        )
    start = first_x[0][1] * factors[0]
    step = time_step(delta_x, first_x, factors[0])
    time = [start + i * step for i in range(len(real))]
    real = [y * factors[1] for y in real]
    imag = [y * factors[2] for y in imag]
    return time, real, imag


def save_table(filename, time, real, imag, separator):
    """
    Save the time domain data as a text file, with one line per point
    :param filename: The file to save
    :param time: The time of each point, in seconds
    :param real: The real data
    :param imag: The imaginary data
    :param separator: The text to put between the columns
    """
    with open(filename, 'w', newline='') as output:
        for t, r, i in zip(time, real, imag):
            # The time between points is often less than a millisecond, so the
            # time needs more decimals than the data
            row = (f'{t:.12f}', f'{r:f}', f'{i:f}')
            output.write(separator.join(row) + '\r\n')


def convert(description, extension, separator):
    """
    Convert the file that is given on the command line
    :param description: What to show for --help
    :param extension: What to add to the end of the filename
    :param separator: The text to put between the columns
    """
    parser = argparse.ArgumentParser(
        description=description,
        # Keep the line breaks of the description
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument('filename', help='the 1D .dx file to convert')
    args = parser.parse_args()
    if not os.path.isfile(args.filename):
        parser.error(f'Cannot open file {args.filename}')

    outname = f'{args.filename}{extension}'
    try:
        time, real, imag = read_fid(args.filename)
        save_table(outname, time, real, imag, separator)
    except DxError as error:
        sys.exit(f'Error: Cannot convert {args.filename}: {error}')
    except OSError as error:
        sys.exit(f'Error: {error}')
    print(f'File {outname} saved.')


if __name__ == '__main__':
    convert(__doc__, extension='.csv', separator=',')
