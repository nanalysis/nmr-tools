import argparse
import warnings
from pathlib import Path
from pprint import pprint

import matplotlib.pyplot as plt

import numpy as np

import nmrglue


# Harmless warnings from nmrglue when it reads Nanalysis 2D files
IGNORED_WARNINGS = [
    # Optional settings that were left empty
    'JCAMP-DX key without value',
    # LDRs that are commented out, if the digital filter was already removed
    r"Bad JCAMP-DX line, can't split key and value correctly:##\$\$",
    # nmrglue does not parse 2D data, load_2d_dx() does it instead
    'no data found either in XYDATA or NTUPLES format',
]


def read_jcampdx(filename):
    """
    Read a .dx file using nmrglue, without the expected warnings
    """
    with warnings.catch_warnings():
        for message in IGNORED_WARNINGS:
            warnings.filterwarnings('ignore', message=message)
        return nmrglue.jcampdx.read(filename)[0]


def load_2d_dx(filename):
    """
    Load a .dx file
    :param filename: Filename to load
    :return: The Jcamp-DX LDRS, 2D time domain data
    """
    ldrs = read_jcampdx(filename)['_datatype_NDNMRFID'][0]
    datatables = ldrs['DATATABLE']
    _, _, real_factor, imag_factor = tuple(
        map(float, ldrs['FACTOR'][0].split(', '))
    )
    rows = []
    row_data = np.array([], dtype=np.complex128)
    for r_i in datatables:
        lines = r_i.splitlines()
        real = 'R..R' in lines[0]
        unscaled = []
        for line in lines[1:]:
            line_data = [int(s) for s in line.split()[1:]]
            unscaled.extend(line_data)
        if real:
            row_data = np.array(unscaled, dtype=np.complex128) * real_factor
        else:
            row_data += (
                np.array(unscaled, dtype=np.complex128) * 1j * imag_factor
            )
            rows.append(row_data)
    del ldrs['DATATABLE']
    return ldrs, np.array(rows)


def plot_p2d(dic, data):
    """
    Plot superimposed pseudo-2D data
    :param dic: nmrglue dictionary
    :param data: Data to plot
    """
    fig, ax = plt.subplots()
    x_values = ppm_axis(dic, data.shape[-1])
    ax.plot(x_values, data.T.real)
    ax.invert_xaxis()
    plt.show()
    return


def dic_value(dic, name, index=0):
    """
    Get a float value from the dictionary
    """
    return float(dic[name][index])


def create_dic(ldrs):
    """
    Create a dictionary to use with nmrglue, from the LDRs
    """
    dic = ldrs
    dic['FDDIMORDER'] = [2]
    sw = dic_value(ldrs, '$SWH')
    dic['FDF2SW'] = sw
    dic['FD2DPHASE'] = 0
    dic['FDF2QUADFLAG'] = 1
    car = 1e6 * (dic_value(ldrs, '$SFO1') - dic_value(ldrs, '$SF'))
    dic['FDF2CAR'] = car
    dic['FDF2OBS'] = dic_value(ldrs, '.OBSERVEFREQUENCY')
    dic['FDF2FTFLAG'] = 0
    return dic


def apodize_mirrored(data, lb, delay):
    """
    Apply exponential apodization, mirrored around the group delay.
    nmrglue does not support mirroring.
    :param data: 2D time domain data
    :param lb: Line broadening, as a fraction of the spectral width
    :param delay: Group delay of the digital filter, in points
    :return: The apodized data
    """
    indices = np.arange(data.shape[-1]) - int(round(delay))
    # The digital filter points mirror the points that follow them
    indices = np.where(indices < 0, -indices - 1, indices)
    return data * np.exp(-np.pi * lb * indices)


def nanalysis_process(dic, data):
    """
    Process Nanalysis pseudo-2D data using nmrglue
    """
    # Group delay of the digital filter, in points. The LDR is commented out if
    # the digital filter was already removed. Negative means it is not set.
    delay = 0
    if '$GRPDLY' in dic:
        delay = max(0, dic_value(dic, '$GRPDLY'))

    base = '$PROCESSINGSETTINGS2DF2'
    try:
        # 3.x software
        expEnabled = dic_value(dic, f'{base}EXPONENTIALAPODIZATIONENABLED')
        expValue = dic_value(dic, f'{base}EXPONENTIALFACTOR')
    except KeyError:
        # Older software
        expEnabled = True
        expValue = dic_value(dic, '$APODIZATION')
    if expEnabled:
        data = apodize_mirrored(data, expValue / dic['FDF2SW'], delay)

    try:
        # 3.x software
        zeroing = dic_value(dic, f'{base}ZEROINGFACTOR')
    except KeyError:
        # Older software
        zeroing = dic_value(dic, '$ZEROING')
    # The zeroing factor is the number of zeros to add, as a multiple of the
    # number of points. (nmrglue's zf argument is the number of doublings.)
    size = round(data.shape[-1] * (1 + zeroing))
    dic, data = nmrglue.pipe_proc.zf(dic, data, size=size)

    if delay == 0:
        # Halve the first point to prevent a baseline offset. This can't be done
        # if the data starts with digital filter points.
        data[..., 0] *= 0.5
    dic, data = nmrglue.pipe_proc.ft(dic, data)

    # Phase correction, including the group delay of the digital filter.
    # Note: $PHC0 and $PHC1 are not used, since they are saved for MNova, which
    #       interprets the phase and pivot values differently.
    ph0, ph1 = map(float, dic['$PHASECORRECTION'][0].split(','))
    # The pivot is relative to the center, as a fraction of the spectral width
    pivot = dic_value(dic, '$PIVOT') if '$PIVOT' in dic else 0
    groupDelayCorrection = delay * 360
    p1 = ph1 - groupDelayCorrection
    # nmrglue applies the first order correction from the first point, instead
    # of from the center.
    p0 = ph0 - pivot * groupDelayCorrection - p1 / 2
    dic, data = nmrglue.pipe_proc.ps(dic, data, p0=p0, p1=p1)
    return dic, data


def ppm_axis(dic, size):
    """
    Get the PPM value of each point in the spectrum, from high to low
    :param dic: nmrglue dictionary
    :param size: Number of points in the spectrum
    :return: The PPM values
    """
    sw = dic_value(dic, '$SW')
    offset = dic_value(dic, '$O1P')
    # The center of the spectrum is at point size // 2, and the points are
    # sw / size apart. This means that the last point is one step before the end.
    return offset - (np.arange(size) - size // 2) * sw / size


def save_fd_csv(original_filename, dic, data):
    """
    Save a .csv file for each row. Processed frequency domain data.
    :param original_filename: The filename that was loaded
    :param dic: nmrglue dictionary
    :param data: Processed data
    """
    x_values = ppm_axis(dic, data.shape[-1])
    for row in range(data.shape[0]):
        filename = Path(original_filename).with_suffix(f'.{row}.csv')
        real_data = data[row].real
        imaginary_data = data[row].imag
        np.savetxt(
            filename,
            np.array([x_values, real_data, imaginary_data]).T,
            fmt='%.12f',
            delimiter=',',
        )
        print(f'Saved {filename}')
    return


def parse_args():
    description = 'Load a pseudo-2D .dx file'
    parser = argparse.ArgumentParser(
        description=description,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument('filename', help='The pseudo-2D .dx file to load')
    parser.add_argument(
        '--debug', action='store_true', help='Print debug information'
    )
    parser.add_argument(
        '--plot', action='store_true', help='Plot pseudo-2D data'
    )
    parser.add_argument(
        '--save-fd-csv',
        action='store_true',
        help='Save frequency domain .csv files',
    )
    return parser.parse_args()


if __name__ == '__main__':
    args = parse_args()
    ldrs_, data_ = load_2d_dx(args.filename)
    if args.debug:
        pprint(ldrs_)
    dic_ = create_dic(ldrs_)
    dic_, data_ = nanalysis_process(dic_, data_)
    if args.plot:
        plot_p2d(dic_, data_)
    if args.save_fd_csv:
        save_fd_csv(args.filename, dic_, data_)
