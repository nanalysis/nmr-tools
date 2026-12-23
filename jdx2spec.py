#!/usr/bin/env python3
"""
Convert a 1D JCAMP-DX (.dx) FID from a Nanalysis spectrometer into a spectrum.

The FID is processed in the same way as in NMRGui, using the settings that are
stored in the file:

  1. Exponential apodization, mirrored around the group delay
  2. Zero filling
  3. Fourier transform
  4. Phase correction, including the group delay of the digital filter

The spectrum is saved next to the .dx file, with the same name but ending in
.csv. It has three columns: frequency (Hz), real, imaginary.

2D files must be split first, using jdx2Dto1D.sh.
"""

import argparse
import os

import numpy as np
from scipy.fftpack import fft
from scipy.fftpack import fftshift


def apodization(n, dt, factor, delay):
    """
    Calculate the exponential apodization function, mirrored around the group
    delay

    Multiplying the FID by a decaying exponential reduces the noise at the end
    of the FID, but broadens the peaks. The factor is the amount of broadening.

    The FID does not start at the first point if the data still contains the
    group delay of the digital filter. It starts after that many points, so that
    is where the apodization function needs to have its maximum. The points before
    it are the build-up of the digital filter. They also contain signal, so they
    get the mirror image of the function instead of being left as they are.

    :param n: Number of points in the time domain data
    :param dt: Time between points, in seconds
    :param factor: Exponential apodization factor (line broadening), in Hz
    :param delay: Group delay of the digital filter, in points
    :return: The value to multiply each point by. This is 1 at the start of the
        FID, and gets closer to 0 after that.
    """
    # The group delay may not be a whole number, so use the nearest point
    shift = int(round(delay))
    # Number of points from the start of the FID: ..., -2, -1, 0, 1, 2, ...
    idx = np.arange(n) - shift
    # Mirror the points before the start of the FID: ..., 1, 0, 0, 1, 2, ...
    idx = np.where(idx < 0, -idx - 1, idx)
    return np.exp(-np.pi * factor * dt * idx)


def zerofill(amp, zeroing):
    """
    Add zeros to the end of the time domain data, which adds points to the
    spectrum. This makes the peaks smoother, but does not add information.
    :param amp: Time domain data
    :param zeroing: Number of zeros to add, as a multiple of the number of
        points. For example, 1 doubles the length and 3 makes it 4x as long.
    :return: The zero filled data
    """
    return np.append(amp, np.zeros(int(len(amp) * zeroing)))


def phasecorr(amp, phc0, phc1, pivot, delay):
    """
    Apply phase correction, including the group delay of the digital filter

    A delay in the time domain is the same as a first order phase change in the
    frequency domain: each point of delay adds 360 degrees over the full width of
    the spectrum. The group delay is removed here by undoing that phase change,
    which also works when it is not a whole number of points.

    :param amp: Frequency domain data
    :param phc0: Zeroth order phase correction, in degrees. This is the phase
        correction at the center of the spectrum.
    :param phc1: First order phase correction, in degrees. This is how much the
        phase correction changes over the full width of the spectrum.
    :param pivot: Where the group delay correction is zero, as an offset from the
        center of the spectrum. This is a fraction of the spectral width.
    :param delay: Group delay of the digital filter, in points
    :return: The phased data
    """
    n = len(amp)
    # Position in the spectrum, as a fraction of the spectral width: -0.5 is the
    # lowest frequency, 0 is the center, and 0.5 is the highest frequency
    idx = (np.arange(n) - n // 2) / n
    delay_correction = 360.0 * delay
    # Combine the group delay correction with the phase correction from the file
    zeroth = phc0 - delay_correction * pivot
    first = phc1 - delay_correction
    # Multiplying by exp(i * angle) rotates a complex number by that angle
    radians = 1.0j * np.pi / 180.0
    return amp * np.exp(radians * (zeroth - first * idx))


def process(amp, dt, settings):
    """
    Process time domain data into a spectrum, in the same way as NMRGui
    :param amp: Time domain data
    :param dt: Time between points, in seconds
    :param settings: Settings from readdx()
    :return: The spectrum, as complex numbers. The real part is what is normally
        shown.
    """
    delay = settings['GroupDelay']
    # Apodization and zero filling are done in the time domain
    amp = amp * apodization(len(amp), dt, settings['ApodizationFactor'], delay)
    amp = zerofill(amp, settings['Zeroing'])
    if delay == 0:
        # Halve the first point to prevent a baseline offset. This can't be done
        # if the data starts with digital filter points.
        amp[0] *= 0.5
    # fft() puts zero frequency at the first point, and fftshift() moves it to
    # the center of the spectrum
    freq = fftshift(fft(amp))
    # Phase correction is done in the frequency domain
    return phasecorr(
        freq,
        settings['PhC0'],
        settings['PhC1'],
        settings['Pivot'],
        delay,
    )


def readdx(filename):
    """
    Read the time domain data and the processing settings from a 1D .dx file

    A .dx file is a text file that starts with a header, with lines that look
    like this:

        ##.OBSERVE FREQUENCY=60.00000000000000
        ##$APODIZATION=0.200000

    Names that start with '$' are not defined by the JCAMP-DX standard, so other
    software may not use them in the same way.

    The header is followed by one table for the real data and another for the
    imaginary data. The first column is the X value of the first point in the
    line, and the other columns are the data points:

        ##DATA TABLE= (X++(R..R)), XYDATA
              0.00000000          45061          41973          38822 ...

    The data points are stored as integers. They need to be multiplied by the
    values from ##FACTOR, which are in this order: time, real, imaginary.

    :param filename: The .dx file to read
    :return: The time of each point in seconds, the complex time domain data, and
        a dictionary of settings
    """
    f = open(filename, encoding='utf-8', errors='replace')
    headOn = True
    isReal = True
    real = np.array([])
    imag = np.array([])
    last = None
    delta_x = 0.0
    # These are used for any settings that are not in the file
    freq = 0.0
    phc0 = 0.0
    phc1 = 0.0
    pivot = 0.0
    delay = 0.0
    sweep_width = 0.0
    zeroing = 0.0
    apod = 0.0
    spec_center = 0.0
    for line in f:
        if headOn:
            # Split '##NAME=value' into the name (head) and the value (tail).
            # Spaces and some punctuation in the name are ignored, so
            # '##DATA TABLE' becomes '##DATATABLE'.
            headtail = line.translate(str.maketrans('', '', '\n\r\t')).split(
                '='
            )
            head = headtail[0].translate(str.maketrans('', '', '() -_/\\'))
            tail = ''

            if len(headtail) > 1:
                tail = headtail[1].strip()
            if head == '##FACTOR':
                factor = tail.translate(str.maketrans('', '', ' ()')).split(',')
            if head == '##FIRST':
                # Time, real, and imaginary values of the first point
                first = tail.translate(str.maketrans('', '', ' ()')).split(',')
            if head == '##LAST':
                # Real and imaginary values of the last point, after the time
                # where the data ends
                last = tail.translate(str.maketrans('', '', ' ()')).split(',')
            if head == '##DELTAX':
                # Time between points, in seconds
                delta_x = float(tail)
            if head == '##DATATABLE':
                # This is the end of the header, and the start of the real data
                headOn = False
            if head == '##.OBSERVEFREQUENCY':
                # Frequency of the observed nucleus, in MHz. This is also the
                # number of Hz per ppm.
                freq = float(tail.translate(str.maketrans('', '', ' ')))
            if head == '##$PHASECORRECTION':
                # Zeroth and first order phase correction, in degrees. The file
                # also has $PHC0 and $PHC1, but those use the Bruker convention.
                phc0, phc1 = map(
                    float, tail.translate(str.maketrans('', '', ' ')).split(',')
                )
            if head == '##$PIVOT':
                # The pivot for phase correction, as an offset from the center of
                # the spectrum. This is a fraction of the spectral width.
                pivot = float(tail.strip())
            if head == '##$GRPDLY':
                # Group delay of the digital filter, in points.
                # This is commented out ('##$$GRPDLY') if the digital filter was
                # already removed. Negative means it is not set.
                delay = max(0.0, float(tail.strip()))
            if head == '##$SPECTRALCENTER':
                # Center of the spectrum, in ppm
                spec_center = float(tail.strip())
            if head == '##$SWEEPWIDTH':
                sweep_width = float(tail.strip())
            if head == '##$ZEROING':
                # Number of zeros to add, as a multiple of the number of points
                zeroing = float(tail.strip())
            if head == '##$APODIZATION':
                # Exponential apodization factor, in Hz
                apod = float(tail.strip())
        else:
            if line.strip()[0:2] == '##':
                # This is the end of the real data. The imaginary data is next.
                isReal = False
            else:
                # Skip the first column (the X value), and scale the data points
                if isReal:
                    real = np.append(
                        real,
                        np.array(line.split()[1:], dtype=float)
                        * float(factor[1]),
                    )
                else:
                    imag = np.append(
                        imag,
                        np.array(line.split()[1:], dtype=float)
                        * float(factor[2]),
                    )
    f.close()
    if delta_x:
        time = np.arange(len(real)) * delta_x
    elif last is not None:
        # The time in ##LAST is one step after the last point, so it is not
        # included in the time values
        time = np.linspace(
            float(first[0]), float(last[0]), len(real), endpoint=False
        )
    else:
        raise ValueError(f'No ##DELTAX or ##LAST found in {filename}')
    # The receiver measures two signals that are 90 degrees apart. Combining them
    # into complex numbers makes it possible to tell positive and negative
    # frequencies apart.
    amp = real + 1.0j * imag
    settings = {}
    settings['PhC0'] = phc0
    settings['PhC1'] = phc1
    settings['Pivot'] = pivot
    settings['GroupDelay'] = delay
    settings['Freq'] = freq
    settings['SweepWidth'] = sweep_width
    settings['Zeroing'] = zeroing
    settings['ApodizationFactor'] = apod
    settings['SpectralCenter'] = spec_center
    return time, amp, settings


def freqaxis(n, dt, settings):
    """
    Calculate the frequency of each point in the spectrum
    :param n: Number of points in the spectrum
    :param dt: Time between points in the time domain data, in seconds
    :param settings: Settings from readdx()
    :return: The frequencies, in Hz. Divide by settings['Freq'] to get ppm.
    """
    # The time between points determines the width of the spectrum
    width = 1.0 / dt
    # Convert the center from ppm to Hz
    center = settings['SpectralCenter'] * settings['Freq']
    # The center of the spectrum is at point n // 2, because of fftshift(). The
    # points are width / n apart, so the last point is one step before the end.
    return center + (np.arange(n) - n // 2) * width / n


def savecsv(outname, xfreq, freq):
    """
    Save a spectrum as a .csv file
    :param outname: The file to save
    :param xfreq: The frequency of each point, in Hz
    :param freq: The spectrum, as complex numbers
    """
    if len(xfreq) != len(freq):
        print('Error. Length of vectors does not match')
        return
    with open(outname, 'w', newline='') as output:
        for x, y in zip(xfreq, freq):
            output.write(f'{x:f},{y.real:f},{y.imag:f}\r\n')
    print(f'File {outname} saved.')


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__,
        # Keep the line breaks of the description
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument('filename', help='the 1D .dx file to convert')
    args = parser.parse_args()
    if not os.path.isfile(args.filename):
        parser.error(f'Cannot open file {args.filename}')
    return args


def main():
    args = parse_args()
    # Load the time domain data
    time, amp, settings = readdx(args.filename)
    dt = time[1] - time[0]
    # Process it into a spectrum
    freq = process(amp, dt, settings)
    xfreq = freqaxis(len(freq), dt, settings)
    # Save the spectrum
    savecsv(f'{os.path.splitext(args.filename)[0]}.csv', xfreq, freq)


if __name__ == "__main__":
    main()
