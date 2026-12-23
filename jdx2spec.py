#!/usr/bin/env python3
import sys
import os
import numpy as np
from scipy.fftpack import fft, fftshift
import matplotlib.pyplot as plt


def genplot(x1, y1, x2=[], y2=[], x3=[], y3=[], title=''):
    plt.plot(x1, y1, '-k')
    if len(x2) > 0:
        plt.plot(x2, y2, '-r')
    if len(x3) > 0:
        plt.plot(x3, y3, '-b')
    plt.title(title)
    plt.grid()
    plt.show()
    return


def apodize(amp, dt, factor, delay):
    """
    Apply exponential apodization, mirrored around the group delay
    :param amp: Time domain data
    :param dt: Time between points, in seconds
    :param factor: Exponential apodization factor, in Hz
    :param delay: Group delay of the digital filter, in points
    :return: The apodized data
    """
    shift = int(round(delay))
    idx = np.arange(len(amp)) - shift
    # The digital filter points mirror the points that follow them
    idx = np.where(idx < 0, -idx - 1, idx)
    return amp * np.exp(-np.pi * factor * dt * idx)


def phasecorr(amp, phc0, phc1, pivot, delay):
    """
    Apply phase correction, including the group delay of the digital filter
    :param amp: Frequency domain data
    :param phc0: Zeroth order phase correction, in degrees
    :param phc1: First order phase correction, in degrees
    :param pivot: Offset from the center, as a fraction of the spectral width
    :param delay: Group delay of the digital filter, in points
    :return: The phased data
    """
    n = len(amp)
    fac = 1.0j * np.pi / 180.0
    idx = (np.arange(n) - n // 2) / n
    delay_correction = 360.0 * delay
    zeroth = phc0 - delay_correction * pivot
    first = phc1 - delay_correction
    return amp * np.exp(fac * (zeroth - first * idx))


def zerofill(amp, zeroing):
    return np.append(amp, np.zeros(int(float(len(amp)) * zeroing)))


def process(amp, dt, settings):
    """
    Process time domain data into a spectrum, in the same way as NMRGui
    :param amp: Time domain data
    :param dt: Time between points, in seconds
    :param settings: Settings from readdx()
    :return: The spectrum
    """
    delay = settings['GroupDelay']
    amp = apodize(amp, dt, settings['ApodizationFactor'], delay)
    amp = zerofill(amp, settings['Zeroing'])
    if delay == 0:
        # Halve the first point to prevent a baseline offset. This can't be done
        # if the data starts with digital filter points.
        amp[0] *= 0.5
    return phasecorr(
        fftshift(fft(amp)),
        settings['PhC0'],
        settings['PhC1'],
        settings['Pivot'],
        delay,
    )


def readdx(filename):
    f = open(filename, encoding='utf-8', errors='replace')
    headOn = True
    isReal = True
    real = np.array([])
    imag = np.array([])
    last = None
    delta_x = None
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
                first = tail.translate(str.maketrans('', '', ' ()')).split(',')
            if head == '##LAST':
                last = tail.translate(str.maketrans('', '', ' ()')).split(',')
            if head == '##DELTAX':
                delta_x = float(tail)
            if head == '##DATATABLE':
                headOn = False
            if head == '##.OBSERVEFREQUENCY':
                freq = float(tail.translate(str.maketrans('', '', ' ')))
            if head == '##$PHASECORRECTION':
                phc0, phc1 = map(
                    float, tail.translate(str.maketrans('', '', ' ')).split(',')
                )
            if head == '##$PIVOT':
                pivot = float(tail.strip())
            if head == '##$GRPDLY':
                # This is commented out ('##$$GRPDLY') if the digital filter was
                # already removed. Negative means it is not set.
                delay = max(0.0, float(tail.strip()))
            if head == '##$SPECTRALCENTER':
                spec_center = float(tail.strip())
            if head == '##$SWEEPWIDTH':
                sweep_width = float(tail.strip())
            if head == '##$ZEROING':
                zeroing = float(tail.strip())
            if head == '##$APODIZATION':
                apod = float(tail.strip())
        else:
            if line.strip()[0:2] == '##':
                isReal = False
            else:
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
    if last is not None:
        time = np.linspace(float(first[0]), float(last[0]), len(real))
    elif delta_x is not None:
        # Files from older versions of jdx2Dto1D.sh do not have ##LAST, and
        # their ##FIRST starts with the T1 value instead of the time
        time = np.arange(len(real)) * delta_x
    else:
        raise ValueError(f'No ##LAST or ##DELTAX found in {filename}')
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


def indexToFreq(index, n, sampf, spec_center_hz):
    return index * sampf / (float(n - 1)) - sampf * 0.5 + spec_center_hz


def savecsv(outname, xfreq, freq):
    output = open(outname, 'w')
    if len(xfreq) != len(freq):
        print('Error. Length of vectors does not match')
        return
    for i in range(len(xfreq)):
        output.write(
            '%f,%f,%f\r\n' % (xfreq[i], np.real(freq[i]), np.imag(freq[i]))
        )
    output.close()
    print('File ' + outname + ' saved.')
    return


def main():
    if len(sys.argv) < 2:
        print("Not enough arguments")
        return
    fname = sys.argv[1]
    if not os.path.isfile(fname):
        print("Cannot open file ", fname)
    # 1H
    time, amp, settings = readdx(fname)
    ofreq = settings['Freq']
    spec_center = settings['SpectralCenter']
    spec_center_hz = spec_center * ofreq
    dt = time[1] - time[0]
    freq = process(amp, dt, settings)
    n = len(freq)
    sampf = 1.0 / dt
    lowfreq = indexToFreq(0, n, sampf, spec_center_hz)
    highfreq = indexToFreq(n - 1, n, sampf, spec_center_hz)
    xfreq = np.linspace(lowfreq, highfreq, n)
    outname = fname.strip()
    outname = outname[0 : outname.rfind('.')] + '.csv'
    savecsv(outname, xfreq, freq)
    return


if __name__ == "__main__":
    main()
