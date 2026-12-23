#!/usr/bin/env python3
"""
Plot the FID and the spectrum of a 1D JCAMP-DX (.dx) file from a Nanalysis
spectrometer.

Two plots are shown, one above the other:

  Top:    The real part of the time domain data (FID), before processing. The
          apodization function that is applied to it is drawn on top, scaled to
          the height of the FID. It is mirrored around the group delay if the
          data still contains the group delay of the digital filter.
  Bottom: The real part of the frequency domain data (spectrum), after
          apodization, zero filling, Fourier transform, and phase correction.

The processing is the same as in jdx2spec.py, which can be used to save the
spectrum as a .csv file.

2D files must be split first, using jdx2Dto1D.sh.
"""

import argparse
import os

import numpy as np

import matplotlib.pyplot as plt

from jdx2spec import apodization
from jdx2spec import freqaxis
from jdx2spec import process
from jdx2spec import readdx


def genplot(time, amp, window, xfreq, freq, title):
    """
    Plot the time domain data above the frequency domain data
    :param time: The time of each point in the time domain data, in seconds
    :param amp: Time domain data
    :param window: The apodization function
    :param xfreq: The frequency of each point in the spectrum, in Hz
    :param freq: Frequency domain data
    :param title: Title of the figure
    """
    fig, (ax_time, ax_freq) = plt.subplots(
        2, 1, figsize=(10, 8), layout='constrained'
    )
    # File names can contain '$', which would otherwise be shown as a formula
    fig.suptitle(title, parse_math=False)

    # Scale the apodization function to the height of the FID. Otherwise, it would
    # be too small to see.
    scale = np.max(np.abs(amp.real)) / np.max(window)
    ax_time.plot(time, amp.real, color='#257de0', linewidth=1, label='FID')
    ax_time.plot(
        time,
        window * scale,
        color='#f47230',
        linewidth=2,
        label='Apodization function (scaled)',
    )
    ax_time.set_title('Time domain')
    ax_time.set_xlabel('Time (s)')
    ax_time.legend(loc='upper right')

    ax_freq.plot(xfreq, freq.real, color='#257de0', linewidth=1)
    ax_freq.set_title('Frequency domain')
    ax_freq.set_xlabel('Frequency (Hz)')

    for ax in (ax_time, ax_freq):
        ax.set_ylabel('Amplitude')
        ax.grid(alpha=0.3)
        ax.margins(x=0)
    plt.show()


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__,
        # Keep the line breaks of the description
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument('filename', help='the 1D .dx file to plot')
    args = parser.parse_args()
    if not os.path.isfile(args.filename):
        parser.error(f'Cannot open file {args.filename}')
    return args


def main():
    args = parse_args()
    time, amp, settings = readdx(args.filename)
    dt = time[1] - time[0]
    # process() applies this function too. It is only calculated here to plot it.
    window = apodization(
        len(amp), dt, settings['ApodizationFactor'], settings['GroupDelay']
    )
    freq = process(amp, dt, settings)
    xfreq = freqaxis(len(freq), dt, settings)
    genplot(time, amp, window, xfreq, freq, os.path.basename(args.filename))


if __name__ == "__main__":
    main()
