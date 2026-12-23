#!/usr/bin/env python3
import sys
import os
import numpy as np
import matplotlib.pyplot as plt

from jdx2spec import indexToFreq
from jdx2spec import process
from jdx2spec import readdx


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
    genplot(xfreq, np.real(freq))
    return


if __name__ == "__main__":
    main()
