# nmr-tools
Tools For NMR data processing and analysis

```
jdx2Dto1D.sh  Convert 2D JCAMP-DX into Multiple 1D JCAMP-DX
jdx2csv.py    Convert 1D JCAMP-DX FID to CSV (see below)
jdx2spec.py   Convert 1D JCAMP-DX FID into a processed spectrum in .csv (see below)
jdx2xri.py    Convert 1D JCAMP-DX FID to Time, Real & Imaginary table (see below)
plotspec.py   Plot the FID and the processed spectrum of a 1D JCAMP-DX file (see below)
```

## jdx2csv.py and jdx2xri.py

Save the FID from a 1D `.dx` file as a text file, without any processing. They only need
Python 3, so the virtual environment is not needed.

```
python3 jdx2csv.py filename.dx
python3 jdx2xri.py filename.dx
```

| Script       | Saves             | Columns are separated by |
|--------------|-------------------|--------------------------|
| `jdx2csv.py` | `filename.dx.csv` | Commas                   |
| `jdx2xri.py` | `filename.dx.dat` | Spaces                   |

The new file is saved in the same folder as the `.dx` file, replacing it if it already
exists. It has one line per point, with no header line, and three columns: time (in
seconds, with 12 decimals), real, and imaginary.

`jdx2xri.py` uses the code in `jdx2csv.py`, so keep them in the same folder.

## jdx2spec.py

Loads the FID from a 1D `.dx` file, processes it into a spectrum, and saves the
spectrum as a `.csv` file. It is also meant as an example of how to load and process
Nanalysis data in Python, so the code has comments that explain each step.

Activate the virtual environment first (see [Setup](#setup)), then run:

```
python jdx2spec.py filename.dx
```

This saves `filename.csv` in the same folder as the `.dx` file, replacing it if it
already exists. It has one line per point, with no header line, and three columns:

| Column | Description                    |
|--------|--------------------------------|
| 1      | Frequency, in Hz               |
| 2      | Real part of the spectrum      |
| 3      | Imaginary part of the spectrum |

To convert the frequency to ppm, divide it by the value of `##.OBSERVE FREQUENCY` in
the `.dx` file.

### Processing

The processing is the same as in NMRGui, and uses the settings that are stored in the
`.dx` file:

| Step                 | Settings in the `.dx` file | Description |
|----------------------|----------------------------|-------------|
| 1. Apodization       | `##$APODIZATION`, `##$GRPDLY` | Multiplies the FID by an exponential function, to reduce noise. The factor is in Hz. |
| 2. Zero filling      | `##$ZEROING` | Adds zeros to the end of the FID, to get more points in the spectrum. A value of 1 doubles the number of points. |
| 3. Fourier transform | | Converts the FID (time domain) into a spectrum (frequency domain). |
| 4. Phase correction  | `##$PHASECORRECTION`, `##$PIVOT`, `##$GRPDLY` | Applies the zeroth and first order phase correction, in degrees, and removes the group delay. |

Baseline correction is not applied.

### Group delay

The digital filter in the spectrometer delays the start of the FID by a number of
points, called the group delay. If the `.dx` file has a `##$GRPDLY` value, the data still
contains those points, and they are handled in two of the steps above:

- The apodization function has its maximum at the start of the FID instead of at the
  first point, and is mirrored for the points before it
- The phase correction includes the group delay, as 360 degrees of first order phase
  for each point

If `##$GRPDLY` is missing, or commented out (`##$$GRPDLY`), then there is no group delay
to correct.

### Using it from Python

The functions can also be imported into another script:

```python
from jdx2spec import freqaxis, process, readdx

time, fid, settings = readdx('filename.dx')
dt = time[1] - time[0]
spectrum = process(fid, dt, settings)
hz = freqaxis(len(spectrum), dt, settings)
ppm = hz / settings['Freq']
```

## plotspec.py

Shows what the processing in `jdx2spec.py` does to a 1D `.dx` file, without saving
anything.

```
python plotspec.py filename.dx
```

A window opens with two plots, one above the other:

- **Time domain:** The real part of the FID before processing, with the apodization
  function drawn on top of it. The function is scaled to the height of the FID. If the
  data contains a group delay, the function is mirrored around it, which can be seen by
  zooming in on the start of the FID.
- **Frequency domain:** The real part of the spectrum after all of the processing steps,
  with the frequency in Hz

## 2D files

The Python scripts above only read 1D files. Use `jdx2Dto1D.sh` to split a 2D file
into 1D files first. For pseudo-2D files, there is also
[nanalysis_nmrglue/pseudo2d.py](nanalysis_nmrglue/README.md).

# Setup

```
# Set up the virtual environment:
uv venv venv

# Activate it (needed each time a new terminal is opened):
source venv/bin/activate    # Linux and macOS
venv\Scripts\activate       # Windows

# Install the required packages:
uv pip install -r requirements.txt
```

# Installing pre-commit hooks

```
source venv/bin/activate
pre-commit install
```
