# nmr-tools
Tools For NMR data processing and analysis

```
jdx2Dto1D.sh  Convert 2D JCAMP-DX into Multiple 1D JCAMP-DX
jdx2csv.py    Convert 1D JCAMP-DX FID to CSV 
jdx2spec.py   Convert 1D JCAMP-DX FID into an Spectrum in .csv with real and imaginary part applying apodization, zero filling, and phase correction (including the group delay)
jdx2xri.py    Convert JDX FID to Time, Real & Imaginary table
plotspec.py   Read a 1D JCAMP-DX FID and plots a spectrum with the same processing as jdx2spec.py
```

# Setup

```
# Set up the virtual environment:
uv venv venv
uv pip install -r requirements.txt
```

# Installing pre-commit hooks

```
source venv/bin/activate
pre-commit install
```
