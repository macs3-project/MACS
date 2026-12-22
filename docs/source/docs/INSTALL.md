# Install MACS3

MACS3 3.1.1 requires **Python 3.12 or later**. The project tests Python
3.12, 3.13, and 3.14 on Linux and macOS. Windows is not currently supported.

We recommend installing MACS3 in a dedicated virtual environment. The
following commands use `python3`; check that it refers to a supported Python
version on your system:

```bash
python3 --version
python3 -m venv macs3env
source macs3env/bin/activate
```

If you use Conda, activate a Python 3.12-or-later environment instead of
creating a `venv`.

## Install from PyPI

Once MACS3 3.1.1 is available on PyPI, install it in your environment.

```bash
python -m pip install --upgrade pip
python -m pip install "macs3==3.1.1"
macs3 --version
```

To upgrade an older installation to 3.1.1, run the same MACS3 install
command in the environment where MACS3 is installed.

The PyPI release is a source distribution. Installing it may compile MACS3's
Cython extensions, so you need a working C compiler and Python development
headers. On macOS, install the Xcode Command Line Tools. On Linux, install the
compiler toolchain and Python headers provided by your distribution.

## Install from Bioconda

In a Conda environment configured with the `conda-forge` and `bioconda`
channels, install MACS3 3.1.1 once that version is available.

```bash
conda install "macs3==3.1.1"
macs3 --version
```

Bioconda packages may become available after the PyPI release. Check the
[Bioconda MACS3 package](https://bioconda.github.io/recipes/macs3/README.html)
to confirm that version 3.1.1 is available. Use PyPI if Bioconda does not
yet offer 3.1.1.

## Install from source

Once the `v3.1.1` tag is available, clone it with its submodules. Activate
a supported Python environment before installing from the checkout.

```bash
git clone --branch v3.1.1 --recurse-submodules https://github.com/macs3-project/MACS.git
cd MACS
python -m pip install .
macs3 --version
```

If you already have a checkout, fetch and check out `v3.1.1`, then run
`git submodule update --init --recursive` before installing. You can also
run `python -m pip install .` from the local release branch or from an
unpacked `macs3-3.1.1.tar.gz` source distribution.

To build a wheel locally instead, install the build frontend and run:

```bash
python -m pip install build
python -m build --wheel
```

The wheel is written to `dist/`; install it with `python -m pip install`
followed by its filename.

## Dependencies and build requirements

The package installer resolves the runtime dependencies declared in
`pyproject.toml`: NumPy >=1.25, SciPy >=1.12, pandas >=2.0, AnnData >=0.10,
hmmlearn >=0.3.2, and scikit-learn >=1.3. Source builds use Cython >=3.0,
NumPy >=1.25, and setuptools >=80.0. MACS3's Cython extension sources use
the `.py` suffix and are compiled during the build. The `cykhash` package is
**not** a dependency of MACS3 3.1.1.

The `callvar` extension also uses bundled fermi-lite code and the SIMDe
submodule. If you install from a Git checkout, initialize that submodule as
shown above.
