.. |lfkitlogo| image:: /_static/logos/lfkit_logo.png
   :alt: LFKit logo black
   :width: 50px


|lfkitlogo| Installation
========================

LFKit requires Python 3.10 or later.

LFKit can be installed from PyPI. The PyPI distribution name is ``py-lfkit``::

   python -m pip install py-lfkit

LFKit can additionally be installed from source.
To create an editable installation, clone the repository and run::

   git clone https://github.com/cosmology-kit/lfkit.git
   cd lfkit
   python -m pip install -e .

Alternatively, install directly from GitHub with ``pip``::

   python -m pip install git+https://github.com/cosmology-kit/lfkit.git


Development installation
------------------------

For development work, clone the repository and install LFKit in editable mode
with the development dependencies::

   git clone https://github.com/cosmology-kit/lfkit.git
   cd lfkit
   python -m pip install -e ".[dev,viz]"

This allows local changes to the source code to be picked up without
reinstalling the package.

To include tests for both supported cosmology backends, install::

   python -m pip install -e ".[dev,ccl,viz]"

To build the documentation, install::

   python -m pip install -e ".[docs,viz,ccl]"


Optional dependencies
---------------------

LFKit uses Astropy for its default background cosmology calculations.
PyCCL is supported as an optional cosmology backend and is not required
for a standard installation.

To install LFKit with PyCCL support, run::

   python -m pip install "py-lfkit[ccl]"

For plotting and visualization utilities, install::

   python -m pip install "py-lfkit[viz]"

Multiple optional dependency groups can be installed together::

   python -m pip install "py-lfkit[ccl,viz]"
