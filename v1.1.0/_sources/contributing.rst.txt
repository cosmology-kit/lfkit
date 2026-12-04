.. _contributing:

.. |lfkitlogo| image:: /_static/logos/lfkit_logo.png
   :alt: LFKit logo black
   :width: 50px


|lfkitlogo| Contributing
========================

Contributions in any shape or form are appreciated.
Below are some minimal guidelines to get started.

Development of ``lfkit`` is organised around `the Github repository <https://github.com/cosmology-kit/lfkit>`__.
Contributing usually requires `setting up an account <https://github.com/signup>`__ on Github.
No worries, it is free of charge!

When submitting contributions, please write in clear and correct English using full sentences.
Be concise and avoid unnecessarily formulaic descriptions.

***********************
Submitting bugs or code
***********************

Submitting a bug report or feature request can be done by `opening an issue on Github <https://github.com/cosmology-kit/lfkit/issues/new/choose>`__.
In the case of a bug report please make sure to

- describe the expected behaviour,
- describe the actual behaviour,
- the version(s) of ``lfkit`` that produce the bug,
- any specific environment details.

In the case of a feature request, please make sure to

- describe the feature,
- describe why the feature is useful.

Submitting a code contribution can be done by `opening a pull request on Github <https://github.com/cosmology-kit/lfkit/compare>`__.
In the pull request, please make sure of the following:

- The description of the pull request contains a high-level overview of what is implemented in the contribution.
- The description describes the reason for the addition.
  Specifically, it describes what problem it is supposed to solve.
  If the pull request resolves a bug or implements a feature for which an issue exists, make sure to refer to this.
- The ``lfkit`` workflows complete successfully.
  The workflows will activate when a pull request is created, but can also be run locally on your computer as described below.

***************************
Running ``lfkit`` workflows
***************************

For development, clone the repository and install the development
dependencies::

   git clone https://github.com/cosmology-kit/lfkit.git
   cd lfkit
   python -m pip install -e ".[dev]"

To include the optional PyCCL cosmology backend, install::

   python -m pip install -e ".[dev,ccl]"

LFKit uses Ruff, pytest, Sphinx, and `tox <https://tox.wiki>`__
for development and validation workflows.

=======
Linting
=======

Code must comply with `PEP 8 <https://peps.python.org/pep-0008/>`__
and use `Google-style docstrings
<https://google.github.io/styleguide/pyguide.html#s3.8-comments-and-docstrings>`__.

Run the linting and formatting checks::

   ruff check .
   ruff format --check .

To fix automatically correctable linting issues and format the code::

   ruff check . --fix
   ruff format .

Docstrings should describe the purpose of a function, its arguments,
return values, and relevant exceptions rather than restating its
implementation.

=============
Documentation
=============

Documentation is written in
`reStructuredText <https://docutils.sourceforge.io/rst.html>`__.
API documentation is generated from source code docstrings.

Build the documentation locally with::

   tox -e docs

To run the doctests, build the HTML documentation, and open the
local documentation, use::

   tox -e do

The generated documentation is placed in ``docs/_build``.
New documentation pages must be included in the appropriate
table of contents.

Documentation for the main branch and release tags can be generated
using::

   tox -e docs-releases

Examples should use the public LFKit namespaces and existing
library functionality wherever possible.

Prefer model callables, parameter dictionaries, and built-in
parameter evolution models over unnecessary lambda expressions,
custom wrapper functions, or partial function applications.

Custom callables should be introduced only when they demonstrate
functionality that cannot be expressed using the existing public API.

=======
Testing
=======

Contributions that introduce new functionality must include tests
in the appropriate files in the ``tests`` directory.

Each test function must have a single-line docstring beginning
with ``Tests that`` and ending with a period.

Tests should verify expected results, input validation, and relevant
edge cases.

Run the core test suite::

   python -m pytest

Run a specific test file::

   python -m pytest tests/test_lumfuncs_models_schechter.py

Run the scientific benchmarks::

   python -m pytest -m benchmark -o addopts=""

Run the complete test suite, including scientific benchmarks::

   python -m pytest -o addopts=""

Scientific benchmarks are marked with ``benchmark`` and are excluded
from the default test run.

Benchmarks should compare LFKit calculations against independent
analytical expressions, numerical reference calculations, or
published scientific results.

========
Coverage
========

Generate a coverage report::

   tox -e cov

Run the strict coverage check::

   tox -e cov-strict

======================
Continuous integration
======================

Continuous integration tests LFKit with Python 3.10, 3.11, 3.12,
and 3.13, including an additional configuration with PyCCL.

The local Python 3.12 test environment can be run using::

   tox -e py312
