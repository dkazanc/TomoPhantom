.. _ref_installation:

Installation Guide
------------------

TomoPhantom consists of two parts: C-library that is build
as a shared object using Cmake and Ctypes bindings and
pure Python part that can be installed separately.

Bellow, we provide various recipes on how software can be
installed. We recommend to use TomoPhantom in Python as
:ref:`ref_matlab` is not maintained at the moment.

.. _ref_python:

Python
======

Install TomoPhantom as a pre-built conda Python package:
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++

This should be the first choice of quickly installing TomoPhantom in your *new* conda environment:

.. code-block:: console

   $ conda install httomo::tomophantom

One can also install TomoPhantom with the reconstruction tools as dependencies:

.. code-block:: console

   $ conda install -c httomo -c conda-forge tomophantom "tomobar>=2026.4" "astra-toolbox>=2.5" "cupy>=14"

The reconstruction demos and notebooks target the refactored ToMoBAR 2026.4 API
and require an NVIDIA GPU. They are incompatible with ToMoBAR 2026.3 and earlier.
ToMoBAR provides native regularisers; CCPi-Regularisation-Toolkit is not required.

The 2D Fourier examples now use ``FOURIER_INV`` with a single detector row,
replacing the removed Fourier interpolation method. Numerical results can differ
from the older examples. FISTA regularisation scaling has also changed; treat the
demo strengths as starting points and retune them for your data.

The above should work for Linux and Windows, however, the Mac OS users need to build TomoPhantom following this :ref:`ref_installation_condabuild` guide.


The tutorial plots require Matplotlib. To run the notebooks interactively,
install it together with JupyterLab in the same environment:

.. code-block:: console

   $ conda install -c conda-forge matplotlib jupyterlab

Developers environment
+++++++++++++++++++++++

This sets the development environment to work in-place on the **Python part** of code.
It installs the :code:`libtomophantom` library from the `httomo` conda channel. If one needs to build the library first, please see how to
:ref:`ref_libtomophantom`.

.. code-block:: console

   $ conda install httomo::libtomophantom # get the library only
   $ git clone git@github.com/dkazanc/TomoPhantom.git # clone the repo
   $ pip install -e .[dev] # the editable environment
   $ pytests tests/ # all tests should pass

.. _ref_installation_condabuild:

Conda build
+++++++++++

First, one needs to build the :code:`libtomophantom` C-library & :code:`tomophantom` Python package, the recipes for which are in `recipe.yaml`:

.. code-block:: console

   $ git clone git@github.com/dkazanc/TomoPhantom.git # clone the repo
   $ cd TomoPhantom
   $ conda install rattler-build -c conda-forge # install rattler-build
   $ rattler-build build --experimental # build the library
   $ conda install ./output/*/*.conda
   $ pytests tests/ # all tests should pass

.. _ref_libtomophantom:

Install libtomophantom from sources
++++++++++++++++++++++++++++++++++++

With `Cmake <https://cmake.org>`_ one can build the :code:`libtomophantom` library, which is a set of C-modules.
On Unix systems you will need a C compiler (gcc) or a VC compiler on Windows.

The shared library object will be installed into the conda lib location, check it with :code:`echo $CONDA_PREFIX`.

.. code-block:: console

   $ git clone https://github.com/dkazanc/TomoPhantom.git
   $ mkdir build
   $ cd build
   $ cmake ../ -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=$CONDA_PREFIX -DCMAKE_VERBOSE_MAKEFILE:BOOL=ON
   $ cmake --build . # on Windows add a flag --config Release
   $ cmake --install .

The library should be installed in your conda environment. Do :code:`pip install .` to install the Python part.

.. _ref_matlab:

Matlab
======

 In the beginning, TomoPhantom was created mainly for Matlab users with mex-compiled Matlab wrappers.
 After 2018, however, the developers decided to stop supporting Matlab. We believe it still can be
 compiled and installed in Matlab, but its functionality is not guaranteed. We recommend using TomoPhantom in :ref:`ref_python`.
 For Matlab installations, please see the older `versions <https://github.com/dkazanc/TomoPhantom/releases>`_ of TomoPhantom.
