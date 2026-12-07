.. _tutorial_model:

Build a phantom from a library model
====================================

A model stores a collection of analytical objects in a library file. This
example generates both an image and its analytical sinogram from model 4.
TomoPhantom and its compiled library are required; this tutorial runs on the
CPU and does not require ToMoBAR or a GPU. See :ref:`ref_installation` first.

Generate the image
------------------

Locate the library relative to the installed package rather than the current
working directory. Model numbers refer to entries in that file; see
:ref:`howto_libraries` for the available libraries and how to edit them.

.. code-block:: python

    from pathlib import Path
    import matplotlib.pyplot as plt
    import numpy as np
    import tomophantom
    from tomophantom import TomoP2D

    model = 4
    N_size = 128
    library = Path(tomophantom.__file__).parent / "phantomlib" / "Phantom2DLibrary.dat"
    phantom = TomoP2D.Model(model, N_size, str(library))
    assert phantom.shape == (N_size, N_size)

    plt.imshow(phantom, cmap="gray", vmin=0, vmax=1)
    plt.title("Library model 4")
    plt.colorbar()
    plt.show()

Generate the analytical sinogram
--------------------------------

Continue in the same Python session. TomoPhantom accepts angles in degrees;
``endpoint=False`` avoids duplicating the parallel-beam view at 180 degrees.
The detector width covers the image diagonal. The returned sinogram is ordered
as ``(views, detector_columns)``.

.. code-block:: python

    view_count = int(np.pi * N_size / 2)
    angles = np.linspace(0, 180, view_count, endpoint=False, dtype=np.float32)
    detector_width = int(np.ceil(np.sqrt(2) * N_size))
    sinogram = TomoP2D.ModelSino(
        model, N_size, detector_width, angles, str(library)
    )
    assert sinogram.shape == (view_count, detector_width)

    plt.imshow(sinogram, cmap="gray", aspect="auto")
    plt.xlabel("Detector column")
    plt.ylabel("View index")
    plt.title("Analytical sinogram")
    plt.colorbar()
    plt.show()

The sinogram is calculated from the analytical objects, rather than by
projecting the sampled image. These two discretisations need not agree exactly.
For a phantom defined directly in Python, continue with :ref:`tutorial_object`.
For noise simulation and GPU reconstruction with ToMoBAR 2026.4, use the
:doc:`2D notebook <../jup_notebooks/model2D>`; for volumes and alignment, use the
:doc:`3D notebook <../jup_notebooks/model3D>`.
