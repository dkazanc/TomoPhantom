.. _tutorial_object:

Build a phantom from custom objects
===================================

Define analytical objects directly in Python when you need to control their
positions, sizes and intensities without editing a library file. This tutorial
runs on the CPU with TomoPhantom and its compiled library; no GPU is required.

Define and combine objects
--------------------------

Pass a dictionary for one object or a list of dictionaries for several objects.
Use the ``Objects2D`` enum for object types. Intensities add where objects overlap;
a negative intensity subtracts an object. Positions and sizes use TomoPhantom's
normalised coordinates, while ``phi`` is an angle in degrees. See
:ref:`ref_object_2d` for the parameter conventions.

.. code-block:: python

    import matplotlib.pyplot as plt
    import numpy as np
    from tomophantom import TomoP2D
    from tomophantom.TomoP2D import Objects2D

    N_size = 128
    objects = [
        {
            "Obj": Objects2D.GAUSSIAN,
            "C0": 1.0,
            "x0": 0.25,
            "y0": -0.3,
            "a": 0.15,
            "b": 0.3,
            "phi": -30.0,
        },
        {
            "Obj": Objects2D.RECTANGLE,
            "C0": 1.0,
            "x0": -0.2,
            "y0": 0.2,
            "a": 0.25,
            "b": 0.4,
            "phi": 60.0,
        },
    ]
    phantom = TomoP2D.Object(N_size, objects)
    assert phantom.shape == (N_size, N_size)

    plt.imshow(phantom, cmap="gray")
    plt.title("Gaussian and rectangle")
    plt.colorbar()
    plt.show()

Project the same objects
------------------------

Continue in the same session, passing the same object list to ``ObjectSino``.
Angles are in degrees and the output axes are ``(views, detector_columns)``.

.. code-block:: python

    view_count = int(np.pi * N_size / 2)
    angles = np.linspace(0, 180, view_count, endpoint=False, dtype=np.float32)
    detector_width = int(np.ceil(np.sqrt(2) * N_size))
    sinogram = TomoP2D.ObjectSino(N_size, detector_width, angles, objects)
    assert sinogram.shape == (view_count, detector_width)

    plt.imshow(sinogram, cmap="gray", aspect="auto")
    plt.xlabel("Detector column")
    plt.ylabel("View index")
    plt.title("Analytical object sinogram")
    plt.colorbar()
    plt.show()

``ObjectSino`` projects the analytical definitions; it does not take the sampled
``phantom`` array as input. Change an object parameter and regenerate both arrays
to keep the image and projections consistent.

Continue with the :doc:`random-phantom notebook
<../jup_notebooks/Random2Dphantom_artifacts>` to generate many objects, add
artefacts and compare reconstructions. For 3D object parameters, see
:ref:`ref_object_3d` and :ref:`ref_object_api_python3d`.
