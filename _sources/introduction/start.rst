.. _where_to_start:

Where to start?
===============

Install TomoPhantom and its compiled library using :ref:`ref_installation`.
Then follow the tutorials in this order:

#. :ref:`tutorial_model`: generate an image and analytical projections from a
   library model. This runs on the CPU.
#. :ref:`tutorial_object`: define your own analytical objects. This also runs
   on the CPU.
#. :doc:`../jup_notebooks/model2D`: add noise and compare FBP with Fourier
   inversion using ToMoBAR.
#. :doc:`../jup_notebooks/model3D`: simulate flat fields, normalise projections,
   reconstruct a volume and estimate projection shifts.
#. :doc:`../jup_notebooks/Random2Dphantom_artifacts`: generate random objects,
   simulate artefacts and try TV-regularised FISTA.

The reconstruction notebooks require an NVIDIA GPU, ToMoBAR >=2026.4,
ASTRA >=2.5 and CuPy >=14. They use the refactored ToMoBAR API and are
incompatible with ToMoBAR 2026.3 and earlier. Read the saved outputs without a
GPU, or run the cells in order in a compatible environment.

Use :ref:`ref_glossary` for terminology and :ref:`ref_object_api` for object
parameters. More examples are available in the repository's
`Demos directory <https://github.com/dkazanc/TomoPhantom/tree/master/Demos>`_.
