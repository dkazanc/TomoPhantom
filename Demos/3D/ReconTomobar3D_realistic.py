#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
GPLv3 license (ASTRA toolbox)
Note that the TomoPhantom package is released under Apache License, Version 2.0

* Script to generate 3D analytical phantoms and their projection data using TomoPhantom
* Synthetic flat fields are also genererated and noise incorporated into data
together with normalisation errors. This simulates more challeneging data for
reconstruction.

>>>>> Dependencies (reconstruction): <<<<<
1. ASTRA toolbox >= 2.5 (NVIDIA GPU required)
2. ToMoBAR >= 2026.4
3. CuPy >= 14

@author: Daniil Kazantsev
"""

import timeit
import os
import matplotlib.pyplot as plt
import numpy as np
import tomophantom
from tomophantom import TomoP3D
from tomophantom.qualitymetrics import QualityTools
from tomophantom.flatsgen import synth_flats

print("Building 3D phantom using TomoPhantom software")
tic = timeit.default_timer()
model = 13  # select a model number from the library
N_size = 256  # Define phantom dimensions using a scalar value (cubic phantom)
path = os.path.dirname(tomophantom.__file__)
path_library3D = os.path.join(path, "phantomlib", "Phantom3DLibrary.dat")
# This will generate a N_size x N_size x N_size phantom (3D)
phantom_tm = TomoP3D.Model(model, N_size, path_library3D)
toc = timeit.default_timer()
Run_time = toc - tic
print("Phantom has been built in {} seconds".format(Run_time))

sliceSel = int(0.5 * N_size)
# plt.gray()
plt.figure()
plt.subplot(131)
plt.imshow(phantom_tm[sliceSel, :, :], vmin=0, vmax=1)
plt.title("3D Phantom, axial view")

plt.subplot(132)
plt.imshow(phantom_tm[:, sliceSel, :], vmin=0, vmax=1)
plt.title("3D Phantom, coronal view")

plt.subplot(133)
plt.imshow(phantom_tm[:, :, sliceSel], vmin=0, vmax=1)
plt.title("3D Phantom, sagittal view")
plt.show()

# Projection geometry related parameters:
Horiz_det = int(np.sqrt(2) * N_size)  # detector column count (horizontal)
Vert_det = N_size  # detector row count (vertical) (no reason for it to be > N)
angles_num = int(0.5 * np.pi * N_size)
# angles number
angles = np.linspace(0.0, 179.9, angles_num, dtype="float32")  # in degrees
angles_rad = angles * (np.pi / 180.0)
# %%
print("Building 3D analytical projection data with TomoPhantom")
projData3D_analyt = TomoP3D.ModelSino(
    model, N_size, Horiz_det, Vert_det, angles, path_library3D
)

intens_max_clean = np.max(projData3D_analyt)
sliceSel = (int)(N_size * 0.5)
plt.figure()
plt.subplot(131)
plt.imshow(projData3D_analyt[:, sliceSel, :], vmin=0, vmax=intens_max_clean)
plt.title("2D Projection (analytical)")
plt.subplot(132)
plt.imshow(projData3D_analyt[sliceSel, :, :], vmin=0, vmax=intens_max_clean)
plt.title("Sinogram view")
plt.subplot(133)
plt.imshow(projData3D_analyt[:, :, sliceSel], vmin=0, vmax=intens_max_clean)
plt.title("Tangentogram view")
plt.show()
# %%
print(
    "Simulate synthetic flat fields, add flat field background to the projections and add noise"
)
I0 = 50000
# full-beam photon flux intensity
flatsnum = 20  # the number of the flat fields required

[projData3D_raw, flats_combined3D, speckel_map] = synth_flats(
    projData3D_analyt,
    source_intensity=I0,
    detectors_miscallibration=0.05,
    variations_number=3,
    arguments_Bessel=(1, 25),
    specklesize=2,
    kbar=2,
    jitter_projections=0.0,
    sigmasmooth=3,
    flatsnum=flatsnum,
)
# del projData3D_analyt
plt.figure()
plt.subplot(121)
plt.imshow(projData3D_raw[:, 0, :])
plt.title("2D Projection (before normalisation)")
plt.subplot(122)
plt.imshow(flats_combined3D[:, 0, :])
plt.title("A selected simulated flat-field")
plt.show()
# %%
print("Normalise projections using ToMoBAR software")
from tomobar.preprocessing import normaliser

# normalise the data, the required format is [detectorsX, Projections, detectorsY]
projData3D_norm = np.float32(
    normaliser(
        projData3D_raw,
        flats_combined3D,
        darks=None,
        log=True,
        method="mean",
        axis=1,
    )
)
projData3D_norm *= intens_max_clean

# del projData3D_noisy
sliceSel = (int)(N_size * 0.5)
plt.figure()
plt.subplot(131)
plt.imshow(projData3D_norm[:, sliceSel, :], vmin=0, vmax=intens_max_clean)
plt.title("Normalised 2D Projection (erroneous)")
plt.subplot(132)
plt.imshow(projData3D_norm[sliceSel, :, :], vmin=0, vmax=intens_max_clean)
plt.title("Sinogram view")
plt.subplot(133)
plt.imshow(projData3D_norm[:, :, sliceSel], vmin=0, vmax=intens_max_clean)
plt.title("Tangentogram view")
plt.show()
# %%
from tomobar.reconstruction.direct import DirectReconstructor
from tomobar.geometry import Parallel3DGeometry, Volume3DGeometry

RectoolsDIR = DirectReconstructor(
    projection_geometry=Parallel3DGeometry.tomography(
        angles=angles_rad, detector_shape=(Vert_det, Horiz_det), centre_of_rotation=0.0
    ),
    volume_geometry=Volume3DGeometry(shape=(Vert_det, N_size, N_size)),
    detector_padding=0,
    device_index=0,
)

print("Reconstruction using FBP from tomobar")
recNumerical = RectoolsDIR.FBP(projData3D_norm)  # FBP reconstruction

sliceSel = int(0.5 * N_size)
max_val = 1
# plt.gray()
plt.figure()
plt.subplot(131)
plt.imshow(recNumerical[sliceSel, :, :], vmin=0, vmax=max_val)
plt.title("3D Reconstruction, axial view")

plt.subplot(132)
plt.imshow(recNumerical[:, sliceSel, :], vmin=0, vmax=max_val)
plt.title("3D Reconstruction, coronal view")

plt.subplot(133)
plt.imshow(recNumerical[:, :, sliceSel], vmin=0, vmax=max_val)
plt.title("3D Reconstruction, sagittal view")
plt.show()

# calculate errors
Qtools = QualityTools(phantom_tm, recNumerical)
RMSE = Qtools.rmse()
print("Root Mean Square Error is {}".format(RMSE))
# %%
print("%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%")
print("Reconstructing with FISTA-OS-TV method using tomobar")
print("%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%")
# ! you will need to have CuPy installed to be able to run iterative methods
import cupy as cp
from tomobar.reconstruction.iterative import IterativeReconstructor
from tomobar.options import Regularisation

Rectools = IterativeReconstructor(
    projection_geometry=Parallel3DGeometry.tomography(
        angles=angles_rad, detector_shape=(Vert_det, Horiz_det), centre_of_rotation=0.0
    ),
    volume_geometry=Volume3DGeometry(shape=(Vert_det, N_size, N_size)),
    detector_padding=0,
    device_index=0,
    num_subsets=10,
)

# Configure projections and solver settings:
projections = cp.asarray(projData3D_norm)

lc = Rectools.powermethod()  # calculate Lipschitz constant (run once to initialise)

# algorithm parameters
iterations = 15

tv = Regularisation(
    method="PD_TV", iterations=40, half_precision=True, strength=10
)

RecFISTA_os_reg = Rectools.FISTA(
    projections, iterations=iterations, lipschitz_constant=lc, regularisation=tv
)


RecFISTA_os_reg = cp.asnumpy(RecFISTA_os_reg)
sliceSel = int(0.5 * N_size)
max_val = 1
plt.figure()
plt.subplot(131)
plt.imshow(RecFISTA_os_reg[sliceSel, :, :], vmin=0, vmax=max_val)
plt.title("3D FISTA-TV Reconstruction, axial view")

plt.subplot(132)
plt.imshow(RecFISTA_os_reg[:, sliceSel, :], vmin=0, vmax=max_val)
plt.title("3D FISTA-TV Reconstruction, coronal view")

plt.subplot(133)
plt.imshow(RecFISTA_os_reg[:, :, sliceSel], vmin=0, vmax=max_val)
plt.title("3D FISTA-TV Reconstruction, sagittal view")
plt.show()
# %%

# Release cached ASTRA projector handles.
Rectools.close()
RectoolsDIR.close()
