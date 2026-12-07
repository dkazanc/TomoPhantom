# Reconstruction requires ToMoBAR >= 2026.4, ASTRA >= 2.5 and an NVIDIA GPU.
import timeit
import os
import matplotlib.pyplot as plt
import numpy as np
import tomophantom
from tomophantom import TomoP3D

print("Building 3D phantom using TomoPhantom software")
tic = timeit.default_timer()
model = 13  # select a model number from the library
N_size = 128  # Define phantom dimensions using a scalar value (cubic phantom)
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
Horiz_det = int(2 * N_size)  # detector column count (horizontal)
Vert_det = N_size  # detector row count (vertical) (no reason for it to be > N)
angles_num = int(0.5 * np.pi * N_size)  # angles number
angles = np.linspace(0.0, 179.9, angles_num, dtype="float32")  # in degrees
angles_rad = angles * (np.pi / 180.0)


# %%
print("Building 3D analytical projection data with TomoPhantom")
projData3D_analyt = TomoP3D.ModelSino(
    model, N_size, Horiz_det, Vert_det, angles, path_library3D
)

intens_max = 70
sliceSel = int(0.5 * N_size)
plt.figure()
plt.subplot(131)
plt.imshow(projData3D_analyt[:, sliceSel, :], vmin=0, vmax=intens_max)
plt.title("2D Projection (analytical)")
plt.subplot(132)
plt.imshow(projData3D_analyt[sliceSel, :, :], vmin=0, vmax=intens_max)
plt.title("Sinogram view")
plt.subplot(133)
plt.imshow(projData3D_analyt[:, :, sliceSel], vmin=0, vmax=intens_max)
plt.title("Tangentogram view")
plt.show()
# %%
print("Adding noise to projection data")
from tomophantom.artefacts import artefacts_mix

# forming dictionaries with artifact types
_noise_ = {
    "noise_type": "Poisson",
    "noise_amplitude": 10000,  # noise amplitude
    "noise_seed": 0,
}

_datashifts_ = {"datashifts_maxamplitude_subpixel": 3.5}  # subpixel misalignment

[prj, shifts_exact] = artefacts_mix(projData3D_analyt, **_noise_, **_datashifts_)

intens_max = 70
sliceSel = int(0.5 * N_size)
plt.figure()
plt.subplot(131)
plt.imshow(prj[:, sliceSel, :], vmin=0, vmax=intens_max)
plt.title("2D Projection shifted (analytical)")
plt.subplot(132)
plt.imshow(prj[sliceSel, :, :], vmin=0, vmax=intens_max)
plt.title("Sinogram shifted view")
plt.subplot(133)
plt.imshow(prj[:, :, sliceSel], vmin=0, vmax=intens_max)
plt.title("Tangentogram shifted view")
plt.show()
# %%
# scale the data first
scl = max(abs(prj.max()), abs(prj.min()))
prj /= scl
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

recon_nocorr = RectoolsDIR.FBP(prj)

sliceSel = int(0.5 * N_size)
plt.figure()
plt.subplot(131)
plt.imshow(recon_nocorr[sliceSel, :, :])
plt.title("3D Recon no correction, axial view")

plt.subplot(132)
plt.imshow(recon_nocorr[:, sliceSel, :])
plt.title("3D Recon no correction, coronal view")

plt.subplot(133)
plt.imshow(recon_nocorr[:, :, sliceSel])
plt.title("3D Recon no correction, sagittal view")
plt.show()

# %%
# perform reconstruction with EXACT shifts

RectoolsDIR.close()
RectoolsDIR = DirectReconstructor(
    projection_geometry=Parallel3DGeometry.tomography(
        angles=angles_rad,
        detector_shape=(Vert_det, Horiz_det),
        centre_of_rotation=0.0,
        detector_shifts=-shifts_exact,
    ),
    volume_geometry=Volume3DGeometry(shape=(Vert_det, N_size, N_size)),
    detector_padding=0,
    device_index=0,
)

FBPrec_exact = RectoolsDIR.FBP(prj)

sliceSel = int(0.5 * N_size)
plt.figure()
plt.subplot(131)
plt.imshow(FBPrec_exact[sliceSel, :, :])
plt.title("3D exact Recon, axial view")

plt.subplot(132)
plt.imshow(FBPrec_exact[:, sliceSel, :])
plt.title("3D exact Recon, coronal view")

plt.subplot(133)
plt.imshow(FBPrec_exact[:, :, sliceSel])
plt.title("3D exact Recon, sagittal view")
plt.show()
# %%
# Estimate detector shifts with ToMoBAR's reconstruction/reprojection alignment.
# Start from centred geometry; the exact simulated shifts are not supplied.
import cupy as cp
from tomobar.reconstruction.iterative import IterativeReconstructor

RectoolsDIR.close()
with IterativeReconstructor(
    projection_geometry=Parallel3DGeometry.tomography(
        angles=angles_rad,
        detector_shape=(Vert_det, Horiz_det),
    ),
    volume_geometry=Volume3DGeometry(shape=(Vert_det, N_size, N_size)),
    device_index=0,
) as alignment_rec:
    alignment = alignment_rec.align(
        prj,
        iterations=20,  # Maximum number of alignment cycles.
        reconstruction_method="SIRT",
        reconstruction_iterations=10,  # SIRT updates per alignment cycle.
        final_reconstruction_iterations=50,
        upsample_factor=10,  # Registration precision of 0.1 detector pixels.
        registration_backend="skimage",
        taper=False,
        relaxation=0.8,
        max_shift=5.0,
        tolerance=0.05,
        recon_mask_radius=None,
    )
    recon = cp.asnumpy(alignment.image)
    # Absolute detector offsets (horizontal, vertical), opposite to image motion.
    # The default alignment reference preserves the mean starting shift.
    shifts_estimated = alignment.shifts

print("Alignment cycles:", len(alignment.convergence))
print("Converged:", alignment.converged)
print("Initial relative reprojection error:", alignment.residuals[0])
print("Final relative reprojection error:", alignment.residuals[-1])

sliceSel = int(0.5 * N_size)
plt.figure()
plt.subplot(131)
plt.imshow(recon[sliceSel, :, :])
plt.title("3D estimated Recon, axial view")

plt.subplot(132)
plt.imshow(recon[:, sliceSel, :])
plt.title("3D estimated Recon, coronal view")

plt.subplot(133)
plt.imshow(recon[:, :, sliceSel])
plt.title("3D estimated Recon, sagittal view")
plt.show()
# %%
# scale back the data
prj *= scl
# %%
