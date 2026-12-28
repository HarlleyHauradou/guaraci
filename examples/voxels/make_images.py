#!/usr/bin/env python3
"""Make the images of a small synthetic patient for the voxel examples.

Pure Python (no numpy). Writes, in this folder:
  ct.mha         CT in Hounsfield units, 96 x 64 x 48 voxels of 4 mm (MetaImage)
  labels.nii.gz  organ labels on the same voxels (NIfTI-1):
                 0 air, 1 body, 2 lungs, 3 spine, 4 liver, 5 kidneys
  spect.mha      activity map on 8 mm voxels, registered to the CT (MetaImage):
                 liver 10, kidneys 30, rest of the body 1

The images are in the patient frame (LPS: x to the patient's left, y to the
back, z to the head), centred at x = 0, y = 0, z = -300 mm, as a scanner
would place them.
"""
import gzip
import struct

CENTER = (0.0, 0.0, -300.0)  # mm, patient frame


def organ(x, y, z):
    """Label at a point (mm, relative to CENTER)."""
    def ell(cx, cy, cz, a, b, c):
        return ((x - cx) / a) ** 2 + ((y - cy) / b) ** 2 + ((z - cz) / c) ** 2 <= 1.0

    if (x / 170.0) ** 2 + (y / 110.0) ** 2 > 1.0:
        return 0  # air around the body
    if x * x + (y - 70.0) ** 2 <= 20.0 ** 2:
        return 3  # spine, at the back
    if ell(-80, 0, 50, 50, 60, 70) or ell(80, 0, 50, 50, 60, 70):
        return 2  # lungs, upper half
    if ell(-70, -10, -40, 70, 60, 40):
        return 4  # liver, on the patient's right (−x)
    if ell(-60, 50, -60, 20, 25, 30) or ell(60, 50, -60, 20, 25, 30):
        return 5  # kidneys, at the back
    return 1  # rest of the body


HU = {0: -1000, 1: 40, 2: -750, 3: 700, 4: 60, 5: 35}
ACTIVITY = {0: 0.0, 1: 1.0, 2: 0.0, 3: 0.0, 4: 10.0, 5: 30.0}


def grid(dims, h):
    """Voxel centres (relative to CENTER, mm) in file order, x fastest."""
    off = [-(n - 1) * h / 2.0 for n in dims]
    for k in range(dims[2]):
        for j in range(dims[1]):
            for i in range(dims[0]):
                yield off[0] + i * h, off[1] + j * h, off[2] + k * h


def offset(dims, h):
    """Patient position of the first voxel centre (mm)."""
    return [c - (n - 1) * h / 2.0 for c, n in zip(CENTER, dims)]


def write_mha(path, dims, h, etype, fmt, values):
    o = offset(dims, h)
    header = (
        "ObjectType = Image\nNDims = 3\nBinaryData = True\nBinaryDataByteOrderMSB = False\n"
        "TransformMatrix = 1 0 0 0 1 0 0 0 1\n"
        f"Offset = {o[0]} {o[1]} {o[2]}\nElementSpacing = {h} {h} {h}\n"
        f"DimSize = {dims[0]} {dims[1]} {dims[2]}\nElementType = {etype}\nElementDataFile = LOCAL\n"
    )
    with open(path, "wb") as f:
        f.write(header.encode())
        f.write(struct.pack(f"<{len(values)}{fmt}", *values))


def write_nifti(path, dims, h, values):
    """Unsigned 8-bit NIfTI-1, gzipped; sform from LPS to RAS."""
    o = offset(dims, h)
    hdr = bytearray(352)
    struct.pack_into("<i", hdr, 0, 348)
    struct.pack_into("<8h", hdr, 40, 3, dims[0], dims[1], dims[2], 1, 1, 1, 1)
    struct.pack_into("<hh", hdr, 70, 2, 8)  # uint8
    struct.pack_into("<8f", hdr, 76, 1, h, h, h, 1, 1, 1, 1)
    struct.pack_into("<f", hdr, 108, 352.0)
    struct.pack_into("<f", hdr, 112, 1.0)
    hdr[123] = 2  # mm
    struct.pack_into("<hh", hdr, 252, 0, 1)  # qform 0, sform 1
    struct.pack_into("<4f", hdr, 280, -h, 0, 0, -o[0])
    struct.pack_into("<4f", hdr, 296, 0, -h, 0, -o[1])
    struct.pack_into("<4f", hdr, 312, 0, 0, h, o[2])
    hdr[344:348] = b"n+1\0"
    with gzip.open(path, "wb") as f:
        f.write(bytes(hdr) + bytes(values))


ct_dims, ct_h = (96, 64, 48), 4.0
labels = [organ(x, y, z) for x, y, z in grid(ct_dims, ct_h)]
write_mha("ct.mha", ct_dims, ct_h, "MET_SHORT", "h", [HU[l] for l in labels])
write_nifti("labels.nii.gz", ct_dims, ct_h, labels)

spect_dims, spect_h = (48, 32, 24), 8.0
write_mha(
    "spect.mha",
    spect_dims,
    spect_h,
    "MET_FLOAT",
    "f",
    [ACTIVITY[organ(x, y, z)] for x, y, z in grid(spect_dims, spect_h)],
)
counts = {name: labels.count(l) for l, name in enumerate(["air", "body", "lungs", "spine", "liver", "kidneys"])}
print("wrote ct.mha, labels.nii.gz and spect.mha; voxels per label:", counts)
