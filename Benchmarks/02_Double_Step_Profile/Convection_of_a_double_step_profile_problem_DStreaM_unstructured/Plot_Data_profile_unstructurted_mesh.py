# SPDX-License-Identifier: MIT
# Copyright (c) 2025 Kiril St. Shterev
# Reference: https://doi.org/10.3390/math14030389
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

fname = "fi.rC_1.Nx_30.Ny_30.txt"
y0 = 0.8

# read: many of your files have occasional NaN rows -> filter them out
A = np.genfromtxt(fname)
A = A[~np.all(np.isnan(A), axis=1)]
A = A[np.isfinite(A).all(axis=1)]

x   = A[:, 1]
y   = A[:, 2]
phi = A[:, 3]

# If you DO have element connectivity from gmsh, use it here:
# tri = mtri.Triangulation(x, y, triangles=triangles_0based)
# Otherwise Delaunay triangulation from points (OK for convex domains like your rectangle):
tri = mtri.Triangulation(x, y)

interp = mtri.LinearTriInterpolator(tri, phi)

xs = np.linspace(x.min(), x.max(), 600)
ys = np.full_like(xs, y0)

phi_line = np.asarray(interp(xs, ys))
mask = ~np.isnan(phi_line)

plt.figure()
plt.plot(xs[mask], phi_line[mask], linewidth=2)
plt.xlabel("x")
plt.ylabel(r"$\phi(x, y=0.8)$")
plt.grid(True)
plt.show()
 
