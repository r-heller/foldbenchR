# Geometry and provenance

The revived Miura implementation follows the closed-form derivation in
`r-heller/folding-in-r`, commit `5f2fee3d81508498b17f86dcd58c07486f4c07ac`,
`R/patterns.R` and `R/folding.R`. That code is MIT, copyright 2026 R. Heller
(`LICENSE-CODE.md` in the book); this package retains the same copyright and
license. The package preserves its own row-major-in-column indexing and public
row/column argument names. No book narrative or empirical results are imported.

For material grid indices i (column) and j (row), the flat coordinates are
`(i*a + (j mod 2)*b*cos(alpha), j*b*sin(alpha))`. Put `phi=theta*alpha` and define:

```
Lx = a*cos(phi)                   H  = a*sin(phi)
dx = b*cos(alpha)/cos(phi)
Ly = b*sqrt(sin(alpha+phi)*sin(alpha-phi))/cos(phi)
V(i,j) = (i*Lx + (j mod 2)*dx, j*Ly, (i mod 2)*H)
```

The two facet side vectors obey `Lx^2+H^2=a^2`, `dx^2+Ly^2=b^2`, and
`Lx*dx=a*b*cos(alpha)`. Their lengths and included angle are therefore fixed.
Opposite sides coincide as vectors, giving planar rigid parallelograms.
The product-of-sines expression avoids subtracting nearly equal cosines.
Samples use the affine map of their own facet, including its staggered boundary.

The test suite checks every pairwise facet distance (including diagonals),
planarity, flat endpoints, and signed creases determined from the opposite
facet's displacement relative to an oriented facet normal. It measures cyclic
sectors and incidence at actual interior vertices for Kawasaki/Maekawa checks;
these necessary vertex conditions alone do not prove rigid foldability.

Context: Schenk and Guest (2013), [Geometry of Miura-folded metamaterials](https://doi.org/10.1073/pnas.1217998110), describes the ideal rigid-panel,
frictionless-hinge model and its Miura folding mode. Its angle notation differs
from this API. The equations above specify this implementation explicitly.

## Open triangular sheets

The open Yoshimura and waterbomb examples use the same circular placement
with different finite cuts. The Yoshimura keeps every row equally long,
with pitch `a` and height `h = b`. The waterbomb alternates corner rows
and shorter rows through cell centres, so `h = b/2`. The latter follows
the topology of `experiments/e2-waterbomb/wb-b.R` in the book. Its default
square cell gives right isosceles triangles. With equal layer heights, the
two patterns share their interior lattice and differ at the boundary.

For a flat vertex write `q = x/a` and `j = y/h`. Let `S` be the width in
pitches, `n_cols + 1/2` for Yoshimura and `n_cols` for waterbomb. Rotate
by twice the half-step per pitch, using radians.

```
beta = theta * 0.9 * min(pi/S, 2*atan2(h, a/2), pi/2)
R = a/(2*sin(beta))            u = 2*beta*(q - S/2)
s = (a/2)*tan(beta/2)          w = sqrt(h^2 - s^2)
V = (a*S/2 + R*sin(u), j*w, R*(cos(u) - 1))
```

At zero use the original coordinates. The implementation uses half angles
to avoid loss of precision near zero. The horizontal chord has length `a`.
The tip of a triangle is offset from the chord midpoint by the sagitta `s`
and the axial rise `w` in perpendicular directions. Both oblique edges have
squared length `(a/2)^2 + s^2 + w^2 = (a/2)^2 + h^2`. Sampling uses affine
interpolation in the triangle so every panel stays planar.

The three strict bounds leave a seam, keep the rise positive and keep each
chord shorter than a semicircle in angular span. The factor 0.9 is a design
margin. At fixed axial position a cross section traverses one strip or a
shared row. Within a triangle it moves parallel to the base chord, tangent
to the circle at the base's middle angle. Each vertex has positive radial
projection onto that middle direction because `beta < pi/2`. Thus polar
angle increases strictly along the section. The segments join in order
and their total angular range is below a full turn. This excludes crossings
on this open, zero-thickness path. A closed seam changes the constraints.

A free sheet may have other motions. These examples select a symmetric
path. For context see [Evans et al. (2015), section 3.5](https://doi.org/10.1098/rsos.150067)
and [Chen et al. (2016)](https://doi.org/10.1098/rspa.2015.0846).
The finite cut, angular bounds and normalisation above specify our model.

## Numerical evaluation and scoring

For Miura near the upper angle limit the sum of the two angles can round near pi.
The implementation evaluates the first sine by its addition formula and
takes the two square roots separately before multiplying. The mathematical
map above is unchanged.

Reconstruction aligns the embedding to the material coordinates by a
similarity transformation. It reports the root mean squared Euclidean
residual in material units without normalising by the spread of the sheet.
For neighbourhood scores, the reference is the flat Euclidean chart.
Ties are resolved by input order. See `score_embedding()` for the rank
penalty and the distinct meaning of overlap.
