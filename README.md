ThinPlateSplines.jl
--------

This small module implements [thin-plate splines](https://en.wikipedia.org/wiki/Thin_plate_spline) for Julia. Thin-plate splines are a very useful technique for representing smooth, continuous deformations in 2, 3, or N-dimensional space. They are often used in data interpolation, shape matching, and geometric design. Thin-plate splines allow you to specify a deformation on the entire space by specifying a set of 'control points' - their original and deformed positions. You can then 'extrapolate' the resulting deformation to the rest of the space, in a way that minimizes the bending energy over the entire space.

In this module, deformations are represented using the `ThinPlateSpline` type. Three functions are exposed:

1. `tps_solve`, which takes as input a set of control points and deformed control points, and a stiffness coefficient, and produces a deformation. 
2. `tps_deform`, which takes as input as set of points and a deformation, and deforms the points according to the deformation.
3. `tps_energy`, a utility function which returns the bending energy of a thin-plate spline. This function is useful when you want to compare different deformations to each other.

#### Example usage
Consider the following points (vertices of a triangle in 2D):

```julia
x1 = [0.0 1.0 
      1.0 0.0
      1.0 1.0]
```

And consider deforming them slightly:

```julia
x2 = [0.0 1.0
      1.1 0.0
      1.2 1.5]
```

Now calculate the TPS associated with this deformation (setting the stiffness coefficient to 1.0):

```julia
tps = tps_solve(x1,x2,1.0)
```

And deform another set of points using this deformation (note that one of the points is the same, and will be deformed in the same way):

```julia
x = [1.0 0.0
     2.0 2.0]
tps_deform(x,tps)
```

The output should be something like:
```
 1.1  5.55112e-17
 2.5  3.5
```

We can also calculate the bending energy of this deformation:

```
tps_energy(tps)
```

The result should be 0, which indicates that it is a fully affine transform.

#### Transforming lines/curves

How about a more general example? How about deforming *continuous lines*, not just points? `tps_deform` is general enough to be able to do that, without having to actually discretize the line as a lot of points. We can represent lines parametrically using linear functions of some variable `t`, with the [TaylorSeries](https://github.com/JuliaDiff/TaylorSeries.jl) package. For example, let's represent the line in the plane given by `x(t) = 2 + t, y(t) = 1 + t/2`:
```julia
using TaylorSeries
t = Taylor1([0,1],15)
line = [2 + t, 1 + 0.5*t]'
```

We can deform this line just as we can with points:
```julia
deformed_line = tps_deform(line, tps)
```

This will look something like: [`2.4 + 1.25 t + O(t¹⁶)`,  `2.0 + 1.25 t + O(t¹⁶)`]. In this case, since the transform is fully affine, the result is also a straight line, and so no terms higher than `t` exist. In general tps transforms, higher-order terms may exist. For instance:

```julia
x1 = [0.0 1.0
      1.0 0.0
      1.0 1.0
      1.0 2.0]
x2 = [0.0 1.0
      1.1 0.1
      1.2 1.5
      1.3 2.0]
tps_deform(line,tps_solve(x1,x2,1.0))
```

Gives a more complicated curve, with `y(t) = 1.472 + 0.603 t - 0.009 t² + ...`. Note that this general idea can be extended to planes in 3D (or, indeed, higher-order dimensions) or even deformation of general geometric objects like spheres, etc.

#### GeometryBasics.jl points

If [GeometryBasics.jl](https://github.com/JuliaGeometry/GeometryBasics.jl) is loaded alongside ThinPlateSplines.jl (Julia 1.9 or later), `tps_solve` and `tps_deform` also accept an `AbstractVector` of `GeometryBasics.Point`s instead of a matrix. This is implemented as a [package extension](https://pkgdocs.julialang.org/v1/creating-packages/#Conditional-loading-of-code-in-packages-(Extensions)), so GeometryBasics.jl is not a dependency unless you use it.

```julia
using ThinPlateSplines
using GeometryBasics: Point

x1 = [Point(0.0, 1.0), Point(1.0, 0.0), Point(1.0, 1.0)]
x2 = [Point(0.0, 1.0), Point(1.1, 0.0), Point(1.2, 1.5)]

tps = tps_solve(x1, x2, 1.0)            # control points as vectors of Points

x = [Point(1.0, 0.0), Point(2.0, 2.0)]
tps_deform(x, tps)                      # returns a Vector of Points
tps_deform(x1, x, x2, 1.0)              # same, solving and deforming in one call
```

Points are deformed with the same results as the equivalent matrix with one point per row. The result of `tps_deform` is a `Vector{Point{N,T}}`, where `N` is the output dimension of the spline, which may differ from the input dimension. The `compute_affine` keyword is supported by `tps_solve`.

`tps_solve!(ws, x, y, λ)` with a `TPSWorkspace` also accepts vectors of `Point`s.

#### Repeated solves of the same size

When solving many problems with the same number of control points (for example, warping a fixed control lattice to many targets), a `TPSWorkspace` lets `tps_solve!` reuse its large buffers instead of allocating them on every call:

```julia
ws = TPSWorkspace{Float64}(K, D)       # K control points in D dimensions (optionally a third arg: output dims)
for y in targets
    tps = tps_solve!(ws, x, y, λ)      # same results as tps_solve(x, y, λ), up to rounding
    out = tps_deform(z, tps)
end
```

The returned spline does not alias the workspace, so it stays valid after the workspace is reused. Its `Φ` (kernel) field is `nothing`, since the kernel is overwritten during factorization; use `tps_solve` if you need it. A workspace must not be shared between threads.

#### Numerical method and errors

`tps_solve` solves the regularized TPS saddle-point system with a symmetric-indefinite (Bunch–Kaufman) factorization. The computed solution has a backward error on the order of machine epsilon, and in tests against a 256-bit reference it is as accurate as or more accurate than the textbook QR null-space method. Inputs that make the problem singular throw an error: fewer than `D+1` control points (`ArgumentError`), control points that are affinely dependent (all collinear in 2D, all coplanar in 3D, ...), or duplicated control points with `λ = 0` (`SingularException`).
