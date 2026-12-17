using Test
using ThinPlateSplines
using LinearAlgebra

@testset "tps generation" begin
    x1 = [0.0 1.0 
    1.0 0.0
    1.0 1.0]
    x2 = [0.0 1.0
      1.1 0.0
      1.2 1.5]
    tps = tps_solve(x1, x2, 1.0)
    @test tps.Y == [ 1.0  0.0  1.0
    1.0  1.1  0.0
    1.0  1.2  1.5]
    # With K == D+1 control points the spline is purely affine: X is square and
    # invertible, so X'c = 0 forces c = 0. The QR method returned an exact zero
    # here because its null-space basis is empty; the KKT solve returns c at the
    # rounding level. Bound it relative to the problem scale rather than ad hoc.
    @test norm(tps.c) <= 10 * eps() * norm(tps.Y)
    @test tps.d ≈ [  1.0          -0.1  -0.5
    0   1.2   0.5
    0   0.1   1.5]
    @test isapprox(tps.Φ, [ 0.0       0.693147  0.0
    0.693147  0.0       0.0
    0.0       0.0       0.0], atol=1e-5)
end

x1 = [0.0 1.0 
1.0 0.0
1.0 1.0]
x2 = [0.0 1.0
  1.1 0.0
  1.2 1.5]
tps = tps_solve(x1, x2, 1.0)

@testset "tps_deform" begin
    
    x = [1.0 0.0
     2.0 2.0]
    y = tps_deform(x,tps)
    @test y ≈ [ 1.1  0
    2.5   3.5]
    y = tps_deform(x1, x, x2, 1.0)
    @test y ≈ [ 1.1  0
    2.5   3.5]
end

@testset "Different input and output dimensions" begin
  start_pts = [0.0 0.0; 1.0 0.0; 0.0 1.0]
  end_pts = [0.0 0.0 1.0; 1.0 0.0 2.0; 0.0 1.0 3.0]
  tps = tps_solve(start_pts, end_pts, 1.0)
  deformed = tps_deform([0.5 0.25], tps)
  @test size(deformed) == (1, 3)
  @test deformed ≈ [0.5 0.25 2.0]
end

@testset "tps_energy" begin
    # energy = λ tr(c Y'), and c is zero up to rounding for this affine map
    # (see "tps generation"), so |energy| <= λ ‖c‖ ‖Y‖ <= 10 eps λ ‖Y‖².
    @test abs(tps_energy(tps)) <= 10 * eps() * tps.λ * norm(tps.Y)^2
end

@testset "Three dimensions" begin
  start_pts = [0 0 0; 0 0 1; 0 1 0; 1 0 0]
  end_pts = [-0.7 -0.7 0; 0 0 1; 0 1 0; 1 0 0]
  tps = tps_solve(start_pts, end_pts, 1.0)
  deformed = tps_deform(start_pts, tps)
  @test size(deformed,1) == size(start_pts, 1)
  @test size(deformed,2) == size(start_pts, 2)
  @test deformed ≈ end_pts
  @test tps_deform([0.5 0.5 0.5], tps) ≈ [0.85 0.85 0.5]
end

@testset "Four dimensions" begin
  start_pts = [0 0 0 0; 0 0 0 1; 0 0 1 0; 0 1 0 0; 1 0 0 0]
  end_pts = [-0.7 -0.7 0 0; 0 0 0 1; 0 0 1 0; 0 1 0 0; 1 0 0 0]
  tps = tps_solve(start_pts, end_pts, 1.0)
  deformed = tps_deform(start_pts, tps)
  @test size(deformed,1) == size(start_pts, 1)
  @test size(deformed,2) == size(start_pts, 2)
  @test deformed ≈ end_pts
  @test tps_deform([0.5 0.5 0.5 0.5], tps) ≈ [1.2 1.2 0.5 0.5]
end

# Guards the allocation-free tps_kernel rewrite: it must match the original
# naive comprehension `[tps_basis(my_norm(x[i,:]-x[j,:]))…]` (the only difference
# is float summation order). Exercise enough points to run the fused loop.
@testset "tps_kernel matches naive comprehension" begin
  naive_basis(r) = ifelse(r < eps(r), zero(r), r*r*log(r))
  naive_kernel(x) =
      [naive_basis(sqrt(sum(abs2, x[i, :] - x[j, :]))) for i in axes(x, 1), j in axes(x, 1)]
  for (K, D) in ((40, 3), (60, 2), (33, 4))
      # Deterministic spread of points (no Random dep needed).
      x = Float64[sin(0.7i + 1.3d) + 0.11i - 0.05d for i in 1:K, d in 1:D]
      Φ = ThinPlateSplines.tps_kernel(x)
      @test Φ ≈ naive_kernel(x)
      @test Φ == Φ'                            # symmetric
      @test all(iszero, @view Φ[diagind(Φ)])   # zero diagonal (r == 0)
  end
end

# Guards the augmented (KKT) solve: it must reproduce the classic QR-nullspace
# TPS coefficients (and hence the same deformation) to fp tolerance.
@testset "tps_solve matches QR-nullspace reference" begin
  function ref_solve(x, y, λ)
      K, D = size(x)
      X = hcat(ones(K, 1), x); Y = hcat(ones(K, 1), y)
      Φ = ThinPlateSplines.tps_kernel(x)
      Q, r = qr(X)
      Qf = Q * Matrix{Float64}(I, K, K)
      q1 = Qf[:, 1:(D+1)]; q2 = Qf[:, (D+2):end]
      c = q2 * ((UniformScaling(λ) + q2'*Φ*q2) \ (q2'*Y))
      d = r \ (q1' * (Y - Φ*c))
      (c, d)
  end
  for (K, D) in ((40, 3), (60, 2))
      x = Float64[sin(0.7i + 1.3d) + 0.11i - 0.05d for i in 1:K, d in 1:D]
      y = Float64[cos(0.5i - 0.9d) + 0.07i        for i in 1:K, d in 1:D]
      tps = tps_solve(x, y, 1.0)
      rc, rd = ref_solve(x, y, 1.0)
      @test isapprox(tps.c, rc; atol=1e-8)
      @test isapprox(tps.d, rd; atol=1e-8)
      ref_tps = ThinPlateSpline(1.0, x, hcat(ones(K, 1), y),
                                ThinPlateSplines.tps_kernel(x), rd, rc)
      pts = x[1:5, :]
      @test isapprox(tps_deform(pts, tps), tps_deform(pts, ref_tps); atol=1e-8)
  end
end

# Guards the in-place tps_solve! / TPSWorkspace path: it must reproduce the
# allocating tps_solve's c, d, and deform output — and reusing the SAME workspace
# for a second, different solve must leave no stale state (every buffer is fully
# overwritten each call).
@testset "tps_solve! matches tps_solve and reuses workspace cleanly" begin
  for (K, D) in ((40, 3), (60, 2))
      x  = Float64[sin(0.7i + 1.3d) + 0.11i - 0.05d for i in 1:K, d in 1:D]
      y1 = Float64[cos(0.5i - 0.9d) + 0.07i        for i in 1:K, d in 1:D]
      y2 = Float64[sin(0.3i + 0.4d) - 0.02i        for i in 1:K, d in 1:D]
      pts = x[1:5, :]

      ws = TPSWorkspace{Float64}(K, D)

      ref1 = tps_solve(x, y1, 1.0)
      got1 = tps_solve!(ws, x, y1, 1.0)
      @test isapprox(got1.c, ref1.c; atol=1e-9)
      @test isapprox(got1.d, ref1.d; atol=1e-9)
      @test got1.Φ === nothing                                # kernel not retained, explicitly
      @test ref1.Φ isa Matrix{Float64}
      @test isapprox(tps_deform(pts, got1), tps_deform(pts, ref1); atol=1e-9)

      # Reuse the SAME workspace with different control points.
      ref2 = tps_solve(x, y2, 1.0)
      got2 = tps_solve!(ws, x, y2, 1.0)
      @test isapprox(got2.c, ref2.c; atol=1e-9)
      @test isapprox(got2.d, ref2.d; atol=1e-9)
      @test isapprox(tps_deform(pts, got2), tps_deform(pts, ref2); atol=1e-9)

      # compute_affine=false still gives identical c, empty d.
      no_aff = tps_solve!(ws, x, y1, 1.0; compute_affine=false)
      @test isapprox(no_aff.c, ref1.c; atol=1e-9)
      @test isempty(no_aff.d)

      # Wrong-size workspace is rejected.
      @test_throws DimensionMismatch tps_solve!(TPSWorkspace{Float64}(K+1, D), x, y1, 1.0)
  end
end

# The KKT solve must be accurate, not just agree with another Float64 method.
# Reference: the same saddle-point system solved in 256-bit BigFloat with a
# generic LU (independent of the package's Bunch–Kaufman path). The tolerances
# are bounds the solve meets with a wide margin (observed errors are 1e-16 to
# 1e-11, see PR #12), and include badly scaled / clustered control points where
# the old QR null-space method lost ~6 digits.
@testset "tps_solve accuracy vs high-precision reference" begin
  function big_reference(x, y, λ)
      K, D = size(x)
      xb, yb = big.(x), big.(y)
      X = hcat(ones(BigFloat, K), xb); Y = hcat(ones(BigFloat, K), yb)
      Φ = [ThinPlateSplines.tps_basis(sqrt(sum(abs2, xb[i, :] .- xb[j, :])))
           for i in 1:K, j in 1:K]
      A = [Φ + big(λ)*I X; X' zeros(BigFloat, D+1, D+1)]
      sol = A \ vcat(Y, zeros(BigFloat, D+1, size(Y, 2)))
      sol[1:K, :], sol[K+1:end, :], A
  end
  # the pre-#12 QR null-space solver, for comparison
  function qr_tps(x, y, λ)
      K, D = size(x)
      X = hcat(ones(K), x); Y = hcat(ones(K), y)
      Φ = ThinPlateSplines.tps_kernel(x)
      F = qr(X); Q = F.Q * Matrix{Float64}(I, K, K)
      q1 = Q[:, 1:(D+1)]; q2 = Q[:, (D+2):end]
      c = q2 * ((λ*I + q2'*Φ*q2) \ (q2'*Y))
      d = UpperTriangular(F.R) \ (q1' * (Y - Φ*c))
      ThinPlateSpline(λ, x, Y, Φ, d, c)
  end
  # deterministic pseudo-random points (no Random dependency)
  prand(K, D, s) = Float64[mod(sin(12.9898i + 78.233d + s) * 43758.5453, 1.0) for i in 1:K, d in 1:D]
  cases = [
      ("unit square, λ=1",        prand(50, 2, 1),                              1.0),
      ("unit square, λ=0",        prand(50, 2, 2),                              0.0),
      ("pixel coordinates, λ=0",  2000 .* prand(60, 2, 3),                      0.0),
      ("large offset, λ=0",       1e4 .+ prand(40, 2, 4),                       0.0),
      ("tiny scale, λ=0",         1e-3 .* prand(40, 2, 5),                      0.0),
      ("two tight clusters, λ=0", vcat(prand(20, 2, 6), 1 .+ 1e-4 .* prand(20, 2, 7)), 0.0),
      ("3D, λ=0.1",               prand(60, 3, 8),                              0.1),
  ]
  setprecision(BigFloat, 256) do
    for (name, x, λ) in cases
      @testset "$name" begin
        K, D = size(x)
        scale = maximum(x) - minimum(x)
        y = x .+ 0.05 .* scale .* (prand(K, D, 9) .- 0.5)
        cb, db, Ab = big_reference(x, y, λ)
        tps = tps_solve(x, y, λ)

        # (1) backward error: residual of the Float64 KKT system at the computed
        # solution, relative to ‖A‖‖sol‖ (what Bunch–Kaufman guarantees).
        A = Float64.(Ab); sol = vcat(tps.c, tps.d)
        rhs = vcat(tps.Y, zeros(D+1, D+1))
        @test norm(A*sol - rhs) <= 1e3 * eps() * (norm(A)*norm(sol) + norm(rhs))

        # (2) forward error of the deformation at points near the controls
        z = x .+ 0.01 .* scale .* (prand(K, D, 10) .- 0.5)
        ref_tps = ThinPlateSpline(λ, big.(x), vcat(hcat(ones(BigFloat, K), big.(y))),
                                  nothing, db, cb)
        ref = Float64.(tps_deform(big.(z), ref_tps))
        err_kkt = norm(tps_deform(z, tps) - ref) / norm(ref)
        err_qr  = norm(tps_deform(z, qr_tps(x, y, λ)) - ref) / norm(ref)
        # never meaningfully less accurate than the solver it replaced ...
        @test err_kkt <= max(4 * err_qr, 1e3 * eps())
        # ... and accurate in absolute terms, even for the ill-conditioned
        # clustered case (observed: kkt 2e-8 vs qr 6e-8 there; <= 1e-11 elsewhere)
        @test err_kkt <= 1e-6

        # (3) interpolation: with λ = 0 the spline passes through the controls
        if iszero(λ)
          @test norm(tps_deform(x, tps) - y) <= 1e-8 * norm(y)
        end
      end
    end
  end
end

@testset "degenerate and edge cases" begin
  @testset "minimal K == D+1 is purely affine" begin
    x = [0.0 0.0; 1.0 0.0; 0.0 1.0]
    y = [1.0 2.0; 3.0 2.0; 1.0 5.0]           # y = [1 2] + x * [2 0; 0 3]
    for λ in (0.0, 1.0, 100.0)                 # λ is irrelevant: no bending possible
      tps = tps_solve(x, y, λ)
      @test norm(tps.c) <= 10 * eps() * norm(tps.Y)
      @test tps_deform([0.5 0.5; -2.0 3.0], tps) ≈ [2.0 3.5; -3.0 11.0]
    end
  end

  @testset "λ → ∞ tends to the least-squares affine fit" begin
    x = [0.0 0.0; 1.0 0.0; 0.0 1.0; 1.0 1.0; 0.4 0.7]
    y = x .+ [0.0 0.0; 0.1 0.0; 0.0 -0.1; 0.05 0.05; 0.2 0.0]
    X = hcat(ones(5), x)
    affine = X * (X \ y)                        # least-squares affine fit
    @test tps_deform(x, tps_solve(x, y, 1e8)) ≈ affine rtol=1e-6
  end

  @testset "duplicate control points" begin
    x = [0.0 0.0; 1.0 0.0; 0.0 1.0; 1.0 1.0; 1.0 1.0]
    y = [0.0 0.0; 1.0 0.0; 0.0 1.0; 1.0 1.0; 1.2 1.0]   # conflicting targets
    # λ > 0 smooths: well posed, both copies map to the same place in between
    tps = tps_solve(x, y, 1.0)
    out = tps_deform(x, tps)
    @test out[4, :] ≈ out[5, :]
    @test 1.0 < out[4, 1] < 1.2
    # λ = 0 asks for exact interpolation of conflicting targets: singular
    @test_throws SingularException tps_solve(x, y, 0.0)
  end

  @testset "affinely dependent control points are singular" begin
    collinear = [0.0 0.0; 1.0 1.0; 2.0 2.0; 3.0 3.0]
    @test_throws SingularException tps_solve(collinear, collinear .+ 0.1, 1.0)
    @test_throws SingularException tps_solve(collinear, collinear .+ 0.1, 0.0)
    coplanar = [0.0 0 0; 1 0 0; 0 1 0; 1 1 0; 0.5 0.2 0]
    @test_throws SingularException tps_solve(coplanar, coplanar, 1.0)
  end

  @testset "too few control points / mismatched sizes" begin
    @test_throws ArgumentError tps_solve([0.0 0.0; 1.0 0.0], [0.0 0.0; 1.0 0.0], 1.0)
    @test_throws DimensionMismatch tps_solve([0.0 0.0; 1.0 0.0; 0.0 1.0], [0.0 0.0; 1.0 0.0], 1.0)
    @test_throws ArgumentError tps_solve!(TPSWorkspace{Float64}(2, 2), [0.0 0.0; 1.0 0.0], [0.0 0.0; 1.0 0.0], 1.0)
  end

  @testset "element types" begin
    x = [0 0; 1 0; 0 1; 1 1]
    y = [0 0; 1 0; 0 1; 1 2]
    ref = tps_solve(Float64.(x), Float64.(y), 1.0)
    # integers are promoted to floating point
    tps_int = tps_solve(x, y, 1)
    @test tps_int.c isa Matrix{Float64}
    @test tps_int.c ≈ ref.c && tps_int.d ≈ ref.d
    # Float32 data with a Float32 λ stays Float32 ...
    tps32 = tps_solve(Float32.(x), Float32.(y), 1f0)
    @test tps32.c isa Matrix{Float32} && tps32.Φ isa Matrix{Float32}
    @test tps32.d ≈ ref.d rtol=1e-5
    @test tps_deform(Float32[0.5 0.5], tps32) ≈ tps_deform([0.5 0.5], ref) rtol=1e-5
    # ... and promotes with a Float64 λ
    @test tps_solve(Float32.(x), Float32.(y), 1.0).c isa Matrix{Float64}
    # workspace computes in its own element type
    tpsw = tps_solve!(TPSWorkspace{Float32}(4, 2), x, Float64.(y), 1.0)
    @test tpsw.c isa Matrix{Float32}
    @test tpsw.d ≈ ref.d rtol=1e-5
  end

  @testset "compute_affine=false" begin
    tps = tps_solve([0.0 0.0; 1.0 0.0; 0.0 1.0; 1.0 1.0], [0.0 0.0; 1.0 0.0; 0.0 1.0; 1.0 1.2], 1.0;
                    compute_affine=false)
    @test isempty(tps.d)
    @test_throws ArgumentError tps_deform([0.5 0.5], tps)
  end
end

# The invariant behind TPSWorkspace: a solve's result depends only on its
# arguments — never on what an earlier solve left in the buffers — and results
# never alias workspace memory, so they survive later reuse.
@testset "TPSWorkspace reuse invariant" begin
  prand(K, D, s) = Float64[mod(sin(12.9898i + 78.233d + s) * 43758.5453, 1.0) for i in 1:K, d in 1:D]
  K, D = 30, 2
  ws = TPSWorkspace{Float64}(K, D)
  problems = [(prand(K, D, s), prand(K, D, s + 100), λ)            # x, y and λ all change
              for (s, λ) in ((1, 1.0), (2, 0.0), (3, 1e-3), (4, 10.0))]
  z = prand(7, D, 999)

  results = map(problems) do (x, y, λ)
    tps = tps_solve!(ws, x, y, λ)
    ref = tps_solve(x, y, λ)
    @test tps.c ≈ ref.c atol=1e-9
    @test tps.d ≈ ref.d atol=1e-9
    @test tps_energy(tps) ≈ tps_energy(ref) atol=1e-9
    (tps, copy(tps.c), copy(tps.d), tps_deform(z, tps))
  end

  # Earlier results are untouched by later solves through the same workspace.
  for (tps, c, d, out) in results
    @test tps.c == c && tps.d == d
    @test tps_deform(z, tps) == out
  end

  # Order independence: solving in reverse with a poisoned workspace gives
  # bit-identical results, so no state is carried between calls.
  for buf in (ws.sumsqr, ws.A, ws.rhs)
    fill!(buf, NaN)
  end
  for (i, (x, y, λ)) in reverse(collect(enumerate(problems)))
    tps = tps_solve!(ws, x, y, λ)
    @test tps.c == results[i][2]
    @test tps.d == results[i][3]
  end

  # Results do not alias the workspace.
  tps = tps_solve!(ws, problems[1]...)
  c = copy(tps.c)
  fill!(ws.rhs, NaN); fill!(ws.A, NaN)
  @test tps.c == c

  # A failed (singular) solve does not poison the next one.
  collinear = Float64[i for i in 1:K, _ in 1:D]
  @test_throws SingularException tps_solve!(ws, collinear, collinear, 1.0)
  @test tps_solve!(ws, problems[2]...).c == results[2][2]

  # Allocation-light: per-call allocation is O(K), below a single K×K matrix
  # (observed ~180 kB at K=300, vs 720 kB for one K×K and 3.8 MB for tps_solve).
  let K = 300, x = prand(K, D, 7), y = prand(K, D, 8), ws = TPSWorkspace{Float64}(K, D)
    tps_solve!(ws, x, y, 1.0)
    @test (@allocated tps_solve!(ws, x, y, 1.0)) < sizeof(Float64) * K^2
  end
end

@testset "different output dimension" begin
  x = [0.0 0.0; 1.0 0.0; 0.0 1.0; 1.0 1.0; 0.3 0.6]
  y = hcat(x, [1.0, 2.0, 3.0, 4.5, 2.0])                 # 2D -> 3D
  ref = tps_solve(x, y, 0.5)
  ws = TPSWorkspace{Float64}(5, 2, 3)
  tps = tps_solve!(ws, x, y, 0.5)
  @test size(tps.c) == (5, 4) && size(tps.d) == (3, 4)
  @test tps.c ≈ ref.c && tps.d ≈ ref.d
  @test tps_deform([0.2 0.2], tps) ≈ tps_deform([0.2 0.2], ref)
  @test_throws DimensionMismatch tps_solve!(TPSWorkspace{Float64}(5, 2), x, y, 0.5)
end

@testset "GeometryBasics extension" begin
  using GeometryBasics: Point, Point2, Point3

  # The extension is loaded because GeometryBasics is a test dependency
  ext = Base.get_extension(ThinPlateSplines, :ThinPlateSplinesGeometryBasicsExt)
  @test ext !== nothing

  p1 = [Point(0.0, 1.0), Point(1.0, 0.0), Point(1.0, 1.0)]
  p2 = [Point(0.0, 1.0), Point(1.1, 0.0), Point(1.2, 1.5)]

  @testset "tps_solve matches the matrix method" begin
    tps_pts = tps_solve(p1, p2, 1.0)
    @test tps_pts isa ThinPlateSpline
    @test tps_pts.x1 == x1
    @test tps_pts.Y == tps.Y
    @test tps_pts.d ≈ tps.d
    @test isapprox(tps_pts.c, tps.c; atol=1e-10)
    @test tps_pts.Φ ≈ tps.Φ
    @test isapprox(tps_energy(tps_pts), 0; atol=1e-10)
  end

  @testset "compute_affine=false" begin
    tps_noaff = tps_solve(p1, p2, 1.0; compute_affine=false)
    @test isempty(tps_noaff.d)
  end

  @testset "tps_deform returns points" begin
    pts = [Point(1.0, 0.0), Point(2.0, 2.0)]
    y = tps_deform(pts, tps)
    @test y isa Vector{Point2{Float64}}
    @test length(y) == 2
    @test stack(y; dims=1) ≈ [1.1 0.0; 2.5 3.5]
    @test stack(y; dims=1) ≈ tps_deform([1.0 0.0; 2.0 2.0], tps)
  end

  @testset "four-argument tps_deform" begin
    pts = [Point(1.0, 0.0), Point(2.0, 2.0)]
    y = tps_deform(p1, pts, p2, 1.0)
    @test y isa Vector{Point2{Float64}}
    @test stack(y; dims=1) ≈ [1.1 0.0; 2.5 3.5]
    # control points deform onto their targets for an affine (exact) fit
    @test stack(tps_deform(p1, p1, p2, 1.0); dims=1) ≈ stack(p2; dims=1)
  end

  @testset "integer and Float32 points" begin
    y = tps_deform([Point(1, 0)], tps)
    @test y isa Vector{Point2{Float64}}
    @test stack(y; dims=1) ≈ [1.1 0.0]
    y32 = tps_deform([Point(1f0, 0f0)], tps)
    @test stack(y32; dims=1) ≈ [1.1 0.0]
  end

  @testset "empty input" begin
    y = tps_deform(Point2{Float64}[], tps)
    @test y isa Vector{Point2{Float64}}
    @test isempty(y)
  end

  @testset "different input and output dimensions" begin
    s = [Point(0.0, 0.0), Point(1.0, 0.0), Point(0.0, 1.0)]
    e = [Point(0.0, 0.0, 1.0), Point(1.0, 0.0, 2.0), Point(0.0, 1.0, 3.0)]
    tps23 = tps_solve(s, e, 1.0)
    y = tps_deform([Point(0.5, 0.25)], tps23)
    @test y isa Vector{Point3{Float64}}
    @test only(y) ≈ Point(0.5, 0.25, 2.0)
  end

  @testset "three dimensions" begin
    s = [Point(0, 0, 0), Point(0, 0, 1), Point(0, 1, 0), Point(1, 0, 0)]
    e = [Point(-0.7, -0.7, 0.0), Point(0.0, 0.0, 1.0), Point(0.0, 1.0, 0.0), Point(1.0, 0.0, 0.0)]
    tps3 = tps_solve(s, e, 1.0)
    y = tps_deform(s, tps3)
    @test y isa Vector{Point3{Float64}}
    @test y ≈ e
    @test only(tps_deform([Point(0.5, 0.5, 0.5)], tps3)) ≈ Point(0.85, 0.85, 0.5)
  end
  @testset "tps_solve! with a workspace" begin
    ws = TPSWorkspace{Float64}(3, 2)
    got = tps_solve!(ws, p1, p2, 1.0)
    ref = tps_solve(p1, p2, 1.0)
    @test got isa ThinPlateSpline
    @test isapprox(got.c, ref.c; atol=1e-9)
    @test isapprox(got.d, ref.d; atol=1e-9)
    pts = [Point(1.0, 0.0), Point(2.0, 2.0)]
    y = tps_deform(pts, got)
    @test y isa Vector{Point2{Float64}}
    @test stack(y; dims=1) ≈ [1.1 0.0; 2.5 3.5]

    # reuse the same workspace for a different problem
    p3 = [Point(0.0, 1.0), Point(1.3, 0.0), Point(1.0, 1.7)]
    @test isapprox(tps_solve!(ws, p1, p3, 1.0).c, tps_solve(p1, p3, 1.0).c; atol=1e-9)

    noaff = tps_solve!(ws, p1, p2, 1.0; compute_affine=false)
    @test isempty(noaff.d)

    @test_throws DimensionMismatch tps_solve!(TPSWorkspace{Float64}(4, 2), p1, p2, 1.0)
  end
end
