# this test method uses the Tensors eigen method
function _generate_random_psd_tensor()
    A = rand(Tensor{2, 3, Float64, 9})
    return tdot(A)
end

function _matrix_function_test(f, A::SymmetricTensor{2, 3, T, 6}, args...) where T <: Number
    evals, evecs = eigen(A)
    new_evals = diagm(SymmetricTensor{2, 3, T, 6}, Tensors._map(x -> f(x, args...), evals))
    return dot(evecs, dot(new_evals, evecs')) |> symmetric
end

function _dmatrix_function(f, A, args...)
    return Tensors.gradient(z -> _matrix_function_test(x -> f(x, args...), z), A)
end

function test_exp()
    A = _generate_random_psd_tensor()
    expA_test = _matrix_function_test(exp, A)
    expA = exp(A)
    @test expA_test ≈ expA

    @test log(expA) ≈ A

    dexpA_test = _dmatrix_function(exp, A)
    dexpA = ConstitutiveModels.dexp(A)
    @test dexpA_test ≈ dexpA
end

function test_log()
    A = _generate_random_psd_tensor()
    logA_test = _matrix_function_test(log, A)
    logA = log(A)
    @test logA_test ≈ logA

    @test exp(logA) ≈ A

    dlogA_test = _dmatrix_function(log, A)
    dlogA = ConstitutiveModels.dlog(A)
    @test dlogA_test ≈ dlogA
end

function test_pow()
    A = _generate_random_psd_tensor()

    # test consistency with sqrt
    powA_test = _matrix_function_test(pow, A, 0.5)
    powA = pow(A, 0.5)
    @test powA_test ≈ powA

    @test dot(powA, powA) ≈ A

    dpow_test = _dmatrix_function(pow, A, 0.5)
    dpowA = ConstitutiveModels.dpow(A, 0.5)
    @test dpow_test ≈ dpowA

    # test random power between 0 and 1
    m = rand(1)[1]
    powA_test = _matrix_function_test(pow, A, m)
    powA = pow(A, m)
    @test powA_test ≈ powA

    @test pow(powA, 1 / m) ≈ A

    dpow_test = _dmatrix_function(pow, A, m)
    dpowA = ConstitutiveModels.dpow(A, m)
    @test dpow_test ≈ dpowA
end

function test_sqrt()
    A = _generate_random_psd_tensor()
    sqrtA_test = _matrix_function_test(sqrt, A)
    sqrtA = sqrt(A)
    @test sqrtA_test ≈ sqrtA

    @test dot(sqrtA, sqrtA) ≈ A

    dsqrtA_test = _dmatrix_function(sqrt, A)
    dsqrtA = ConstitutiveModels.dsqrt(A)
    @test dsqrtA_test ≈ dsqrtA
end

#########################################################
# eigen-decomposition based tensor functions with
# repeated, nearly repeated and distinct eigenvalues
#########################################################
const _R = rotation_tensor(0.3, 1.1, -0.7)
const _F = Tensor{2, 3, Float64, 9}((
    1.1, 0.1, -0.3,
    0.3, 0.9,  0.2,
   -0.2, 0.4,  1.3
))

_rotated_diag(λs) = symmetric(_R ⋅ diagm(Tensor{2, 3, Float64, 9}, λs) ⋅ _R')
_rel_err(a, b) = norm(a - b) / norm(b)

# (name, eigenvalues or tensor, has repeated eigenvalues)
const _eigen_cases = [
    ("identity",                         one(SymmetricTensor{2, 3, Float64, 6}),                     true),
    ("scaled identity",                  1.2 * one(SymmetricTensor{2, 3, Float64, 6}),               true),
    ("double eigenvalues",               _rotated_diag(Vec{3}((2.0, 0.5, 2.0))),                     true),
    ("double eigenvalues, axis aligned", SymmetricTensor{2, 3, Float64, 6}((2., 0., 0., 0.5, 0., 2.)), true),
    ("nearly double eigenvalues",        _rotated_diag(Vec{3}((2.1, 2.1 + 1e-8, 3.0))),              false),
    ("distinct eigenvalues",             tdot(_F),                                                   false)
]

# (name, f, analytic df, scalar f, inverse of f)
const _tensor_functions = [
    ("exp",      exp,                      ConstitutiveModels.dexp,                x -> exp(x),    log),
    ("log",      log,                      ConstitutiveModels.dlog,                x -> log(x),    exp),
    ("sqrt",     sqrt,                     ConstitutiveModels.dsqrt,               x -> sqrt(x),   A -> symmetric(dot(A, A))),
    ("pow 0.25", A -> pow(A, 0.25),        A -> ConstitutiveModels.dpow(A, 0.25),  x -> x^0.25,    A -> pow(A, 4.0)),
    ("pow 3",    A -> pow(A, 3.0),         A -> ConstitutiveModels.dpow(A, 3.0),   x -> x^3,       A -> pow(A, 1. / 3.))
]

# central difference of f along a fixed symmetric direction
const _H = SymmetricTensor{2, 3, Float64, 6}((0.3, -0.2, 0.5, -0.4, 0.1, 0.25))
_fd_directional(f, A; h = 1e-6) = (f(A + h * _H) - f(A - h * _H)) / (2h)

function test_eigen_decomposition()
    for (name, A, _) in _eigen_cases
        @testset "$name" begin
            λs, V = ConstitutiveModels._eigen_normalized(A)
            @test V ⋅ diagm(Tensor{2, 3, Float64, 9}, λs) ⋅ V' ≈ A atol = 1e-13
            @test V' ⋅ V ≈ one(V) atol = 1e-13
        end
    end
    @testset "zero tensor" begin
        λs, V = ConstitutiveModels._eigen_normalized(zero(SymmetricTensor{2, 3, Float64, 6}))
        @test all(iszero, λs)
        @test V' ⋅ V ≈ one(V) atol = 1e-14
    end
end

function test_tensor_function_values()
    @test exp(zero(SymmetricTensor{2, 3, Float64, 6})) ≈ one(SymmetricTensor{2, 3, Float64, 6}) atol = 1e-14
    @test log(one(SymmetricTensor{2, 3, Float64, 6})) ≈ zero(SymmetricTensor{2, 3, Float64, 6}) atol = 1e-14

    for (fname, f, _, f_scalar, f_inv) in _tensor_functions
        @testset "$fname" begin
            for (λs, cname) in [
                (Vec{3}((1.2, 1.2, 1.2)), "scaled identity"),
                (Vec{3}((2.0, 0.5, 2.0)), "double eigenvalues")
            ]
                A = _rotated_diag(λs)
                expected = _rotated_diag(Tensors._map(f_scalar, λs))
                @test f(A) ≈ expected atol = 1e-12
            end
            for (cname, A, _) in _eigen_cases
                @test f_inv(f(A)) ≈ A atol = 1e-10
            end
        end
    end
end

# The analytic derivatives handle repeated eigenvalues by taking the
# limit (f(λi) - f(λj)) / (λi - λj) → f'(λi).
function test_tensor_function_analytic_derivatives()
    for (fname, f, df, _, _) in _tensor_functions
        @testset "$fname" begin
            for (cname, A, _) in _eigen_cases
                dfA = df(A)
                @test !any(isnan, dfA)
                @test _rel_err(dfA ⊡ _H, _fd_directional(f, A)) < 1e-6
            end
        end
    end
end

# AD must use the analytic derivatives rather than differentiate the
# eigenvectors, which are not unique when eigenvalues repeat.
function test_tensor_function_ad_derivatives()
    for (fname, f, df, _, _) in _tensor_functions
        @testset "$fname" begin
            for (cname, A, _) in _eigen_cases
                dfA = Tensors.gradient(f, A)
                @test !any(isnan, dfA)
                @test _rel_err(dfA ⊡ _H, _fd_directional(f, A)) < 1e-6
                @test _rel_err(dfA ⊡ _H, df(A) ⊡ _H) < 1e-12
            end
        end
    end
end

#########################################################
# matrix functions of C = FᵀF differentiated with respect
# to the non-symmetric displacement gradient ∇u
#########################################################
const _G = Tensor{2, 3, Float64, 9}((0.2, -0.1, 0.3, 0.05, 0.4, -0.2, 0.1, 0.15, -0.3))
_fd_directional_∇u(f, ∇u; h = 1e-6) = (f(∇u + h * _G) - f(∇u - h * _G)) / (2h)
_diag(λs) = diagm(Tensor{2, 3, Float64, 9}, λs)

# (name, ∇u, C has repeated eigenvalues)
const _∇u_cases = [
    ("zero displacement (C = I)",   zero(Tensor{2, 3, Float64, 9}),                           true),
    ("rigid rotation (C = I)",      _R - one(_R),                                             true),
    ("double stretch, axis aligned", _diag(Vec{3}((1.2, 1.2, 0.8))) - one(_R),                true),
    ("double stretch, rotated",     _diag(Vec{3}((1.2, 0.8, 1.2))) ⋅ _R - one(_R),            true),
    ("generic",                     0.3 * _G,                                                 false)
]

# (name, f(∇u), corresponding function of C)
const _C_functions = [
    ("log",      ConstitutiveModels._log_C,              log),
    ("sqrt",     ConstitutiveModels._sqrt_C,             sqrt),
    ("pow 0.25", ∇u -> ConstitutiveModels._pow_C(∇u, 0.25), A -> pow(A, 0.25))
]

# Hencky-type energy, differentiated through log(C) by AD
_hencky_like(∇u) = (E = 0.5 * ConstitutiveModels._log_C(∇u); 2.0 * (dev(E) ⊡ dev(E)) + 0.5 * tr(E)^2)

function test_dCdF()
    for (name, ∇u, _) in _∇u_cases
        F = ∇u + one(∇u)
        @test _rel_err(ConstitutiveModels.dCdF(F) ⊡ _G, _fd_directional_∇u(z -> tdot(z + one(z)), ∇u)) < 1e-8
    end
end

function test_C_functions()
    for (fname, f, f_C) in _C_functions
        @testset "$fname" begin
            for (cname, ∇u, _) in _∇u_cases
                @test f(∇u) ≈ f_C(tdot(∇u + one(∇u))) atol = 1e-14
                df = Tensors.gradient(f, ∇u)
                @test !any(isnan, df)
                @test _rel_err(df ⊡ _G, _fd_directional_∇u(f, ∇u)) < 1e-6
            end
        end
    end
    @testset "energy through log(C)" begin
        for (cname, ∇u, _) in _∇u_cases
            P = Tensors.gradient(_hencky_like, ∇u)
            @test !any(isnan, P)
            @test norm(P ⊡ _G - _fd_directional_∇u(_hencky_like, ∇u)) < 1e-8 * max(norm(P), 1.0)
        end
    end
    # Second derivatives differentiate dlog itself through the eigen-decomposition,
    # which is only valid for distinct eigenvalues.
    @testset "energy hessian through log(C)" begin
        for (cname, ∇u, repeated) in _∇u_cases
            H = Tensors.hessian(_hencky_like, ∇u)
            fd = _fd_directional_∇u(z -> Tensors.gradient(_hencky_like, z), ∇u)
            if repeated && cname ∉ ("zero displacement (C = I)", "rigid rotation (C = I)")
                @test_broken !any(isnan, H) && _rel_err(H ⊡ _G, fd) < 1e-6
            else
                @test _rel_err(H ⊡ _G, fd) < 1e-6
            end
        end
    end
end

function test_utils()
    test_exp()
    test_log()
    test_pow()
    test_sqrt()
    @testset "Eigen decomposition" test_eigen_decomposition()
    @testset "Tensor function values" test_tensor_function_values()
    @testset "Tensor function analytic derivatives" test_tensor_function_analytic_derivatives()
    @testset "Tensor function AD derivatives" test_tensor_function_ad_derivatives()
    @testset "dC/dF" test_dCdF()
    @testset "Functions of C with respect to ∇u" test_C_functions()
end

test_utils()
