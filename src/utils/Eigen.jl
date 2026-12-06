# @muladd begin

function cos_of_acos_divided_by_3(x)
    
  x2 = x*x;
  x4 = x2*x2;

  numer = 0.866025403784438713 + 2.12714890259493060 * x + 
          ((1.89202064815951569  + 0.739603278343401613 * x) * x2 + 
            (0.121973926953064794 + x * (0.00655637626263929360 + 0.0000390884982780803443 * x)) *x4)

  denom = 1.0 + 2.26376989330935617* x + 
          ((1.80461009751278976 + 0.603976798217196003 * x) * x2 +
            (0.0783255761115461708 + 0.00268525944538021629 * x) * x4)
  
  return numer / denom
end

# takes in two methods
# the first is the gradient of the method
# used in _matrix_function
# the second is a relative method that can
# be customized to specific methods, e.g. sqrt, log, etc.
@inline function _relative_diff(f1, f2, λ1, λ2)
  λ2_safe = ifelse(λ2 == λ1, λ2 + 1.0, λ2)
  return ifelse(λ2 == λ1, f1(λ1), f2(λ1, λ2_safe))
end

@inline function _eigen_non_normalized(tensor::SymmetricTensor{2, 3, T, 6}) where T <: Number
  cxx = tensor[1, 1]
  cyy = tensor[2, 2]
  czz = tensor[3, 3]
  cxy = tensor[1, 2]
  cyz = tensor[2, 3]
  czx = tensor[1, 3]

  c1 = (cxx + cyy + czz) / 3.
  cxx = cxx - c1
  cyy = cyy - c1
  czz = czz - c1

  cxy_cxy = cxy * cxy
  cyz_cyz = cyz * cyz
  czx_czx = czx * czx
  cxx_cyy = cxx * cyy

  c2 = cxx_cyy + cyy * czz + czz * cxx - cxy_cxy - cyz_cyz - czx_czx
  
  c2Negative = c2 < zero(T)
  denom = ifelse(c2Negative, c2, one(T))
  ThreeOverA = ifelse(c2Negative, -3.0 / denom, one(T))
  sqrtThreeOverA = ifelse(c2Negative, sqrt(ThreeOverA), one(T))

  c3 = cxx * cyz_cyz + cyy * czx_czx - 2.0 * cxy * cyz * czx + czz * (cxy_cxy - cxx_cyy)

  rr = -0.5 * c3 * ThreeOverA * sqrtThreeOverA

  arg = min(abs(rr), one(T))

  cos_thd3 = cos_of_acos_divided_by_3(arg)

  two_cos_thd3 = 2.0 * cos_thd3 * sign(rr)

  eval2 = ifelse(c2Negative, two_cos_thd3 / sqrtThreeOverA, one(T))

  crow0 = Vec{3, T}((cxx - eval2, cxy, czx))
  crow1 = Vec{3, T}((cxy, cyy - eval2, cyz))
  crow2 = Vec{3, T}((czx, cyz, czz - eval2))

  #
  # do QR decomposition with column pivoting
  #
  k0 = crow0[1] * crow0[1] + cxy_cxy             + czx_czx
  k1 = cxy_cxy             + crow1[2] * crow1[2] + cyz_cyz
  k2 = czx_czx             + cyz_cyz             + crow2[3] * crow2[3]

  # returns zero or nan
  k0gk1 = k1 <= k0
  k0gk2 = k2 <= k0
  k1gk2 = k2 <= k1
    
  k0_largest = k0gk1 && k0gk2
  k1_largest = k1gk2 && !k0gk1
  k2_largest = !(k0_largest || k1_largest)

  k_row1_0 = ifelse(k0_largest, crow0[1], zero(T)) +
             ifelse(k1_largest, crow1[1], zero(T)) + 
             ifelse(k2_largest, crow2[1], zero(T))

  k_row1_1 = ifelse(k0_largest, crow0[2], zero(T)) +
             ifelse(k1_largest, crow1[2], zero(T)) + 
             ifelse(k2_largest, crow2[2], zero(T))

  k_row1_2 = ifelse(k0_largest, crow0[3], zero(T)) +
             ifelse(k1_largest, crow1[3], zero(T)) + 
             ifelse(k2_largest, crow2[3], zero(T))

  k_row1 = Vec{3, T}((k_row1_0, k_row1_1, k_row1_2))

  row2_0 = ifelse(k0_largest, crow1[1], crow0[1])
  row2_1 = ifelse(k0_largest, crow1[2], crow0[2])
  row2_2 = ifelse(k0_largest, crow1[3], crow0[3])

  row2 = Vec{3, T}((row2_0, row2_1, row2_2))

  row3_0 = ifelse(k2_largest, crow1[1], crow2[1])
  row3_1 = ifelse(k2_largest, crow1[2], crow2[2])
  row3_2 = ifelse(k2_largest, crow1[3], crow2[3])

  row3 = Vec{3, T}((row3_0, row3_1, row3_2))

  ki_ki = one(T) / (
    ifelse(k0_largest, k0, zero(T)) +
    ifelse(k1_largest, k1, zero(T)) +
    ifelse(k2_largest, k2, zero(T))
  )

  ki_dpr1 = ki_ki * (k_row1[1] * row2[1] + k_row1[2] * row2[2] + k_row1[3] * row2[3])
  ki_dpr2 = ki_ki * (k_row1[1] * row3[1] + k_row1[2] * row3[2] + k_row1[3] * row3[3])

  row2 = row2 - ki_dpr1 * k_row1
  row3 = row3 - ki_dpr2 * k_row1

  a0 = row2[1] * row2[1] + row2[2] * row2[2] + row2[3] * row2[3]
  a1 = row3[1] * row3[1] + row3[2] * row3[2] + row3[3] * row3[3]

  a0lea1 = a0 <= a1

  a_row2 = ifelse(a0lea1, row3, row2)
  ai_ai = one(T) / ifelse(a0lea1, a1, a0)

  evec2 = Vec{3, T}((
    k_row1[2] * a_row2[3] - k_row1[3] * a_row2[2],
    k_row1[3] * a_row2[1] - k_row1[1] * a_row2[3],
    k_row1[1] * a_row2[2] - k_row1[2] * a_row2[1]
  ))

  k_atr11 = cxx * k_row1[1] + cxy * k_row1[2] + czx * k_row1[3]
  k_atr21 = cxy * k_row1[1] + cyy * k_row1[2] + cyz * k_row1[3]
  k_atr31 = czx * k_row1[1] + cyz * k_row1[2] + czz * k_row1[3]

  a_atr12 = cxx * a_row2[1] + cxy * a_row2[2] + czx * a_row2[3]
  a_atr22 = cxy * a_row2[1] + cyy * a_row2[2] + cyz * a_row2[3]
  a_atr32 = czx * a_row2[1] + cyz * a_row2[2] + czz * a_row2[3]

  rm2xx     = (k_row1[1] * k_atr11 + k_row1[2] * k_atr21 + k_row1[3] * k_atr31) * ki_ki
  k_a_rm2xy = (k_row1[1] * a_atr12 + k_row1[2] * a_atr22 + k_row1[3] * a_atr32)
  rm2yy     = (a_row2[1] * a_atr12 + a_row2[2] * a_atr22 + a_row2[3] * a_atr32) * ai_ai
  rm2xy_rm2xy = k_a_rm2xy * k_a_rm2xy * ai_ai * ki_ki

  #
  # Wilkinson shift
  #
  b = 0.5 * (rm2xx - rm2yy)

  sqrtTerm = sqrt(b * b + rm2xy_rm2xy) * sign(b)

  eval0 = rm2yy + b - sqrtTerm
  eval1 = rm2xx + rm2yy - eval0

  rm2xx = rm2xx - eval0
  rm2yy = rm2yy - eval0

  rm2xx2 = rm2xx * rm2xx
  rm2yy2 = rm2yy * rm2yy

  fac1 = ifelse(rm2xx2 < rm2yy2, k_a_rm2xy * ai_ai, rm2xx)
  fac2 = ifelse(rm2xx2 < rm2yy2, rm2yy, ki_ki * k_a_rm2xy)

  evec0 = fac1 * a_row2 - fac2 * k_row1

  rm2xx2iszero = rm2xx2 ≈ zero(T)
  rm2xy_rm2xyiszero = rm2xy_rm2xy ≈ zero(T)
  both_zero = rm2xx2iszero & rm2xy_rm2xyiszero

  # check degeneracy
  evec0 = ifelse(both_zero, a_row2, evec0)

  evec1 = Vec{3, T}((
    evec2[2] * evec0[3] - evec2[3] * evec0[2],
    evec2[3] * evec0[1] - evec2[1] * evec0[3],
    evec2[1] * evec0[2] - evec2[2] * evec0[1]
  ))

  eval0 = eval0 + c1
  eval1 = eval1 + c1
  eval2 = eval2 + c1

  c2tol = (c1 * c1) * (-1.e-30)
  c2lsmall_neg = c2 < c2tol

  eval0 = ifelse(c2lsmall_neg, eval0, c1)
  eval1 = ifelse(c2lsmall_neg, eval1, c1)
  eval2 = ifelse(c2lsmall_neg, eval2, c1)

  evec0 = ifelse(c2lsmall_neg, evec0, basevec(Vec{3, T}, 1))
  evec1 = ifelse(c2lsmall_neg, evec1, basevec(Vec{3, T}, 2))
  evec2 = ifelse(c2lsmall_neg, evec2, basevec(Vec{3, T}, 3))

  evals = Vec{3, T}((eval0, eval1, eval2))
  evecs = Tensor{2, 3, T, 9}((
    evec0[1], evec0[2], evec0[3],
    evec1[1], evec1[2], evec1[3],
    evec2[1], evec2[2], evec2[3]
  ))

  return evals, evecs
end

@inline function _eigen_normalized(tensor::SymmetricTensor{2, 3, T, 6}) where T <: Number
  cmax = norm(tensor, Inf)
  cmaxInv = ifelse(cmax > zero(T), one(T) / cmax, one(T))
  scaledTensor = cmaxInv * tensor

  evals, evecs = _eigen_non_normalized(scaledTensor)
  evals = cmax * evals

  evec0 = evecs[:, 1]
  evec1 = evecs[:, 2]
  evec2 = evecs[:, 3]

  # evals, evec0, evec1, evec2 = eigen_sym33_non_unit(scaledTensor)
  # evals = cmax * evals

  evec0 = evec0 / norm(evec0)
  evec1 = evec1 / norm(evec1)
  evec2 = evec2 / norm(evec2)

  evecs = Tensor{2, 3, T, 9}((
    evec0[1], evec0[2], evec0[3],
    evec1[1], evec1[2], evec1[3],
    evec2[1], evec2[2], evec2[3]
  ))

  return evals, evecs
end

# Extracts the "real" part of a number — identity for Float64, primal for duals
@inline _primal(x::T) where T <: Number = x
@inline _primal(x) = ForwardDiff.value(x)  # or use real() if using ReverseDiff

@inline function _matrix_function(f, A::SymmetricTensor{2, 3, T, 6}, args...) where T <: Number
  evals, evecs = _eigen_normalized(A)
  new_evals = diagm(SymmetricTensor{2, 3, T, 6}, Tensors._map(x -> f(x, args...), evals))
  return dot(evecs, dot(new_evals, evecs')) |> symmetric
end

# @inline function _dmatrix_function(f, df, A::SymmetricTensor{2, 3, T, 6}, args...) where T <: Number
#   tol = sqrt(eps(T))
#   evals, evecs = _eigen_normalized(A)
#   evecs = (
#     Vec{3, T}((evecs[1, 1], evecs[2, 1], evecs[3, 1])),
#     Vec{3, T}((evecs[1, 2], evecs[2, 2], evecs[3, 2])),
#     Vec{3, T}((evecs[1, 3], evecs[2, 3], evecs[3, 3])),
#   )

#   A = zero(Tensor{4, 3, T, 81})

#   for i in 1:3, j in 1:3
#     λi = evals[i]
#     if i == j
#         coeff = df(λi, args...)
#     else
#         # λi = evals[i]
#         λj = evals[j]

#         Δ = λi - λj
#         scale = max(abs(λi), abs(λj), one(T))

#         if abs(Δ) ≤ tol * scale
#           # L'Hôpital limit
#           coeff = df(λi)
#         else
#           coeff = (f(λi, args...) - f(λj, args...)) / Δ
#         end
#     end
#     Nij = evecs[i] ⊗ evecs[j]
#     A += coeff * (Nij ⊗ symmetric(Nij))
#   end

#   return A
# end
# Derivative of a symmetric matrix function (Daleckii-Krein). With A = Σ λᵢ vᵢ⊗vᵢ
# and Nᵢⱼ = vᵢ⊗vⱼ,
#   ∂f(A)/∂A = Σᵢⱼ gᵢⱼ Nᵢⱼ ⊗ sym(Nᵢⱼ),   gᵢᵢ = f'(λᵢ),   gᵢⱼ = (f(λᵢ) − f(λⱼ)) / (λᵢ − λⱼ)
# `rd(λᵢ, λⱼ)` supplies gᵢⱼ for i ≠ j and must stay accurate as λⱼ → λᵢ.
@inline function _dmatrix_function(df, rd, A::SymmetricTensor{2, 3, T, 6}) where T <: Number
  evals, evecs = _eigen_normalized(A)
  evecs = (
      Vec{3, T}((evecs[1, 1], evecs[2, 1], evecs[3, 1])),
      Vec{3, T}((evecs[1, 2], evecs[2, 2], evecs[3, 2])),
      Vec{3, T}((evecs[1, 3], evecs[2, 3], evecs[3, 3])),
  )
  result = zero(Tensor{4, 3, T, 81})
  for i in 1:3, j in 1:3
      coeff = i == j ? df(evals[i]) : rd(evals[i], evals[j])
      Nij = evecs[i] ⊗ evecs[j]
      result += coeff * (Nij ⊗ symmetric(Nij))
  end
  return result
end

@inline pow(x::T, m::U) where {T <: Number, U <: Number} = x^m
@inline _dexp(x::T) where T <: Number = exp(x)
@inline _dlog(x::T) where T <: Number = one(x) / x
@inline _dpow(x::T, m::U) where {T <: Number, U <: Number} = m * pow(x, m - 1)
@inline _dsqrt(x::T) where T <: Number = 1 / (2 * sqrt(x))

# Relative differences (f(λ1) − f(λ2)) / (λ1 − λ2) written without cancellation,
# following optimism's TensorMath.
@inline function _exp_relative_difference(λ1, λ2)
  Δ = λ1 - λ2
  return exp(λ2) * expm1(Δ) / Δ
end

@inline function _log_relative_difference(λ1, λ2)
  small, big = abs(λ1) < abs(λ2) ? (λ1, λ2) : (λ2, λ1)
  x = small / big - 1
  return log1p(x) / x / big
end

@inline _sqrt_relative_difference(λ1, λ2) = 1 / (sqrt(λ1) + sqrt(λ2))

# No cancellation-free form is known for general m, and optimism's ratio form
# loses accuracy as λ1 → λ2. The quotient has error ~ eps/|Δ| while the midpoint
# derivative f'((λ1 + λ2)/2) has error ~ Δ², so switch at |Δ| ~ eps^(1/3).
# The midpoint also keeps the coefficient symmetric in (λ1, λ2).
@inline function _pow_relative_difference(λ1, λ2, m)
  Δ = λ1 - λ2
  tol = cbrt(eps(typeof(float(_primal(Δ)))))
  scale = max(abs(_primal(λ1)), abs(_primal(λ2)), one(tol))
  if abs(_primal(Δ)) ≤ tol * scale
      return _dpow((λ1 + λ2) / 2, m)
  else
      return (pow(λ1, m) - pow(λ2, m)) / Δ
  end
end

# Values: the eigen-decomposition is applied to the primal only. Derivatives come
# from the analytic expressions above through Tensors' custom-gradient mechanism,
# so AD never differentiates the eigenvectors, which are not unique (and not
# differentiable) when eigenvalues repeat.
@inline _exp_symm(A::AbstractTensor) = _matrix_function(exp, A)
@inline _log_symm(A::AbstractTensor) = _matrix_function(safe_log, A)
@inline _sqrt_symm(A::AbstractTensor) = _matrix_function(sqrt, A)
@inline _pow_symm(A::SymmetricTensor{2, 3}, m::Number) = _matrix_function(pow, A, m)

@inline _exp_symm_with_gradient(A) = _exp_symm(A), minorsymmetric(dexp(A))
@inline _log_symm_with_gradient(A) = _log_symm(A), minorsymmetric(dlog(A))
@inline _sqrt_symm_with_gradient(A) = _sqrt_symm(A), minorsymmetric(dsqrt(A))

@implement_gradient _exp_symm _exp_symm_with_gradient
@implement_gradient _log_symm _log_symm_with_gradient
@implement_gradient _sqrt_symm _sqrt_symm_with_gradient

# @implement_gradient only handles single-argument functions, so pow uses the
# underlying pattern directly. Not differentiable with respect to m.
@inline function _pow_symm(A::SymmetricTensor{2, 3, <:ForwardDiff.Dual}, m::Number)
  Av = Tensors._extract_value(A)
  return Tensors._insert_gradient(_pow_symm(Av, m), minorsymmetric(dpow(Av, m)), A)
end

@inline Base.exp(A::SymmetricTensor{2, 3, T, 6}) where T <: Number = _exp_symm(A)
@inline Base.log(A::SymmetricTensor{2, 3, T, 6}) where T <: Number = _log_symm(A)
@inline Base.sqrt(A::SymmetricTensor{2, 3, T, 6}) where T <: Number = _sqrt_symm(A)
@inline pow(A::SymmetricTensor{2, 3, T, 6}, m::U) where {T <: Number, U <: Number} = _pow_symm(A, m)

@inline function dexp(A::SymmetricTensor{2, 3, T, 6}) where T <: Number
  return _dmatrix_function(_dexp, (a, b) -> _relative_diff(_dexp, _exp_relative_difference, a, b), A)
end

@inline function dlog(A::SymmetricTensor{2, 3, T, 6}) where T <: Number
  return _dmatrix_function(_dlog, (a, b) -> _relative_diff(_dlog, _log_relative_difference, a, b), A)
end

@inline function dsqrt(A::SymmetricTensor{2, 3, T, 6}) where T <: Number
  return _dmatrix_function(_dsqrt, (a, b) -> _relative_diff(_dsqrt, _sqrt_relative_difference, a, b), A)
end

@inline function dpow(A::SymmetricTensor{2, 3, T, 6}, m::U) where {T <: Number, U <: Number}
  return _dmatrix_function(x -> _dpow(x, m), (a, b) -> _pow_relative_difference(a, b, m), A)
end

# Matrix functions of C = FᵀF, F = ∇u + I, taking ∇u as the input. Tensors'
# custom gradients cannot chain a symmetric argument back to a non-symmetric AD
# input, so the chain is assembled analytically and attached at ∇u:
#   ∂f(C)/∂∇u = ∂f/∂C ⊡ ∂C/∂F,   since ∂F/∂∇u = 𝕀
# Values are returned as Tensor{2} so the gradient is Tensor{2} → Tensor{2}.
@inline _right_cauchy_green(∇u) = tdot(∇u + one(∇u))

@inline function _C_function_gradient(df, ∇u)
  F = ∇u + one(∇u)
  return df(tdot(F)) ⊡ dCdF(F)
end

@inline _log_C(∇u::AbstractTensor) = Tensor{2, 3}(log(_right_cauchy_green(∇u)))
@inline _sqrt_C(∇u::AbstractTensor) = Tensor{2, 3}(sqrt(_right_cauchy_green(∇u)))
@inline _pow_C(∇u::AbstractTensor, m::Number) = Tensor{2, 3}(pow(_right_cauchy_green(∇u), m))

@inline _log_C_with_gradient(∇u) = _log_C(∇u), _C_function_gradient(dlog, ∇u)
@inline _sqrt_C_with_gradient(∇u) = _sqrt_C(∇u), _C_function_gradient(dsqrt, ∇u)

@implement_gradient _log_C _log_C_with_gradient
@implement_gradient _sqrt_C _sqrt_C_with_gradient

@inline function _pow_C(∇u::Tensor{2, 3, <:ForwardDiff.Dual}, m::Number)
  ∇u_val = Tensors._extract_value(∇u)
  dfd∇u = _C_function_gradient(C -> dpow(C, m), ∇u_val)
  return Tensors._insert_gradient(_pow_C(∇u_val, m), dfd∇u, ∇u)
end

# end # muladd
