function fefv_test_inputs()
    return Dict(
        "density"         => 1.0,
        "bulk modulus"    => 10.0,
        "shear modulus"   => 1.5,
        "G neq"           => 4.0,
        "relaxation time" => 2.5
    )
end

function fefv_test_inputs_3()
    return Dict(
        "density"           => 1.0,
        "bulk modulus"      => 10.0,
        "shear modulus"     => 1.5,
        "G neq 1"           => 4.0,
        "relaxation time 1" => 2.5,
        "G neq 2"           => 2.0,
        "relaxation time 2" => 0.3,
        "G neq 3"           => 1.0,
        "relaxation time 3" => 20.0
    )
end

function fefv_test_grad()
    return Tensor{2, 3, Float64, 9}([
         0.10  0.03 -0.02
         0.05 -0.04  0.02
        -0.01  0.06  0.07
    ])
end

function fefv_tangent_matrix(A)
    A_mat = [A[i, j, k, l] for i in 1:3, j in 1:3, k in 1:3, l in 1:3]
    return reshape(permutedims(A_mat, (2, 1, 4, 3)), 9, 9)
end

function test_fefv_interface()
    model = FeFv()
    @test model isa CM.AbstractHyperelasticModel
    @test model.model_eq isa NeoHookean

    props = initialize_props(model, fefv_test_inputs())
    @test props == [1.0, 10.0, 1.5, 4.0, 2.5]
    @test length(props) == num_properties(model) == 5
    @test property_names(model) == ["density", "bulk modulus", "shear modulus", "G neq", "relaxation time"]

    Z = initialize_state(model)
    @test Z == [1.0, 0, 0, 0, 1, 0, 0, 0, 1]
    @test length(Z) == num_state_variables(model) == 9
    @test length(state_variable_names(model)) == 9
    @test CM.unpack_state(model, Z) == one(Tensor{2, 3, Float64, 9})

    @test p_wave_modulus(model, props) ≈ 10.0 + 4 * (1.5 + 4.0) / 3

    model_h = FeFv(Hencky())
    props_h = initialize_props(model_h, fefv_test_inputs())
    @test props_h == props
    @test num_properties(model_h) == 5

    @test FeFv(1) == FeFv() == FeFv(NeoHookean(), 1)
    @test_throws ArgumentError FeFv(0)

    model_3 = FeFv(3)
    @test model_3 isa FeFv{3, NeoHookean}
    @test CM.num_prony_terms(model_3) == 3
    props_3 = initialize_props(model_3, fefv_test_inputs_3())
    @test props_3 == [1.0, 10.0, 1.5, 4.0, 2.5, 2.0, 0.3, 1.0, 20.0]
    @test length(props_3) == num_properties(model_3) == 9
    @test property_names(model_3) == [
        "density", "bulk modulus", "shear modulus",
        "G neq 1", "relaxation time 1", "G neq 2", "relaxation time 2", "G neq 3", "relaxation time 3"
    ]
    @test_throws Exception initialize_props(model_3, fefv_test_inputs())

    Z_3 = initialize_state(model_3)
    @test length(Z_3) == num_state_variables(model_3) == 27
    @test length(state_variable_names(model_3)) == 27
    @test state_variable_names(model_3)[[1, 10, 27]] == ["Fv_1_xx", "Fv_2_xx", "Fv_3_zz"]
    @test all(b -> CM.unpack_state(model_3, Z_3, b) == one(Tensor{2, 3, Float64, 9}), 1:3)
    @test p_wave_modulus(model_3, props_3) ≈ 10.0 + 4 * (1.5 + 4.0 + 2.0 + 1.0) / 3
end

# Values from optimism/material/HyperViscoelastic.py (energy_density, its jax
# gradient and hessian, compute_state_new) with the same properties, Δt = 0.4
# and ∇u_n = n G for n = 1, 2, 3.
function test_fefv_optimism_reference()
    W_ref = [0.16122714573748975, 0.5729942033274288, 1.1457731467674825]
    P_ref = [
        [1.7019474415831188 0.3216133257036991 -0.13462749062883453;
         0.34671421366595695 0.5416506139698539 0.32407692547589534;
         -0.11182905535387923 0.36628639269822083 1.4875360369070822],
        [3.0777771757133534 0.4776175234803727 -0.22408297372675778;
         0.5673581055032432 1.2733285379372326 0.47517296639794304;
         -0.15530163653510723 0.6381076947822156 2.7905132147482634],
        [4.173131730764235 0.5022235711000936 -0.26888663401752844;
         0.6834947902752975 2.1310376489327276 0.4757218603361042;
         -0.1546233457924754 0.827590411566276 3.893655396614441]
    ]
    A_ref = [
        (14.552715646794923, 0.13997249666283673, -0.12878173673101073),
        (13.153935983533344, 0.3692071967799638, -0.2645338713516951),
        (12.142420586084837, 0.7250279123960577, -0.4137770024277441)
    ]
    Fv_ref = [
        [1.0076397077505954 0.00530097010287451 -0.0020536082046488614;
         0.0053009701028745105 0.9888453893885149 0.005605788564895524;
         -0.002053608204648861 0.005605788564895523 1.0036775212272067],
        [1.0217499532614256 0.01476298436478752 -0.005845667107094798;
         0.014760119166022077 0.9689529918379934 0.01616042810010714;
         -0.00584301877052295 0.016153558609700816 1.010600864406509],
        [1.0415919339925916 0.027449651118046266 -0.011111053452761527;
         0.027431906030175923 0.9425757662382045 0.03105314872849238;
         -0.011094079892218184 0.0310090384239906 1.0205007300552542]
    ]

    model = FeFv()
    props = initialize_props(model, fefv_test_inputs())
    Δt = 0.4
    Z_old = initialize_state(model)
    for n in 1:3
        ∇u = n * fefv_test_grad()
        Z_W, Z_P, Z_A = copy(Z_old), copy(Z_old), copy(Z_old)
        W = helmholtz_free_energy(model, props, Z_old, Z_W, Δt, ∇u, 0.0)
        P = pk1_stress(model, props, Z_old, Z_P, Δt, ∇u, 0.0)
        A = material_tangent(model, props, Z_old, Z_A, Δt, ∇u, 0.0)

        @test W ≈ W_ref[n] rtol = 1e-12
        @test P ≈ Tensor{2, 3}(P_ref[n]) rtol = 1e-12
        @test all(isapprox.((A[1, 1, 1, 1], A[1, 2, 2, 3], A[3, 1, 3, 2]), A_ref[n]; rtol = 1e-10))
        @test CM.unpack_state(model, Z_P) ≈ Tensor{2, 3}(Fv_ref[n]) rtol = 1e-12
        @test Z_W == Z_P == Z_A

        Z_old = Z_P
    end
end

# Full jax.hessian of OptiMiSM's energy_density at ∇u = 3G from the state after
# the first two steps, where Fᵛ_n is far from I and not coaxial with C. Rows
# are 3(i − 1) + j and columns 3(k − 1) + l of ∂P_ij/∂(∇u)_kl.
function test_fefv_optimism_full_tangent()
    A_ref = [
        12.142420586084837 -2.4183810013583775 0.7939622384094003 -1.7823665967901223 13.78847931325867 -2.2240698063416473 0.7461926405032596 -0.9504846017237742 9.479506034305016;
        -2.41838100135838 4.8846179823297255 -0.5108424629020104 1.6600988532974446 -3.7845373000373574 0.7250279123960577 -0.49399734969272785 0.38003415116539013 -1.9011059363008709;
        0.7939622384094007 -0.5108424629020121 3.5600708403912824 -0.5454809171490733 0.9981090442407398 -0.44551228011901256 0.301539128105516 -0.49692549426271226 0.8169627044860055;
        -1.7823665967901239 1.6600988532974457 -0.5454809171490718 4.329677745657365 -2.889439394948561 0.5766107781780418 -0.3244591090161176 0.37634593169863895 -1.3363764935823481;
        13.788479313258676 -3.784537300037357 0.9981090442407385 -2.8894393949485595 30.749366488820783 -4.813623602495385 0.9406528473250182 -2.352176906437074 14.971865496939628;
        -2.2240698063416504 0.7250279123960566 -0.44551228011901056 0.5766107781780403 -4.81362360249538 5.126186104570923 -0.5406943582320128 1.9251992752946592 -3.1298665067105564;
        0.7461926405032598 -0.49399734969272785 0.3015391281055162 -0.3244591090161181 0.9406528473250194 -0.5406943582320141 3.473350599014193 -0.4137770024277441 0.8571179147972332;
        -0.9504846017237748 0.3800341511653889 -0.4969254942627107 0.37634593169863784 -2.3521769064370677 1.9251992752946596 -0.41377700242774346 4.766688260570677 -1.7795428001400238;
        9.479506034305022 -1.901105936300873 0.8169627044860068 -1.336376493582351 14.97186549693964 -3.1298665067105613 0.8571179147972334 -1.7795428001400257 14.350674139609499
    ]

    model = FeFv()
    props = initialize_props(model, fefv_test_inputs())
    Δt = 0.4
    Z = initialize_state(model)
    for n in 1:2
        Z_new = copy(Z)
        pk1_stress(model, props, Z, Z_new, Δt, n * fefv_test_grad(), 0.0)
        Z = Z_new
    end
    A = material_tangent(model, props, Z, copy(Z), Δt, 3 * fefv_test_grad(), 0.0)
    @test fefv_tangent_matrix(A) ≈ A_ref rtol = 1e-12
end

# Values from optimism/material/MultiBranchHyperViscoelastic.py, which has three
# branches, with the properties of fefv_test_inputs_3, Δt = 0.4 and ∇u_n = n G
# for n = 1, 2, 3. A_ref is the full jax.hessian at n = 3 and Fv_ref holds the
# three branches after n = 3.
function test_fefv_optimism_multibranch_reference()
    W_ref = [0.19271053184878498, 0.6661994043571771, 1.3211432646586405]
    P_ref = [
        [1.8788430157407934 0.46655952254266175 -0.19059765452990007;
         0.49190218240607303 0.2156387808652641 0.4767112367620663;
         -0.1624570316609273 0.515345015779284 1.5745982399099892],
        [3.338503105561152 0.7278814995577091 -0.3231976901627104;
         0.8168966280431296 0.6731720840976727 0.75232240387291;
         -0.23750727103441127 0.9010000625927781 2.923023186601524],
        [4.476097801008025 0.8468126733509067 -0.4080810913574252;
         1.0239701617910073 1.260109444455224 0.8741017185120634;
         -0.2615531179926941 1.1931762085233517 4.0500263124360245]
    ]
    A_ref = [
        13.405408085264181 -2.8083345100781525 0.943772337735282 -2.077305065300121 12.752460172923902 -2.0818031953494787 0.8461681686459759 -0.9199057067462244 8.689531889203595;
        -2.808334510078156 6.738221787347191 -0.7571714394046727 3.574684740287701 -4.334411142461254 0.9024649003032841 -0.7403902246078549 0.4802990866170496 -1.7842780169418067;
        0.9437723377352826 -0.7571714394046744 4.799571718394185 -0.955679460783843 1.0635641707687746 -0.5965015370928793 1.3282900691706916 -0.8606433897133532 0.9411291208609742;
        -2.077305065300124 3.5746847402877004 -0.9556794607838417 5.851689200356605 -3.448935588919698 0.7317985406943565 -0.4447649753876478 0.5618244764856195 -1.2836753797096103;
        12.752460172923914 -4.334411142461253 1.063564170768772 -3.4489355889196953 35.09753637829047 -5.567528928653008 0.9304172199816272 -2.818372917121139 13.862399793929018;
        -2.081803195349483 0.9024649003032824 -0.596501537092877 0.7317985406943542 -5.567528928653001 6.870550832373707 -0.825602499963691 4.061325334368901 -3.5149147982048383;
        0.8461681686459761 -0.7403902246078549 1.3282900691706925 -0.4447649753876485 0.9304172199816295 -0.8256024999636924 4.647197702627417 -0.626756684433736 1.0045902100139679;
        -0.9199057067462256 0.4802990866170477 -0.8606433897133516 0.561824476485618 -2.81837291712113 4.061325334368902 -0.6267566844337352 6.678797536789013 -2.2196181674008373;
        8.689531889203604 -1.7842780169418095 0.9411291208609757 -1.2836753797096137 13.862399793929034 -3.514914798204844 1.0045902100139683 -2.2196181674008404 15.956208213222702
    ]
    Fv_ref = [
        [1.0415919339925916 0.027449651118046266 -0.011111053452761527;
         0.027431906030175923 0.9425757662382045 0.03105314872849238;
         -0.011094079892218184 0.0310090384239906 1.0205007300552542],
        [1.1348504133981203 0.08110866574062532 -0.0336232541221957;
         0.08086556357992614 0.8403129629228177 0.09156527822291238;
         -0.03339634982946523 0.0909776170482382 1.0673889614128413],
        [1.0062460706720586 0.004290183731405269 -0.0017225855434476803;
         0.004289804897394318 0.9908059418811873 0.004870446476036362;
         -0.0017222193716872449 0.004869493397179359 1.0030599470648123]
    ]

    model = FeFv(3)
    props = initialize_props(model, fefv_test_inputs_3())
    Δt = 0.4
    Z_old = initialize_state(model)
    for n in 1:3
        ∇u = n * fefv_test_grad()
        Z_W, Z_P, Z_A = copy(Z_old), copy(Z_old), copy(Z_old)
        W = helmholtz_free_energy(model, props, Z_old, Z_W, Δt, ∇u, 0.0)
        P = pk1_stress(model, props, Z_old, Z_P, Δt, ∇u, 0.0)
        A = material_tangent(model, props, Z_old, Z_A, Δt, ∇u, 0.0)
        @test W ≈ W_ref[n] rtol = 1e-12
        @test P ≈ Tensor{2, 3}(P_ref[n]) rtol = 1e-12
        @test Z_W == Z_P == Z_A
        if n == 3
            @test fefv_tangent_matrix(A) ≈ A_ref rtol = 1e-12
            for b in 1:3
                @test CM.unpack_state(model, Z_P, b) ≈ Tensor{2, 3}(Fv_ref[b]) rtol = 1e-12
            end
        end
        Z_old = Z_P
    end
end

# Branches with a common relaxation time evolve identically, so they act as one
# branch with the summed modulus.
function test_fefv_branch_reduction()
    Δt = 0.4
    inputs_2 = merge(fefv_test_inputs_3(), Dict(
        "G neq 1" => 3.0, "relaxation time 1" => 2.5,
        "G neq 2" => 1.0, "relaxation time 2" => 2.5
    ))
    m_1, m_2 = FeFv(1), FeFv(2)
    p_1, p_2 = initialize_props(m_1, fefv_test_inputs()), initialize_props(m_2, inputs_2)
    Z_1, Z_2 = initialize_state(m_1), initialize_state(m_2)
    for n in 1:3
        ∇u = n * fefv_test_grad()
        Zn_1, Zn_2 = copy(Z_1), copy(Z_2)
        @test helmholtz_free_energy(m_2, p_2, Z_2, copy(Z_2), Δt, ∇u, 0.0) ≈
              helmholtz_free_energy(m_1, p_1, Z_1, copy(Z_1), Δt, ∇u, 0.0)
        @test pk1_stress(m_2, p_2, Z_2, Zn_2, Δt, ∇u, 0.0) ≈ pk1_stress(m_1, p_1, Z_1, Zn_1, Δt, ∇u, 0.0)
        @test material_tangent(m_2, p_2, Z_2, copy(Z_2), Δt, ∇u, 0.0) ≈
              material_tangent(m_1, p_1, Z_1, copy(Z_1), Δt, ∇u, 0.0)
        @test CM.unpack_state(m_2, Zn_2, 1) ≈ CM.unpack_state(m_2, Zn_2, 2) ≈ CM.unpack_state(m_1, Zn_1)
        Z_1, Z_2 = Zn_1, Zn_2
    end
end

function test_fefv_derivatives()
    Δt = 0.4
    for (model, inputs) in (
        (FeFv(), fefv_test_inputs()),
        (FeFv(Hencky()), fefv_test_inputs()),
        (FeFv(3), fefv_test_inputs_3()),
        (FeFv(Hencky(), 3), fefv_test_inputs_3())
    )
        props = initialize_props(model, inputs)
        Z_old = initialize_state(model)
        pk1_stress(model, props, initialize_state(model), Z_old, Δt, 2 * fefv_test_grad(), 0.0)
        @test CM.unpack_state(model, Z_old) != one(Tensor{2, 3, Float64, 9})

        ∇u = 3 * fefv_test_grad()
        Z = copy(Z_old)
        P = pk1_stress(model, props, Z_old, Z, Δt, ∇u, 0.0)
        A = material_tangent(model, props, Z_old, Z, Δt, ∇u, 0.0)
        P_ad = Tensors.gradient(z -> helmholtz_free_energy(model, props, Z_old, copy(Z_old), Δt, z, 0.0), ∇u)
        A_ad = Tensors.gradient(z -> pk1_stress(model, props, Z_old, copy(Z_old), Δt, z, 0.0), ∇u)
        @test P ≈ P_ad rtol = 1e-10
        @test A ≈ A_ad rtol = 1e-8

        P_a, A_a = pk1_stress_and_material_tangent(model, props, Z_old, copy(Z_old), Δt, ∇u, 0.0)
        @test P_a ≈ P
        @test A_a ≈ A
    end
end

# Uniaxial strain F = diag(λ, 1, 1) keeps every tensor diagonal, so log strains
# add and each branch reduces to backward Euler on its Eᵛ₁₁ with the driving
# deviatoric strain d = ⅔ ln λ:
#   Eᵛ₁₁ ← Eᵛ₁₁ + β_b (d − Eᵛ₁₁),  σ_b = G_b (d − Eᵛ₁₁) diag(2, −1, −1) / λ
# For ln λ = ε̇ t the continuous solution is d − Eᵛ₁₁ = ⅔ ε̇ τ_b (1 − e^{−t/τ_b}).
function test_fefv_uniaxial_strain(model, inputs)
    props = initialize_props(model, inputs)
    NB = CM.num_prony_terms(model)
    κ, μ = props[2], props[3]
    Gs, τs = props[4:2:end], props[5:2:end]

    ε̇, T, N = 0.05, 10.0, 201
    out = simulate_material_point(
        cauchy_stress, model, inputs, UniaxialStrain(t -> exp(ε̇ * t)), T; num_steps = N
    )
    Δt = T / (N - 1)
    βs = Δt ./ (τs .+ Δt)

    Ev = zeros(NB)
    for o in out
        λ = 1 + o.kinematics[1, 1]
        d = 2 * log(λ) / 3
        Ev .+= βs .* (d .- Ev)
        q = d .- Ev
        σ_eq_11 = 0.5κ * (λ - 1 / λ) + (2 / 3) * μ * (λ^2 - 1) * λ^(-5 / 3)
        σ_eq_22 = 0.5κ * (λ - 1 / λ) - (1 / 3) * μ * (λ^2 - 1) * λ^(-5 / 3)
        σ = o.material_output
        @test σ[1, 1] ≈ σ_eq_11 + 2 * sum(Gs .* q) / λ atol = 1e-12
        @test σ[2, 2] ≈ σ_eq_22 - sum(Gs .* q) / λ atol = 1e-12
        @test σ[3, 3] ≈ σ[2, 2] atol = 1e-12
        @test abs(σ[1, 2]) + abs(σ[2, 3]) + abs(σ[1, 3]) < 1e-12

        for b in 1:NB
            Fv = CM.unpack_state(model, o.state, b)
            @test Fv ≈ Tensor{2, 3}((i, j) -> i == j ? (i == 1 ? exp(Ev[b]) : exp(-Ev[b] / 2)) : 0.0) atol = 1e-12

            q_an = (2 / 3) * ε̇ * τs[b] * (1 - exp(-o.time / τs[b]))
            @test abs(q[b] - q_an) < ε̇ * Δt
        end
    end
end

test_fefv_interface()
test_fefv_optimism_reference()
test_fefv_optimism_full_tangent()
test_fefv_optimism_multibranch_reference()
test_fefv_branch_reduction()
test_fefv_derivatives()
test_fefv_uniaxial_strain(FeFv(), fefv_test_inputs())
test_fefv_uniaxial_strain(FeFv(3), fefv_test_inputs_3())
