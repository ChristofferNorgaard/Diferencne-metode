using LinearAlgebra
using SparseArrays
using Printf
using DelimitedFiles

# ==============================================================================
# 1. CORRECTED Analytical Solution
# ==============================================================================
function analytical_gaussian_correct(x::Vector{Float64}, t::Float64)
    # Parameters
    sigma0 = 1.0/20.0
    k0 = 50.0 * pi
    lambda = 0.25
    
    # Pre-calculations
    # The initial width parameter is w = 2*sigma0. 
    # The denominator term for spreading is D = 1 + i * t / (2 * sigma0^2)
    denom_term = 1.0 + (1.0im * t) / (2.0 * sigma0^2)
    
    # Normalization
    norm_factor = (2.0 * pi * sigma0^2)^(-0.25)
    
    # Exponent Calculation
    # CORRECTION: The envelope must move with group velocity v = k0.
    # The quadratic term centers at (x - lambda - k0*t).
    
    # Term 1: Envelope and Chirp
    # -(x - lambda - k0*t)^2 / ( (2*sigma0)^2 * D )
    shift = x .- lambda .- (k0 * t)
    term1 = - (shift.^2) ./ (4.0 * sigma0^2 * denom_term)
    
    # Term 2: Plane Wave Phase
    term2 = 1.0im * k0 .* (x .- lambda)
    
    # Term 3: Energy Phase
    term3 = -1.0im * k0^2 * t / 2.0
    
    # NOTE: In the "classic" compact form, there is often a phase correction 
    # factor. However, for accuracy testing, we check the envelope match mostly.
    # The most rigorous form for free particle:
    psi = (norm_factor / sqrt(denom_term)) .* exp.(term1 .+ term2 .+ term3)
    
    return psi
end

# ==============================================================================
# 2. Solver Helpers
# ==============================================================================
function get_pade_roots(M::Int)
    coeffs = Vector{Float64}(undef, M + 1)
    for k in 0:M
        num = factorial(BigInt(2*M - k))
        den = factorial(BigInt(M - k)) * factorial(BigInt(k))
        coeffs[k+1] = Float64(num / den)
    end
    norm_coeffs = coeffs ./ coeffs[M+1]
    C = zeros(ComplexF64, M, M)
    if M == 1
        C[1,1] = -norm_coeffs[1]
    else
        for i in 1:M-1; C[i+1, i] = 1.0; end
        for i in 1:M;   C[i, M] = -norm_coeffs[i]; end
    end
    return eigvals(C)
end

function get_fd_coeffs(r::Int)
    coeffs = Dict{Int, Float64}()
    fact_r = factorial(BigInt(r))
    sum_inv_sq = 0.0
    for k in 1:r
        num = 2 * (-1)^(k+1) * fact_r^2
        den = BigInt(k)^2 * factorial(BigInt(r-k)) * factorial(BigInt(r+k))
        val = Float64(num / den)
        coeffs[k] = val; coeffs[-k] = val
        sum_inv_sq += 1.0 / (k^2)
    end
    coeffs[0] = -2.0 * sum_inv_sq
    return coeffs
end

function build_hamiltonian(N::Int, dx::Float64, V::Vector{Float64}, r::Int)
    fd_coeffs = get_fd_coeffs(r)
    I_idxs = Int[]; J_idxs = Int[]; Vals = Float64[]
    kin_factor = -0.5 / (dx^2) 
    
    for i in 1:N
        for k in -r:r
            j = i + k
            if j >= 1 && j <= N
                push!(I_idxs, i); push!(J_idxs, j)
                push!(Vals, kin_factor * fd_coeffs[k])
            end
        end
    end
    return sparse(I_idxs, J_idxs, Vals, N, N) + spdiagm(0 => V)
end

function setup_matrices(M, N, dt, H)
    roots = get_pade_roots(M)
    lhs_matrices = []
    rhs_matrices = []
    I_mat = sparse(I, N, N)
    for s in 1:M
        zs = roots[s]
        alpha_lhs = -1.0im * dt / conj(zs)
        alpha_rhs = 1.0im * dt / zs
        push!(lhs_matrices, factorize(I_mat + alpha_lhs * H))
        push!(rhs_matrices, I_mat + alpha_rhs * H)
    end
    return lhs_matrices, rhs_matrices
end

function solve_step(psi, M, lhs, rhs)
    psi_curr = copy(psi)
    for s in 1:M
        psi_curr = lhs[s] \ (rhs[s] * psi_curr)
    end
    return psi_curr
end

# ==============================================================================
# 3. PART A: Evolution (Visualization)
# ==============================================================================
function run_gaussian_simulation()
    println("--- Starting Gaussian Simulation (Visualization) ---")
    
    # 1. Grid Setup
    # Domain [-0.5, 1.5]. N must be high because k0=50pi (wavelength ~ 0.04)
    N = 1200 
    a, b = -0.5, 1.5
    x = collect(range(a, b, length=N))
    dx = x[2] - x[1]
    dt = 2.0 * dx^2
    
    println(@sprintf("Grid: N=%d, dx=%.5f, dt=%.5e", N, dx, dt))

    # 2. Physics
    V = zeros(Float64, N)
    
    # Initial Condition (t=0)
    # We use the analytical function at t=0 which matches the prompt's I.C.
    psi = analytical_gaussian_correct(x, 0.0)
    psi = psi / norm(psi)
    
    # 3. Solver Setup (High accuracy for the visual)
    M_sim = 2
    r_sim = 4
    H = build_hamiltonian(N, dx, V, r_sim)
    lhs, rhs = setup_matrices(M_sim, N, dt, H)
    
    # 4. Loop
    t = 0.0
    output_data = Vector{Float64}[]
    push!(output_data, abs2.(psi)) # t=0
    
    step = 0
    save_interval = 25
    target_x = 0.75
    
    while true
        psi = solve_step(psi, M_sim, lhs, rhs)
        psi = psi / norm(psi) # Renormalize
        t += dt
        step += 1
        
        # Check Center of Mass
        prob = abs2.(psi)
        x_com = sum(x .* prob)
        
        if step % save_interval == 0
            push!(output_data, prob)
        end
        
        if x_com >= target_x
            println(@sprintf("Target reached: <x>=%.4f at t=%.5f (Step %d)", x_com, t, step))
            push!(output_data, prob)
            break
        end
        
        if step > 20000
            println("Safety break reached.")
            break
        end
    end
    
    # 5. Save Visualization Data
    file_data = zeros(Float64, N, length(output_data) + 1)
    file_data[:, 1] = x
    for i in 1:length(output_data)
        file_data[:, i+1] = output_data[i]
    end
    writedlm("gaussian_evolution.dat", file_data)
    
    return t # Return final time for accuracy test
end

# ==============================================================================
# 4. PART B: Accuracy Test
# ==============================================================================
function generate_gaussian_accuracy(final_time::Float64)
    println("\n--- Starting Accuracy Matrix Test ---")
    
    # Use same grid to ensure we are testing Method error, not grid resolution error
    N = 5000
    a, b = -0.5, 1.5
    x = collect(range(a, b, length=N))
    dx = x[2] - x[1]
    dt = 2.0 * dx^2
    steps = Int(round(final_time / dt))
    
    V = zeros(Float64, N)
    
    # EXACT Solution at T_final (using Corrected Physics)
    psi_exact = analytical_gaussian_correct(x, final_time)
    psi_exact = psi_exact / norm(psi_exact)
    
    open("gaussian_accuracy.dat", "w") do io
        println(io, "# M  r  Error")
        
        for M in 1:10
            for r in 1:10
                # 1. Reset Initial Condition
                psi = analytical_gaussian_correct(x, 0.0)
                psi = psi / norm(psi)
                
                # 2. Build Matrices
                H = build_hamiltonian(N, dx, V, r)
                lhs, rhs = setup_matrices(M, N, dt, H)
                
                # 3. Time Stepping
                for k in 1:steps
                    psi = solve_step(psi, M, lhs, rhs)
                end
                
                # 4. Compare
                psi = psi / norm(psi)
                # Global phase correction:
                # Numerical schemes often accumulate a global phase e^{i phi}.
                # The L2 error ||psi_num - psi_exact|| is sensitive to this.
                # Ideally, we align the phase:
                phase_diff = dot(psi_exact, psi)
                phase_factor = phase_diff / abs(phase_diff)
                psi_rotated = psi / phase_factor
                
                err = norm(psi_rotated - psi_exact)
                
                @printf(io, "%d  %d  %.5e\n", M, r, err)
                @printf("M=%d r=%d -> Error=%.4e\n", M, r, err)
            end
            println(io, "") # Blank line for Gnuplot
        end
    end
    println("Accuracy data saved to gaussian_accuracy.dat")
end

# Run sequence
T_final = run_gaussian_simulation()
generate_gaussian_accuracy(T_final)
