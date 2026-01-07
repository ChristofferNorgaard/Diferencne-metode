using LinearAlgebra
using SparseArrays
using Printf

# ==============================================================================
# 1. Analytical Solution (Coherent State)
# ==============================================================================
function analytical_psi(x::Vector{Float64}, t::Float64, k::Float64, lambda::Float64)
    # Parameters derived from potential
    omega = sqrt(k)
    alpha = k^0.25
    
    # Scaled coordinates
    xi = alpha .* x
    xi_lambda = alpha * lambda
    
    # Phase terms
    # Term 1: -(xi - xi_lambda * cos(wt))^2 / 2
    term1 = -0.5 .* (xi .- xi_lambda * cos(omega * t)).^2
    
    # Term 2 (Imaginary): -i * (wt/2 + xi*xi_lambda*sin(wt) - 0.25*xi_lambda^2*sin(2wt))
    phase_real = (omega * t / 2.0) .+ (xi .* xi_lambda .* sin(omega * t)) .- (0.25 * xi_lambda^2 * sin(2.0 * omega * t))
    
    # Combine
    # Pre-factor: sqrt(alpha / sqrt(pi))
    prefactor = sqrt(alpha / sqrt(pi))
    
    psi = prefactor .* exp.(term1 .- 1.0im .* phase_real)
    return psi
end

# ==============================================================================
# 2. Solver Components (Roots & Coeffs)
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
    if M == 1; C[1,1] = -norm_coeffs[1]; else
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

# ==============================================================================
# 3. Single Run Error Calculator
# ==============================================================================
function calculate_error(M::Int, r::Int)
    # Physics Setup
    k_spring = 1.0
    lambda = -2.0
    
    # Simulation Grid (Fixed to compare Method Accuracy)
    N = 300
    L = 20.0
    dt = 0.1  # Relatively large step to allow high M to shine
    T_final = 40.0 
    steps = Int(round(T_final / dt))
    
    x = collect(range(-L/2, L/2, length=N))
    dx = x[2] - x[1]
    V = 0.5 .* k_spring .* x.^2
    
    # Initial Condition (t=0)
    psi = analytical_psi(x, 0.0, k_spring, lambda)
    psi = psi / norm(psi) # Numerical Norm
    
    # Build Operators
    fd_coeffs = get_fd_coeffs(r)
    # Build H
    I_idxs = Int[]; J_idxs = Int[]; Vals = Float64[]
    kin_factor = -0.5 / (dx^2)
    for i in 1:N
        for k_off in -r:r
            j = i + k_off
            if j >= 1 && j <= N
                push!(I_idxs, i); push!(J_idxs, j)
                push!(Vals, kin_factor * fd_coeffs[k_off])
            end
        end
    end
    H = sparse(I_idxs, J_idxs, Vals, N, N) + spdiagm(0 => V)
    
    # Precompute Pade
    roots = get_pade_roots(M)
    lhs_matrices = []; rhs_matrices = []
    I_mat = sparse(I, N, N)
    
    for s in 1:M
        zs = roots[s]
        alpha_lhs = -1.0im * dt / conj(zs)
        alpha_rhs = 1.0im * dt / zs
        push!(lhs_matrices, factorize(I_mat + alpha_lhs * H))
        push!(rhs_matrices, I_mat + alpha_rhs * H)
    end
    
    # Run Time Loop
    psi_curr = copy(psi)
    for t in 1:steps
        for s in 1:M
            psi_curr = lhs_matrices[s] \ (rhs_matrices[s] * psi_curr)
        end
    end
    
    # Compare with Analytic at T_final
    psi_exact = analytical_psi(x, T_final, k_spring, lambda)
    psi_exact = psi_exact / norm(psi_exact) # Normalize for fair comparison
    
    # Calculate Error (L2 Norm of difference)
    # We take absolute value of norm to get a scalar error
    error = norm(psi_curr - psi_exact)
    
    return error
end

# ==============================================================================
# 4. Generate Data Loop
# ==============================================================================
function generate_accuracy_data()
    open("accuracy_matrix.dat", "w") do io
        println(io, "# M  r  Error")
        
        # Ranges for M and r
        # M: Time integration order (1 to 5)
        # r: Spatial stencil order (1 to 5)
        
        for M in 1:10
            for r in 1:10
                err = calculate_error(M, r)
                @printf(io, "%d  %d  %.5e\n", M, r, err)
                @printf("Calculating M=%d, r=%d -> Error=%.2e\n", M, r, err)
            end
            # Add blank line for Gnuplot grid structure
            println(io, "") 
        end
    end
    println("\nData generation complete: accuracy_matrix.dat")
end

generate_accuracy_data()
