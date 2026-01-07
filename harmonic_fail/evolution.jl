using LinearAlgebra
using SparseArrays
using DelimitedFiles

# --- 1. Pade Roots Calculation ---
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

# --- 2. Finite Difference Coefficients ---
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

# --- 3. Hamiltonian Construction ---
function build_hamiltonian(N::Int, dx::Float64, V::Vector{Float64}, r::Int)
    fd_coeffs = get_fd_coeffs(r)
    I_idxs = Int[]; J_idxs = Int[]; Vals = Float64[]
    kin_factor = -0.5 / (dx^2) # Natural units: -1/2 * d^2/dx^2
    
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

# --- 4. Main Simulation ---
function run_simulation()
    # Parameters
    M = 1             # Time accuracy order
    r = 1             # Spatial accuracy order
    N = 400           # Grid points
    L = 20.0          # Domain size [-10, 10]
    
    # Physics Parameters
    k_spring = 1.0              # Spring constant
    lambda = -3.0               # Initial displacement
    omega = sqrt(k_spring)      # Frequency
    alpha = k_spring^0.25       # Width parameter
    
    # Time settings
    T_total = 20 * pi / omega    # One full period
    snapshots = 400              # Number of time slices to save for plotting
    dt = 0.05                   # Time step
    total_steps = Int(round(T_total / dt))
    save_interval = Int(div(total_steps, snapshots))
    
    # Grid Setup
    x = collect(range(-L/2, L/2, length=N))
    dx = x[2] - x[1]
    
    # Potential: V(x) = 0.5 * k * x^2
    V = 0.5 .* k_spring .* x.^2
    
    # Initial Wavefunction (Coherent State)
    # Psi(x, 0) = sqrt(alpha/sqrt(pi)) * exp(-alpha^2 * (x - lambda)^2 / 2)
    norm_factor = sqrt(alpha / sqrt(pi))
    psi = ComplexF64.(norm_factor .* exp.(-0.5 .* alpha^2 .* (x .- lambda).^2))
    psi = psi / norm(psi) # Ensure numerical normalization
    
    # Build Operators
    H = build_hamiltonian(N, dx, V, r)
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
    
    # Data Storage: First column is x, subsequent columns are |psi|^2 at snapshots
    # We create a matrix of size N x (snapshots + 1)
    output_data = zeros(Float64, N, snapshots + 2)
    output_data[:, 1] = x
    
    current_col = 2
    output_data[:, current_col] = abs2.(psi) # Save t=0
    
    println("Starting simulation...")
    for t in 1:total_steps
        psi_curr = copy(psi)
        for s in 1:M
            psi_curr = lhs_matrices[s] \ (rhs_matrices[s] * psi_curr)
        end
        psi = psi_curr / norm(psi_curr)
        
        if t % save_interval == 0 && current_col <= snapshots + 1
            current_col += 1
            output_data[:, current_col] = abs2.(psi)
            println("Saved snapshot $(current_col-1)/$snapshots at t=$(t*dt)")
        end
    end
    
    # Save to file
    writedlm("quantum_evolution.dat", output_data)
    println("Data saved to quantum_evolution.dat")
end

run_simulation()
