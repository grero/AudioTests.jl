using WAV
using FFTW
using GeometryBasics
using LinearAlgebra


function generate_thunder(L::Vector{Float64};n=200,nstrikes=10, l=3.0,c=343.0,isi=0.06,T=5e-3,fs=40_000)
    lpath = generate_path(n)
    # figure out the largest distance
    rmin,rmax = extrema([norm(L-(p1+p2)/2) for (p1,p2) in zip(lpath[1:end-1],lpath[2:end])])
    Δrt = round(Int64,(rmax-rmin)/c*fs)
    npt = round(Int64,2*(l/c+T)*fs)
    y = fill(0.0, npt+Δrt, n-1)
    Δt = round(Int64,0.06*fs)
    for j in axes(y,2)

        V = L - (lpath[j+1]+lpath[j])/2
        r = norm(V)

        S = P2-P1
        ns = norm(S)
        S = S./ns
        V = V./r
        ϕ = π/2  - acos(S'*V)

        _npt = round(Int64,2*(l*abs(sin(ϕ))/c+T)*fs)
        t = range(r/c-l/c*abs(sin(ϕ)), stop=r/c+(l/c)*abs(sin(ϕ)), length=_npt)
        i0 = round(Int64,(r-rmin)*fs/c)+1
        #i0 = round(Int64,(r-rmin)*fs/c+(r/c-T-l*abs(sin(ϕ)/c))*fs)
        y[i0:i0+_npt-1,j] .+= [make_thunder(tt, lpath[j],lpath[j+1], L,r) for tt in t]
    end
    dropdims(sum(y,dims=2),dims=2)
end

function generate_path(n=200, P0::Vector{Float64}=[0.0, 0.0, 3000.0];l=3.0)
    lpath = Vector{Vector{Float64}}(undef, n) 
    lpath[1] = P0
    Δθ = 16*π/180
    pp = [0.0, 0.0, -1.0] 
    j = 1
    for i in 2:n
        _l = abs(l + randn())
        P0 = lpath[i-1]
        ϕ = 2π*rand()
        θ = Δθ*rand() 
        # use local coordinates for this
        pp ./= norm(pp) 
        m = nullspace(permutedims(pp))

        v = _l*(cos(ϕ)*sin(θ)*m[:,1] + sin(ϕ)*sin(θ)*m[:,2] +  cos(θ)*pp)
        P1 = P0 + v 
        lpath[i] = P1
        j = i
        if P1[3] <= 0.0
            break
        end
        pp = mean(diff(lpath[max(1,i-3):i]))
    end
    lpath[1:j]
end

"""
r: distance from contact point (i.e. ground) to the observer
"""
function make_thunder(t,P1::Vector{Float64},P2::Vector{Float64}, L::Vector{Float64}, r::Float64)
    S = P2-P1
    l = norm(S)
    S ./= l
    c = 343.0
    k = log(1000.0/10.0)/log(r/10.0)

    T = 5e-6
    Ψ = sqrt(k)*c*T/l
    B = k*l^2/(2*r*c*T)
    τ = (c*t-r)/l

    V = L - (P1+P2)/2
    nv = norm(V)
    V = V./nv

    ϕ = π/2  - acos(S'*V)
    y = 0.0 
    if sin(ϕ) < Ψ
        if -Ψ - sin(ϕ) < τ < -Ψ + sin(ϕ)
            y = -B*(Ψ^2 - (τ + sin(ϕ))^2)/sin(ϕ)
        elseif -Ψ + sin(ϕ) < τ < Ψ - sin(ϕ)
            y = -4*B*τ
        elseif Ψ - sin(ϕ) < τ < Ψ + sin(ϕ)
            y = B*(Ψ^2 - (τ - sin(ϕ))^2)/sin(ϕ)
        end
    else
        if -Ψ - sin(ϕ) < τ < Ψ - sin(ϕ)
            y = B*(Ψ^2 - (τ + sin(ϕ))^2)/sin(ϕ)
        elseif  Ψ - sin(ϕ) < τ < -Ψ + sin(ϕ)
            y = 0.0
        elseif -Ψ + sin(ϕ) < τ < Ψ + sin(ϕ)
            y = -B*(Ψ^2 - (τ - sin(ϕ))^2)/sin(ϕ)
        end
    end
    y            
end

function brode_pulse(x)
    -0.0279*x - 0.376*x^2 - 0.485x^3 + 0.596*x^4 - 0.1259x^5 
end
