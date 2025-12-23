using WAV
using DSP
using FFTW
using GeometryBasics
using LinearAlgebra

function get_coefficients(y)
    if 0 <= y < 0.86
        return [-538.8, 819.6, -144.0, 7.453, -0.113]
    end
    if 0.86 <= y < 1.71
        return [-448.6, 617.9, -89.85, 4.119, -0.058]
    end
    if 1.71 <= y < 2.57
        return [-282.7, 354.4, -37.24, 1.266, -0.014]
    end
    if 2.57 <= y < 3.43
        return [-163.8, 190.2, -13.00, 0.163, 0.002]
    end
    if 3.43 <= y < 4.29
        return [-119.5, 148.6, -10.46, 0.208, -0.001]
    end
    if 4.29 <= y < .514
        return [-52.83, 76.12, -1.278, -0.193, 0.005]
    end
    return [-22.05, 23.99, -0.010, -0.060, 0.001]
end

function segment_height(y)
    a = get_coefficients(y)
    pmf = fill(0.0, 20)
    h = 
    for (i,_y) in enumerate(range(0.0, stop=5.0, length=length(pmf)))
        pmf[i] = -a[1]/_y^2 + a[2]/_y + a[3] + a[4]*_y + a[5]*_y^2 
    end
    pmf ./= sum(pmf)
    cpmf = cumsum(pmf)
    
    # draw random value via inverser sampling
    q = rand()
    ii = seacshsortedfirst(cpmf, q)

end

function attenuate(y, r, a=1/2;fs=40_000.0)
    q = fft(y)
    freqs = abs.(fftfreq(length(q),fs))
    qp = q.*exp.(-(freqs.^a)*r/1000.0) 
    real.(ifft(qp))
end

function attenuate2(y,r,a=30000*60;fs=40_000.0)
    fmax = a/r
    ff = digitalfilter(Filters.Lowpass(fmax;fs=fs), Butterworth(4))
    filtfilt(ff, y)
end

function generate_thunder(L::Vector{Float64};n=200,nstrikes=10, l=3.0,c=343.0,isi=0.06,T=5e-3,fs=40_000)
    lpath = generate_path(n)
end

function generate_thunder(lpath, L::Vector{Float64};n=200,nstrikes=10, l=3.0,c=343.0,isi=0.06,T=5e-3,fs=40_000,do_attenuate=false,n_multi=10)
    # figure out the largest distance
    n = length(lpath)
    rmin,rmax = extrema([norm(L-(p1+p2)/2) for (p1,p2) in lpath])
    lmin, lmax = extrema([norm(p2-p1) for (p1,p2) in lpath])
    @show lmin, lmax, rmin, rmax

    Δt = 0.006 
    Δrt = round(Int64,(rmax-rmin)/c*fs)
    npt = round(Int64,2*(lmax/c+T)*fs)
    y = fill(0.0, npt+Δrt+round(Int64,n_multi*Δt*fs), n)
    for j in axes(y,2)
        P1,P2 = lpath[j]
        V = L - (P1+P2)/2
        r = norm(V)

        S = P2-P1
        l = norm(S)
        S = S./l
        V = V./r
        ϕ = π/2  - acos(S'*V)

        _npt = round(Int64,2*(l*abs(sin(ϕ))/c+T)*fs)
        # hackish, just skip if there are too few points
        if _npt <= 1
            continue
        end
        t = range(r/c-l/c*abs(sin(ϕ)), stop=r/c+(l/c)*abs(sin(ϕ)), length=_npt)
        for j in 1:n_multi
            tq = t .+ (j-1)*Δt
            i0 = round(Int64,(r-rmin)*fs/c+(j-1)*Δt*fs) + 1
        #i0 = round(Int64,(r-rmin)*fs/c+(r/c-T-l*abs(sin(ϕ)/c))*fs)
            _y = [make_thunder(tt, P1,P2, L,r) for tt in tq]
            if do_attenuate
                #_yp = attenuate(_y, r;fs=fs)
                if length(_y) <= 24 
                    continue
                end
                _yp = attenuate2(_y,r;fs=fs)
            else
                _yp = _y
            end
            y[i0:i0+_npt-1,j] .+= _yp
        end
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

function generate_segment(P0::Vector{Float64},pp::Vector{Float64};l=3.0, σ=0.5)
    Δθ = 16*π/180
    _l = abs(l + σ*randn())
    ϕ = 2π*rand()
    θ = Δθ*rand() 
    _pp = pp./norm(pp)
    m = nullspace(permutedims(_pp))
    v = _l*(cos(ϕ)*sin(θ)*m[:,1] + sin(ϕ)*sin(θ)*m[:,2] +  cos(θ)*_pp)
    v
end

function generate_path2(n=200, P0::Vector{Float64}=[0.0, 0.0, 3000.0];l=3.0,bottom=0.0, branch_prob=0.001,σ=0.5)
    lpath = NTuple{2,Vector{Float64}}[]
    pp = Vector{Float64}[]
    _pp = [0.0, 0.0, -1.0] 
    # TODO: Allow branching
    branches = [lpath]
    vectors = [pp]
    nsegments = [0]
    tp = [Float64[]]
    reached = false
    while !reached
        for ii in 1:length(branches)
            branch = branches[ii]
            _tp = tp[ii]
            vv = vectors[ii]
            if !isempty(branch)
                P0 = branch[end][2]
                t0 = _tp[end]
            else
                t0 = 0.0
            end
            v = generate_segment(P0, _pp;l=l,σ=σ)
            P1 = P0+v
            push!(branch,(P0,P1))
            push!(vv, v)
            nsegments[ii] += 1
            _pp = mean(vv[max(1,nsegments[ii]-4):nsegments[ii]])
            push!(_tp, t0+1.0)
            if P1[3] <= bottom || maximum(nsegments) >= n
                reached = true
                break
            end
            if rand() < branch_prob 
                # new branch
                v = generate_segment(P0, _pp;l=l,σ=σ)
                push!(branches, [(P0, P0+v)])
                push!(vectors, [v])
                push!(nsegments, 1)
                push!(tp, [t0+1.0])
            end
        end
        @show nsegments
    end
    branches, tp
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
    #k = 1.0

    T = 5e-3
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
            y = -B*(-Ψ^2 + (τ + sin(ϕ))^2)/sin(ϕ)
        elseif -Ψ + sin(ϕ) < τ < Ψ - sin(ϕ)
            y = -4*B*τ
        elseif Ψ - sin(ϕ) < τ < Ψ + sin(ϕ)
            y = B*(-Ψ^2 + (τ - sin(ϕ))^2)/sin(ϕ)
        end
    else
        if -Ψ - sin(ϕ) < τ < Ψ - sin(ϕ)
            y = -B*(-Ψ^2 + (τ + sin(ϕ))^2)/sin(ϕ)
        elseif  Ψ - sin(ϕ) < τ < -Ψ + sin(ϕ)
            y = -4*B*τ 
        elseif -Ψ + sin(ϕ) < τ < Ψ + sin(ϕ)
            y = B*(-Ψ^2 + (τ - sin(ϕ))^2)/sin(ϕ)
        end
    end
    y            
end

function brode_pulse(x)
    -0.0279*x - 0.376*x^2 - 0.485x^3 + 0.596*x^4 - 0.1259x^5 
end

function visualize_bolt(lpath::Vector{NTuple{2,Vector{Float64}}})
    zmin = minimum([min(lp[1][3], lp[2][3]) for lp in lpath])
    zmax = maximum([max(lp[1][3], lp[2][3]) for lp in lpath])

    ymin = minimum([min(lp[1][2], lp[2][2]) for lp in lpath])
    ymax = maximum([max(lp[1][2], lp[2][2]) for lp in lpath])

    xmin = minimum([min(lp[1][1], lp[2][1]) for lp in lpath])
    xmax = maximum([max(lp[1][1], lp[2][1]) for lp in lpath])
    with_theme(theme_dark()) do 
        fig = Figure()
        ax = Axis3(fig[1,1],backgroundcolor=:black, aspect=(1,1,1))
        xlims!(ax, xmin,xmax)
        ylims!(ax, ymin,ymax)
        zlims!(ax, zmin,zmax)
        hidedecorations!(ax)
        ii = Observable(1)
        ls = lift(ii) do i
            [Point3f(p1)=>Point3f(p2) for (p1,p2) in lpath[1:i]]
        end
        
        linesegments!(ax, ls, color=:white)
        @async for i in 1:length(lpath)
            ii[] = i
            sleep(0.01)
            yield()
        end
        fig
    end
end
