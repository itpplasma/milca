# usage: julia -t 8 --project=GPEC.jl gpec_vacuum_axisymmetric.jl EDGE NTHETA NZETA
# Vacuum matrices of GPEC.jl for one n of an axisymmetric edge, m = -6 to 6, without a wall and with the
# ideal wall whose harmonics it writes to wall.txt, a wall_file of mhd_stability. Its 2D matrix has no n = 0
# and a larger error, so the 3D one runs with one plane of data.
# EDGE: xm, xn, rmnc and zmns of the last surface of a wout file, one harmonic per line.
using GeneralizedPerturbedEquilibrium, DelimitedFiles, Printf
V = GeneralizedPerturbedEquilibrium.Vacuum
e = readdlm(ARGS[1]); mt = parse(Int, ARGS[2]); nz = parse(Int, ARGS[3])
th = 2pi .* (0:mt-1) ./ mt
R = [sum(e[:,3] .* cos.(e[:,1] .* t)) for t in th]
Z = [sum(e[:,4] .* sin.(e[:,1] .* t)) for t in th]
c, a, k, d, w, h = 0.98, 0.5, 1.45, 0.3, 0.05, 0.02
dee = V.ModDeeWall(minor_radius=a, half_thickness=h, elongation=k, center_offset=c, triangularity=d,
    corner_sharpness=w, equal_arc_wall=false)
t = 2pi .* (0:4095) ./ 4096
Rw = c .+ a .* cos.(t .+ d .* sin.(t))
Zw = k*a .* sin.(t .+ w .* sin.(2 .* t)) .+ h .* sin.(2 .* t)
open("wall.txt", "w") do f
    for m in 0:24
        @printf(f, "%d 0 %.16e %.16e\n", m, (m == 0 ? 1 : 2)*sum(Rw .* cos.(m .* t))/4096, 2*sum(Zw .* sin.(m .* t))/4096)
    end
end
for n in (1, 0), (name, wall) in (("free", nothing), ("wall", dee))
    input = V.VacuumInput(x=R, z=Z, ν=zeros(mt), mtheta_in=mt, nzeta_in=1, m_modes=collect(-6:6), n_modes=[n],
        mtheta=mt, nzeta=nz)
    W = V.compute_vacuum_response(input, wall).wv
    writedlm("gpec-$n-$name.txt", hcat([[real(W[:,j]) imag(W[:,j])] for j in 1:13]...))
end
