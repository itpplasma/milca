# usage: julia -t 16 --project=GPEC.jl gpec_vacuum.jl EDGE NTHETA NZETA WALL
# Eigenvalues of GPEC.jl's 3D vacuum matrix for m = -6 to 6 and three n of each mode family.
# EDGE: xm, xn, rmnc and zmns of the last surface of a wout file, one harmonic per line.
using GeneralizedPerturbedEquilibrium, DelimitedFiles, LinearAlgebra, Printf
V = GeneralizedPerturbedEquilibrium.Vacuum
e = readdlm(ARGS[1]); mt=parse(Int,ARGS[2]); nz=parse(Int,ARGS[3]); wall=parse(Float64,ARGS[4]); nfp=5
x=Float64[]; y=Float64[]; z=Float64[]
for j in 0:nz-1, i in 0:mt-1
    th=2pi*i/mt; ze=2pi*j/(nz*nfp)
    a=e[:,1].*th .- e[:,2].*ze
    R=sum(e[:,3].*cos.(a)); push!(x,R*cos(ze)); push!(y,R*sin(ze)); push!(z,sum(e[:,4].*sin.(a)))
end
for ns in ([-5,0,5],[-4,1,6],[-3,2,7])
    inp=V.VacuumInput(x=x,y=y,z=z,mtheta_in=mt,nzeta_in=nz,m_modes=collect(-6:6),n_modes=ns,mtheta=mt,nzeta=nz,nfp=nfp)
    ws=wall>0 ? V.WallShapeSettings(shape="conformal",standoff_fraction=wall,equal_arc_wall=false) : V.WallShapeSettings()
    r=V.compute_vacuum_response(inp,ws)
    ev=eigvals(Hermitian(r.wv))
    println("EV ",ns[2]," ",mt," ",nz," ",wall," ",join([@sprintf("%.10e",v) for v in ev]," "))
end
