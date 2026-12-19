# Every number the manuscript quotes in its text, written as LaTeX macros to paper_numbers.tex.
# It reads only the published CSV files and environment.txt, so it runs after a full run and in
# `reproduce.sh plot`. The assertions guard the qualitative statements the text makes about them.
include("io.jl")
include("tex.jl")
include("walls.jl")

readcsv(name) = table(joinpath(DATA,name*".csv"))
fixed(x,d) = @sprintf("%.*f",d,x)
# s significant figures, keeping trailing zeros (0.047496 -> 0.04750).
sig(x,s) = fixed(x,max(0,s-1-floor(Int,log10(abs(x)))))
dollars(x) = "\$$x\$"
# "a, b, and c" (oxford) or "a, b and c", each item in math mode.
function listing(items; oxford=true)
    items = dollars.(items)
    length(items)==1 && return items[1]
    length(items)==2 && return items[1]*" and "*items[2]
    join(items[1:end-1],", ")*(oxford ? ", and " : " and ")*items[end]
end
thousands(n) = replace(string(n),r"(?<=\d)(?=(\d{3})+$)"=>"{,}")
const WORDS = Dict(1=>"one",2=>"two",3=>"three",4=>"four",5=>"five",6=>"six",7=>"seven",8=>"eight",
                   9=>"nine",10=>"ten")
sizes_text(list) = dollars("N="*join(list,","))
macros = Pair{String,String}[]
put(key,value) = push!(macros,key=>string(value))

# Sizes of the exact study.
sizes = readcsv("size_dependence")
exact = Int.(sizes[:,1])
@assert exact==collect(EXACT_SIZES)
put("ExactSizeRange",dollars("N=$(first(exact))")*"--"*dollars(last(exact)))
put("ExactSizeList",sizes_text(exact))
put("ExactSizeCount",WORDS[length(exact)])
put("WallSizeList",sizes_text(WALL_SIZES))

# Stationary discrepancies (Table III) and the statements the text makes about them.
neel,ghz,w = sizes[:,2],sizes[:,3],sizes[:,4]
@assert issorted(neel) && issorted(ghz,rev=true)
@assert !issorted(w) && !issorted(w,rev=true)
put("WMinimumSize",exact[argmin(w)])
put("NeelFirst",sig(neel[1],4)); put("NeelLast",sig(neel[end],4))
put("GHZFirst",sig(ghz[1],4))
put("GHZLast",ghz[end]<1e-3 ? sci(ghz[end],2) : sig(ghz[end],4))

# Reflection parity of the W preparation (Table IV) and the uniform mixture of matchings.
reflection = readcsv("reflection_parity")
reduction = reflection[:,5]
@assert all(>(0),reduction)
put("ReflectionReductionRange","$(round(Int,minimum(reduction)))--$(round(Int,maximum(reduction)))\\%")
metrics = readcsv("exact_metrics")
mix = Dict(Int(r[1])=>r[10] for r in eachrow(metrics))
red = Dict(Int(r[1])=>r[5] for r in eachrow(reflection))
@assert abs(mix[10]-red[10])<0.5 && red[8]>mix[8]+10   # "at ten spins ... almost", "at eight spins ... larger"

# GHZ bounds of the size study.
checks = readcsv("revision_checks")
saturated(x) = x==0.5 ? "0.5" : fixed(x,4)
put("GHZOverlapBounds",listing(fixed.(checks[:,2],4)))
put("GHZMomentBounds",listing(saturated.(checks[:,3])))

# Neel representatives with q=N/2 domain walls.
wallrows = readcsv("domain_walls")
half = [wallrows[(wallrows[:,1].==n) .& (wallrows[:,2].==n÷2),4][1] for n in WALL_SIZES]
put("WallHalfList",listing(fixed.(half,5)))

# N=8 dynamics: magnetization errors on the output grid.
series = Dict(s=>readcsv(s) for s in STATES)
put("GridPoints",size(series["neel"],1))
for (s,key) in (("neel","Neel"),("ghz","GHZ"),("w","W"))
    put("MagErr$key",sig(maximum(abs,series[s][:,2]-series[s][:,3]),4))
end
put("MagCorrMax",sci(maximum(maximum(abs,x[:,2]-x[:,4]) for x in values(series)),1))

# N=8 time averages at T, infinite-time limits and step doubling.
limits = Dict(s=>vec(readcsv("limit_$s")) for s in ("neel","ghz","w"))
T = unique(l[3] for l in values(limits))
@assert length(T)==1
put("AverageWindow",@sprintf("%g",T[1]))
for (s,key) in (("neel","Neel"),("ghz","GHZ"),("w","W"))
    l = limits[s]
    @assert abs(l[2]-sizes[exact.==8,Dict("neel"=>2,"ghz"=>3,"w"=>4)[s]][1])<1e-12
    put("Limit$key",fixed(l[2],6))
    put("AvgDist$key",fixed(l[4],5))
    put("AvgPred$key",fixed(l[6],5))
    key=="GHZ" && put("MeansDistGHZ",fixed(l[5],5))
end
put("StepChangeDist",sci(maximum(l[7] for l in values(limits)),2))
put("StepChangePred",sci(maximum(l[8] for l in values(limits)),2))

# Equilibration estimate at N=8 (columns: T, levels, gaps, bandwidth, f_floor, rhs_floor, ...).
eq = vec(readcsv("equilibration_N8"))
rhs = readcsv("effective_dimensions")[2,:]
put("EqLevels",Int(eq[2])); put("EqGaps",thousands(Int(eq[3]))); put("EqBandwidth",fixed(eq[4],2))
put("EqFloor",round(Int,eq[5])); put("EqFloorRHS",fixed(eq[6],1))
put("EqRHSMin",sig(minimum(rhs),2)); put("EqRHSMax",sig(maximum(rhs),2))

# Haar sampling at N=8 (Figs. 7 and 8) and the independent replicas.
haar = readcsv("haar")
put("HaarSeed",HAAR_SEED); put("ReplicaSeed",REPLICA_SEED)
put("FrobeniusPeaks",listing(fixed.(vec(maximum(haar[:,2:4],dims=1)),5)))
put("ColumnTVPeaks",listing(fixed.(vec(maximum(haar[:,5:7],dims=1)),5)))
scaling = readcsv("haar_scaling")
@assert scaling[:,1]==collect(KS) && all(==(256),scaling[:,2])
put("ReplicaCount",Int(scaling[1,2]))
deviation = abs.(scaling[:,3]-scaling[:,4])
ratio = deviation./scaling[:,5]
put("HaarEmpiricalRMS",listing(sci.(scaling[:,3],3),oxford=false))
put("HaarExactRMS",listing(sci.(scaling[:,4],3),oxford=false))
put("HaarSE",listing(sci.(scaling[:,5],1),oxford=false))
put("HaarDeviation",listing(sci.(deviation,1),oxford=false))
put("HaarDeviationSE",listing(fixed.(ratio,1),oxford=false))
within = ceil(Int,maximum(ratio))
put("HaarWithin",WORDS[within]*(within==1 ? " standard error" : " standard errors"))

# Monte Carlo at N=PAPER_N, t=1: bounds, sample counts, pairs and propagation.
n = PAPER_N
d = binomial(n,n÷2)
put("CentralSectorDim",thousands(d)); put("HilbertDim",thousands(2^n))
put("MCSeedBase",SEED)
mcsummary = table(joinpath(MC,"summary.csv"))
rows = mcsummary[mcsummary[:,1].==n,:]
uniform = 1/(2sqrt(2(d+1)))
@assert isapprox(rows[1,5],uniform,rtol=1e-12)
put("UniformBoundTwo",sci(uniform,2))
put("ColumnBoundTwo",sci(sqrt(n/(2(d+1)))/2,2))
# Smallest K whose RMS total-variation bound (1/2)sqrt(n/(K(d+1))) is at most 1e-3.
K = ceil(Int,n/(4e-6*(d+1)))
@assert K in rows[:,6]
put("ColumnSamples",K)
# Proposition 3: 2||H|| <= 2R, rounded up, and the uniform-in-time failure probability.
R = maximum(abs(diagonal(x,n,H0,1.0)) for x in 0:(1<<n)-1) + n*G
width = ceil(20R)/10
put("SpectralWidthBound",fixed(width,1))
put("UniformTimeProbability",sci(2(n+1)*(ceil(width/0.02)+1)*exp(-2(d-1)*0.02^2/4),0))
dir = joinpath(MC,"N$n")
pairtv = table(joinpath(dir,"pairs.csv"))
order = sortperm(pairtv[:,4])
k = size(pairtv,1)
@assert iseven(k)
tied = sort(Int.(pairtv[order[[k÷2,k÷2+1]],1]))
@assert first(tied)==Int(table(joinpath(dir,"selection.csv"))[1])
put("TiedPairs","$(tied[1]) and $(tied[2])")
parts = sort(filter(f->startswith(f,"trajectories_"),readdir(dir)))
degree = unique(reduce(vcat,[table(joinpath(dir,f))[:,3] for f in parts]))
@assert length(degree)==1
put("ChebyshevDegree",Int(degree[1])); put("ChebyshevTolerance","10^{$(round(Int,log10(CHEB_TOL)))}")

# Software and hardware of the run.
env = read(joinpath(OUT,"environment.txt"),String)
grab(re,default) = (m = match(re,env); m === nothing ? default : m[1])
put("JuliaVersion",grab(r"Julia Version (\S+)","unknown"))
put("CUDAVersion",grab(r"\] CUDA v(\S+)","none"))
put("GPUModel",grab(r"\d+: (NVIDIA [^(]+?) \(","CPU"))

atomic_write(joinpath(OUT,"paper_numbers.tex")) do io
    println(io,"% Written by src/numbers.jl from the published CSV files. Do not edit by hand.")
    for (key,value) in macros
        @assert occursin(r"^[A-Za-z]+$",key) "invalid macro name $key"
        println(io,"\\newcommand{\\$key}{$value}")
    end
end
println("Wrote ",length(macros)," macros to paper_numbers.tex")
