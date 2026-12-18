include("common.jl")
const ROOT = dirname(@__DIR__)
const OUT = get(ENV,"SCG_OUTPUT",joinpath(ROOT,"gallery"))
const DATA = joinpath(OUT,"data")
const MC = joinpath(DATA,"montecarlo")
const STATES = ("down","up","neel","ghz","w")
const KS = (100,1000,10000)

function table(path)
    open(path) do io
        fields = split(readline(io),',')
        rows = [parse.(Float64,split(line,',')) for line in eachline(io)]
        @assert all(length(r)==length(fields) for r in rows)
        return permutedims(reduce(hcat,rows))
    end
end

function save(name,header,values; dest=DATA)
    @assert length(split(header,',')) == size(values,2)
    atomic_write(joinpath(dest,name*".csv")) do io
        println(io,header)
        for row in eachrow(values)
            csv(io,row...)
        end
    end
end
