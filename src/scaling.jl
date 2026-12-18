# Reference power laws anchored at the first W measurement.
function reference_curves(path,sizes,w0)
    open(path,"w") do io
        println(io,"N,power_0.5,power_1,power_2")
        for n in sizes
            println(io,join((n,(w0*(first(sizes)/n)^a for a in (0.5,1,2))...),','))
        end
    end
end
