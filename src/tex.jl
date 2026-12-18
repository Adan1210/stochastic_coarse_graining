function write_tables(dest,sizes,reflection)
    atomic_write(joinpath(dest,"size_table.tex")) do io
        println(io,raw"\newcommand{\PaperSizeRows}{%")
        for row in sizes
            @printf(io,"%d & %.6f & %.6f & %.6f ",row[1:4]...)
            println(io,"\\\\")
        end
        println(io,"}")
    end
    atomic_write(joinpath(dest,"Table_IV_Reflection.tex")) do io
        println(io,raw"""
\begin{table}[b]
\centering
\caption{Stationary total-variation distances for the original and reflection-parity-preserving representatives of the $W$ preparation. The absolute and relative reductions are also reported.}
\label{tab:reflection_parity}
\begin{tabular}{rcccc}
\toprule
$N$ & $D_{\mathrm{TV}}^\omega(\tau_1)$ & $D_{\mathrm{TV}}^\omega(\tau_1^{(+)})$ & $\Delta D_{\mathrm{TV}}$ & Reduction (\%) \\
\midrule""")
        for row in reflection
            @printf(io,"%d & %.8f & %.8f & %.8f & %.2f ",row...)
            println(io,"\\\\")
        end
        println(io,raw"""
\bottomrule
\end{tabular}
\end{table}""")
    end
end

function sci(x,digits=2)
    a,b = split(@sprintf("%.*e",digits,x),'e')
    return a * raw"\times10^{" * string(parse(Int,b)) * "}"
end

function benchmark_tex(dest,rows,chosen,tv,sd)
    k,n = size(rows,1),size(rows,2)-9
    checked = rows[rows[:,6].==1,:]
    ids = join(Int.(checked[:,1]),", ")
    delta = sci(maximum(checked[:,8]))
    peak = sci(maximum(sd))
    norm_error = sci(maximum(rows[:,5]))
    preset = SMOKE ? "smoke" : "production"
    atomic_write(joinpath(dest,"paper_results.tex")) do io
        for (key,value) in (
            "NReference"=>k, "NPairs"=>k÷2, "ReferenceBound"=>sci(1/(2sqrt(k*(binomial(n,n÷2)+1)))),
            "PairMedian"=>sci(median(tv),4), "SelectedTV"=>sci(tv[chosen],4), "PeakPairRMSE"=>peak,
            "BenchmarkOrigin"=>"The $preset ensemble contains $k trajectories. Pair $chosen comprises inputs $(2chosen-1) and $(2chosen).",
            "BenchmarkChecks"=>"Two half steps of Chebyshev propagation for inputs $ids gave a maximum total-variation change of \$$delta\$. The largest absolute probability-sum defect was \$$norm_error\$.",
            "BenchmarkFiles"=>"The archive contains $k ordered readout vectors and $(k÷2) disjoint pair distances. The sample standard deviation uses divisor $(k÷2-1).",
            "FigurePreset"=>preset)
            println(io,"\\newcommand{\\$key}{$value}")
        end
    end
end
