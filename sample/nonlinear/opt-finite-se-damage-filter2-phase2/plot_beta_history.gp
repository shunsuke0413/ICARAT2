# Run from this directory: gnuplot plot_beta_history.gp
# Optional output: gnuplot -e "format='svg'" plot_beta_history.gp
if (!exists("format")) format = "png"
if (format eq "svg") {
    set terminal svg size 1100,750 dynamic enhanced font "Arial,22"
    set output "beta_gray_history.svg"
} else {
    set terminal pngcairo size 1650,1125 enhanced font "Arial,22"
    set output "beta_gray_history.png"
}
set datafile separator comma
set multiplot layout 2,1 title "Projection history (evaluated designs)"
set grid xtics ytics
set xrange [1:*]
set yrange [0:*]
set key top left
set xlabel "Optimization iteration"
set ylabel "Beta used in analysis"
plot "optimization_diagnostics.csv" using (column("step")):(column("beta")) \
    with lines linewidth 4 linecolor rgb "#2563eb" title "Beta"
set ylabel "Gray-level indicator M_{nd} (%)"
set yrange [0:105]
set key top right
plot "optimization_diagnostics.csv" using (column("step")):(column("gray_level")) \
    with lines linewidth 4 linecolor rgb "#d97706" title "M_{nd}", \
    5 with lines linewidth 2 dashtype 2 linecolor rgb "#777777" title "M_{nd} = 5 (reference)"
unset multiplot
unset output
