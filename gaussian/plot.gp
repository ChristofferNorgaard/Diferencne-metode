set terminal pdf size 14cm, 10cm
set output 'gaussian_evolution.pdf'

# Titles and Labels
set title "Časovni razvoj gaussovega valovnega paketa" font ",14"
set key off
unset colorbox

set xlabel "Pozicija (x)" font ",12" offset 0,-1
set ylabel "Čas (t)" font ",12" offset 0,-1
set zlabel "|Ψ(x,t)|²" font ",12" rotate by 90 offset -1,0

# Ranges
set xrange [-0.5:1.5]
# Automatically scale Y to number of snapshots
set yrange [*:*]
set zrange [0:0.03] # Peak is higher for narrow gaussian

# Grid and Style
set grid
set view 50, 20
set xyplane at 0
set pm3d
set style fill transparent solid 0.6 border -1

# Color Palette (Deep Blue to Bright Yellow)
set palette defined (0 "#000080", 0.5 "#2080FF", 1 "#FFFF00")

# Plotting
# We use the fact that Column 1 is X, and Cols 2... are time
# 'stats' gets the number of columns to loop correctly
stats 'gaussian_evolution.dat' nooutput

splot for [i=STATS_columns:2:-1] 'gaussian_evolution.dat' \
    using 1:(i):(column(i)) \
    with filledcurves notitle
