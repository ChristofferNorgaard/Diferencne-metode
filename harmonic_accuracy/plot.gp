set terminal pdf size 14cm, 10cm
set output 'accuracy_plot.pdf'

# Titles and Labels
set title "Natančnost metode v primerjavi s koeficienti redov napak (M, r)" font ",14"
set xlabel "Koef. časovnega reda (M)" font ",12" offset 0,-1
set ylabel "Koeficient prostorskega reda (r)" font ",12" offset 0,-1
set zlabel "L2 Napaka" font ",12" rotate by 90 offset -1,0

# --- 1. Logarithmic Setup ---
# Set Z axis to log scale
set logscale z
# Set Color Bar (cb) to log scale so colors match the Z magnitude
set logscale cb

# --- 2. Dynamic Ranges ---
# [*:*] tells Gnuplot to look at the data min/max and scale automatically
set zrange [*:*]
set cbrange [*:*]

# --- 3. Formatting Numbers ---
# This makes labels look like 10^-5 instead of 0.00001
set format z "10^{%L}"
set format cb "10^{%L}"

# Grid and Style
set grid z
set view 60, 120
# 'relative 0' places the XY plane exactly at the bottom of the Z data
set xyplane relative 0 
set pm3d depthorder  # depthorder fixes visual glitches (sorts polygons by distance)

# Color Palette
# Blue (Low Error) -> Cyan -> Yellow -> Red (High Error)
# set palette defined (0 "blue", 1 "#00FFFF", 2 "#FFFF00", 3 "red")

# Plotting
splot 'accuracy_matrix.dat' using 1:2:3 with pm3d notitle, \
      'accuracy_matrix.dat' using 1:2:3 with points pt 7 ps 0.4 lc rgb "black" notitle, \
