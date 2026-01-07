set terminal pdf size 14cm, 10cm
set output 'gaussian_accuracy.pdf'

set title "Napaka metod za reševanje Gaussovega valovnega paketa (N=2000)" font ",14"
set xlabel "Koeficient časovnega reda (M)" font ",12" offset 0,-1
set ylabel "Koef. prostorskega reda (r)" font ",12" offset 0,-1
set zlabel "L2 Napaka" font ",12" rotate by 90 offset -1,0

# Logarithmic scaling for Z and Color
set logscale z
set logscale cb

# Dynamic Range: Let Gnuplot find min/max
set zrange [*:*]
set cbrange [*:*]

# Format numbers as powers of 10
set format z "10^{%L}"
set format cb "10^{%L}"

# Grid and 3D View
set grid z
set view 60, 130  # Adjusted angle to see the "valley"
set xyplane relative 0
set pm3d depthorder

# Color Palette: Blue (Low Error) -> Red (High Error)
set palette defined (0 "#000080", 1 "blue", 2 "cyan", 3 "yellow", 4 "red")

splot 'gaussian_accuracy.dat' using 1:2:3 with pm3d notitle, \
      'gaussian_accuracy.dat' using 1:2:3 with points pt 7 ps 0.4 lc rgb "black" notitle
