# Output settings
set terminal pdf size 14cm, 10cm
set output 'harmonic_oscillator_fail.pdf'

# Title and Labels
set title "Koherenčno stanje v harmonskem potencialu \n Premajhna natančnost metode" font ",14"
set key off
unset colorbox

# Axis Labels
# "t" in your request maps to Position x
# "A" in your request maps to Time
set xlabel "Pozicija (x)" font ",12" offset 0,-1
set ylabel "Čas (t)" font ",12" offset 0,-1
set zlabel "|Ψ(x,t)|²" font ",12" rotate by 90 offset -1,0

# Ranges
# X: Position range from simulation (-10 to 10)
set xrange [-8:8]
# Y: Time snapshots (we saved about 40 snapshots)
set yrange [360:400]
# Z: Probability amplitude
set zrange [0:0.08]

# Grid and Camera Style
set grid
set view 60, 30  # Adjusted view for better perspective
set xyplane at 0
set pm3d
# Transparency helps see curves behind others
set style fill transparent solid 0.7 border -1

# Color palette (Blue to Red)
set palette defined (0 "#000080", 0.5 "#A020F0", 1 "#FFD700")

# Plot command
# We loop from the last column back to the first to handle occlusion correctly in 3D
# 'quantum_evolution.dat' has x in Col 1. Data starts at Col 2.
# i represents the Snapshot Index.
# using 1 : (y_position) : (z_value)

splot for [i=400:360:-1] 'quantum_evolution.dat' \
    using 1:(i):(column(i+2)) \
    with filledcurves notitle
