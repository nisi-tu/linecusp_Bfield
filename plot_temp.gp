set term pdfcairo color enh font "Arial,12"
set output "graph.pdf"
set nogrid
set colorsequence classic


N_mag = 12
kado(n)  = sprintf("Mpos_plot%02d.dat",n)

# B(r)
set xlabel "x (mm)"
set ylabel "|B| (Tesla)"
plot "fort.202" u ($1*1e3):2 w l t "B(r)"

# magnet configuration
set size ratio -1
set xlabel "x (mm)"
set ylabel "y (mm)"
set zlabel "z (mm)"

splot \
for [i=1:N_mag/2+1] kado(2*i-1) u ($1*1000):($2*1000):($3*1000) w lp ps 0.1 pt 6 lc "blue" notitle,\
for [i=1:N_mag/2+1] kado(2*i)   u ($1*1000):($2*1000):($3*1000) w lp ps 0.1 pt 6 lc "red" notitle

set object 1 circle at 0,0 size 26

plot \
for [i=1:N_mag/2+1] kado(2*i-1) u ($1*1000):($2*1000) w lp ps 0.1 pt 6 lc "blue" notitle,\
for [i=1:N_mag/2+1] kado(2*i) u ($1*1000):($2*1000) w lp ps 0.1 pt 6 lc "red" notitle

unset object
set palette defined ( -1 '#ffffff', 0 '#000090',1 '#000fff',2 '#0090ff',3 '#0fffee',4 '#90ff70',5 '#ffee00',6 '#ff7000',7 '#ee0000',8 '#7f0000')
set pm3d interpolate 4,4
set cblabel "|B| (Tesla)"

set pm3d
splot "fort.201" u ($1*1000):($2*1000):4 w pm3d notitle

set pm3d map
splot "fort.201" u ($1*1000):($2*1000):4 notitle
