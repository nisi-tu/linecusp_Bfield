all:
	gfortran math.f90 calc_cusp_direct.f90 -O2 -g

do:
	make
	./a.out
	gnuplot plot_temp.gp
	evince graph.pdf &

output:
	gfortran output.f90 -o output.out
	./output.out
			
clean:
	rm -f *.out *.dat *.csv *.mod *.pdf fort.*
