OBJ=PE_brush.o
PE_brush:$(OBJ)
	cc -O2 $(OBJ) -o PE_brush -lm -L/share/apps/software/fftw-3.3.8/lib -lfftw3
PE_brush.o:PE_brush.c
	cc -O -c PE_brush.c


