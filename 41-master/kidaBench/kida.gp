# set terminal png size 1280,760 enhanced {no}color font 'Helvetica,14'
# set output 'PS_1e4.png'
set terminal postscript eps enhanced color font 'Helvetica,16'

set xrange [0:5]
set key bottom right Left title ''

set title " Re = 1000 and Ma = 0.05"
set output 'kida.eps'
p '1024_PS_1e3.dat' u 1:2 w p ps 2 pt 7 t "PS - 1024",\
  'normalLB.txt' u 1:7 w lp t "Normal LB - 256",\
  'serialEntropic.data' u 1:7 w lp t "Serial Entropic - 256",\
  'entropic_simd.data' u 1:7 w lp t "SIMD Entropic - 256",\
  'simd_isothermal.data' u 1:7 w lp t "SIMD Entropic - isothermal"

