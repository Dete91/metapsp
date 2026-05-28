#!/bin/sh
# Like replot.sh, but emits one PNG per plot block to <prefix>_NN.png
# Usage: replot_png.sh <prefix>
# Reads <prefix>.out and produces <prefix>_01.png, <prefix>_02.png, ...

INFILE=$1.dat
OUTFILE=$1.out
GNUFILE=$$.scr
PLOTFILE=$1.plot
TEMP=$$.tmp

awk 'BEGIN{out=0};/GNUSCRIPT/{out=0}; {if(out == 1) {print}};\
    /DATA FOR PLOTTING/{out=1}' $OUTFILE >$PLOTFILE

awk 'BEGIN{out=0};/END_GNU/{out=0}; {if(out == 1) {print}};\
    /GNUSCRIPT/{out=1}' $OUTFILE >$TEMP

# Rewrite the gnu script for PNG output:
#   - swap wxt -> pngcairo
#   - inject "set output ..." before each plot title
#   - replace each "pause -1 ..." with "unset output"
sed -e s/t1/$PLOTFILE/ $TEMP | sed -e s/t2/$1/ | \
awk -v prefix="$1" '
    BEGIN { n = 0 }
    /set term wxt/ { sub(/wxt/, "pngcairo"); print; next }
    /set title/    { n++; printf "set output \"%s_%02d.png\"\n", prefix, n; print; next }
    /^pause/       { print "unset output"; next }
                   { print }
' >$GNUFILE

gnuplot $GNUFILE

rm $GNUFILE $TEMP $PLOTFILE
