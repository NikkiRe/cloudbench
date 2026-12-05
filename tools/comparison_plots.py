"""Draw the external comparison and the independent voxelization audit."""
import csv
import subprocess
from collections import defaultdict
from pathlib import Path
import sys
results=Path(sys.argv[1])
with (results/'published.csv').open() as f:
    published=list(csv.DictReader(f))
with (results/'voxelization.csv').open() as f:
    levels=defaultdict(list)
    for row in csv.DictReader(f):levels[int(row['depth'])].append(row)

commands=[
    'set term pngcairo size 1650,620 font "DejaVu Sans,14" noenhanced',
    f"set output '{results}/comparison.png'",
    'set multiplot layout 1,3 margins 0.06,0.98,0.16,0.82 spacing 0.09,0.1',
    'set border 3; set tics nomirror; set grid ytics lc rgb "#d8dfe3"; set key top left',
    'set title "KITTI 00 · кадры 00 и 25"',
    'set xlabel "бит / точку"; set ylabel "Chamfer, по статье"',
    'set xrange [0.8:2.7]; set yrange [0:0.27]',
    'plot "-" u 1:2 w p pt 7 ps 2 lc rgb "#147483" t "Draco", "-" u 1:2 w p pt 9 ps 2 lc rgb "#ab4e23" t "OctAttention"']
for codec in ('Draco','OctAttention'):
    commands.extend(r['bpp_geometry']+' '+r['chamfer_reported'] for r in published if r['codec']==codec)
    commands.append('e')
commands+=['set title "KITTI 00 · время на кадр 00"','set xlabel ""; set ylabel "мс, логарифмическая шкала"',
           'set xtics ("кодирование" 0, "декодирование" 1); set xrange [-0.5:1.5]',
           'set logscale y; set yrange [1:30000]; set format y "%g"; unset key',
           'plot "-" u 1:2 w p pt 7 ps 2 lc rgb "#147483", "-" u 1:2 w p pt 9 ps 2 lc rgb "#ab4e23"']
for row in published[:2]:
    commands+=['0 '+row['encode_ms'],'1 '+row['decode_ms'],'e']
commands+=['set title "Ангар 1 · слияния при квантовании"','set ylabel "% различных XYZ в блоке"',
           'set xlabel "глубина сетки, бит"; set xrange [7:17]; set xtics (8,10,12,16); set yrange [0.0001:100]',
           'plot "-" u 1:2 w linespoints lw 2 pt 7 ps 1.4 lc rgb "#5647a7"']
for level,rows in levels.items():
    loss=sum(int(r['merged_unique']) for r in rows)/sum(int(r['unique_xyz']) for r in rows)
    commands.append(f'{level} {100*loss}')
commands+=['e','unset multiplot']
subprocess.run(['gnuplot'],input='\n'.join(commands)+'\n',text=True,check=True)
