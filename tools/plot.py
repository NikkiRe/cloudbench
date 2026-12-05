"""Plot native benchmark CSV using gnuplot (PNG, suitable for slides)."""
import argparse
import csv
import subprocess
from pathlib import Path


def quoted(s):
    return "'" + str(s).replace("'", "''") + "'"


def plots(rows, names, out):
    codecs=list(dict.fromkeys(r['codec'] for r in rows))
    palette=['#596579','#177e89','#ba5d0c','#5647a7','#a4385a']
    styles='\n'.join(f"set style line {i+1} lc rgb '{c}' pt {p} ps 1.65" for i,(c,p) in
                     enumerate(zip(palette,[7,5,9,13,11])))
    panels=[('bpp','Размер потока на входную точку','бит / входную точку','60k'),
            ('encode_mpps','Скорость кодера','млн входных точек / с','60k'),
            ('network_mbps','Поток TCP/IP при 60 тыс. точек/с','Мбит/с','60k'),
            ('e2e_p95_ms','Задержка p95 при всплесках','мс, от начала набора блока','burst')]
    commands=['set terminal pngcairo size 1650,1000 font "DejaVu Sans,14" noenhanced',
              'set output '+quoted(out),'set multiplot layout 2,2 margins 0.075,0.98,0.13,0.90 spacing 0.095,0.14',
              'set grid ytics lc rgb "#d4dce4"','set border 3','set tics nomirror',
              'set logscale y','set format y "%g"','set key outside top center horizontal samplen 1',
              'set xrange [-0.55:'+str(len(names)-.45)+']',styles]
    ticks=', '.join(f'{quoted(name)} {i}' for i,name in enumerate(names))
    for metric,title,unit,profile in panels:
        commands.extend(['set title '+quoted(title),'set ylabel '+quoted(unit),f'set xtics ({ticks})',
                         'unset arrow','unset label'])
        if metric in ('bpp','network_mbps'):
            limits=[(2,'2'),(100/3,'33,3')] if metric=='bpp' else [(2,'2 Мбит/с')]
            for j,(limit,_) in enumerate(limits,1):
                commands.append(f"set arrow {j} from graph 0,first {limit} to graph 1,first {limit} nohead dt 2 lc rgb '#505050'")
        commands.append('plot '+', '.join(f"'-' using 1:2 with points ls {j+1} title {quoted(codec)}"
                                         for j,codec in enumerate(codecs)))
        for j,codec in enumerate(codecs):
            for i,name in enumerate(names):
                row=next(r for r in rows if r['dataset']==name and r['codec']==codec and r['profile']==profile)
                commands.append(f"{i+(j-(len(codecs)-1)/2)*.095} {row[metric]}")
            commands.append('e')
    commands.append('unset multiplot')
    subprocess.run(['gnuplot'],input='\n'.join(commands)+'\n',text=True,check=True)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('csv',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('datasets',nargs='*')
    a=p.parse_args()
    with a.csv.open() as src: data=list(csv.DictReader(src))
    plots(data,a.datasets or list(dict.fromkeys(r['dataset'] for r in data)),a.output)
