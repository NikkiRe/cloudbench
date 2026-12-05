import csv
import subprocess
from pathlib import Path
root=Path(__file__).resolve().parents[1]/'results'
rows=list(csv.DictReader((root/'combinations.csv').open()))
cmd=['set term pngcairo size 1380,640 font "DejaVu Sans,14" noenhanced',f"set output '{root}/combinations.png'",
     'set multiplot layout 1,2','set style data histograms','set style histogram clustered gap 1','set style fill solid .85 noborder',
     'set ylabel "Бит на входное наблюдение, TCP/IP"','set grid ytics','set key top right',
     'set yrange [0:*]','set arrow from graph 0,first 2 to graph 1,first 2 nohead dt 2']
for name,title in [('hangar_bag1','Ангар'),('cave','Пещера')]:
    cmd.append(f'set title "{title} · только новые ячейки"')
    cmd.append('plot "-" using 2:xtic(1) title "5 см" lc rgb "#277e89", "-" using 2:xtic(1) title "10 см" lc rgb "#69519e"')
    for cm in ['5','10']:
        for method in ['Morton','SiblingMasks','PlaneTiles']:
            r=next(r for r in rows if (r['dataset'],r['rate'],r['incremental'],r['step_cm'],r['zlib_level'],r['method'])==(name,'1000000','1',cm,'6',method))
            cmd.append(f"{method} {r['net_bpp']}")
        cmd.append('e')
subprocess.run(['gnuplot'],input='\n'.join(cmd+['unset multiplot'])+'\n',text=True,check=True)
