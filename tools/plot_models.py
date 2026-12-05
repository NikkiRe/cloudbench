import csv
from pathlib import Path
import subprocess
root=Path(__file__).resolve().parents[1]/'results'
rows={}
for name in ['models','mlp']:
    with (root/(name+'.csv')).open() as f:
        for r in csv.DictReader(f):rows[r['scene'],r['method']]=r
commands=['set term pngcairo size 1450,650 font "DejaVu Sans,14"','set output "'+str(root/'models.png')+'"',
          'set multiplot layout 1,2','set style data histograms','set style histogram clustered','set style fill solid .85 noborder',
          'set ylabel "Бит / входное наблюдение"','set yrange [0:10]','set grid ytics','set key top right']
for title,col in [('Модель предустановлена','net_bpp'),('Одна доставка модели на выборку','bpp_plus_model')]:
    commands+=['set title "'+title+'"','plot '+', '.join('"-" u 2:xtic(1) t "'+s+'" lc rgb "'+c+'"' for s,c in [('Ангар 1','#23798d'),('Ангар 2','#665094'),('Пещера','#c57130')])]
    for scene in ['hangar_bag1','hangar_bag2','cave']:
        for method in ['Morton','offline','online','hybrid','MLP16']:
            commands.append(f'{method} {rows[scene,method][col]}')
        commands.append('e')
subprocess.run(['gnuplot'],input='\n'.join(commands+['unset multiplot'])+'\n',text=True,check=True)
