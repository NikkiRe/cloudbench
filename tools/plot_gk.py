"""Aggregate independent snapshot runs and plot rate versus geometry error."""
import csv
import subprocess
from collections import defaultdict
from pathlib import Path
from statistics import mean
root=Path(__file__).resolve().parents[1]/'results'
groups=defaultdict(list)
for r in csv.DictReader((root/'gk.csv').open()):
    groups[r['dataset'],r['codec'],r['side_m']].append(r)
commands=['set term pngcairo size 1380,640 font "DejaVu Sans,14"','set output "'+str(root/'gk.png')+'"',
          'set multiplot layout 1,2','set xlabel "Бит TCP/IP на входное наблюдение"',
          'set ylabel "Средняя D1 RMSE по окнам, см"','set grid','set key top right']
with (root/'gk_summary.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['dataset','codec','side_m','net_bpp','mean_window_rmse_cm','max_hausdorff_m','mean_enc_ms','mean_dec_ms','retained_pct'])
    series=defaultdict(list)
    for (scene,codec,side),rows in groups.items():
        assert len(rows)==3
        n=sum(int(r['input']) for r in rows)
        rate=sum(float(r['net_bpp'])*int(r['input']) for r in rows)/n
        err=100*mean(float(r['rmse_m']) for r in rows)
        series[scene,codec].append((rate,err))
        w.writerow([scene,codec,side,rate,err,max(float(r['hausdorff_m']) for r in rows),*[mean(float(r[k]) for r in rows) for k in ('enc_ms','dec_ms')],100*sum(int(r['output']) for r in rows)/n])
for scene,title in [('hangar_bag1','Ангар'),('cave','Пещера')]:
    commands+=['set title "'+title+'"','plot "-" w lp lw 3 pt 7 title "Morton", "-" w lp lw 3 pt 9 title "PCA + JPEG"']
    for codec in ('Voxel','Patches'):
        commands.extend(f'{x} {y}' for x,y in sorted(series[scene,codec]))
        commands.append('e')
subprocess.run(['gnuplot'],input='\n'.join(commands+['unset multiplot'])+'\n',text=True,check=True)
