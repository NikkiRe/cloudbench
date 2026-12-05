import csv
import subprocess
from pathlib import Path
root=Path(__file__).resolve().parents[1]/'results'
rows={(r['dataset'],r['layout']):r['payload_bpp'] for r in csv.DictReader((root/'order.csv').open())}
commands=['set term pngcairo size 1350,620 font "DejaVu Sans,14" noenhanced',f"set output '{root}/order.png'",'set multiplot layout 1,2',
          'set style data histograms','set style histogram clustered','set style fill solid .85 noborder','set ylabel "Бит zlib на входное наблюдение"','set yrange [0:*]','set grid ytics']
for title,modes,labels in [('Новые ячейки карты, 5 см',['map_fixed_arrival','map_fixed_xyz','map_fixed_morton','map_gap_morton'],['Вход','XYZ','Morton','Morton+Δ']),
                           ('Полные записи Livox',['records_arrival','records_xyz','records_morton','lanes_arrival','lanes_morton'],['Вход','XYZ','Morton','Байты','Morton+байты'])]:
    commands.extend([f'set title "{title}"','plot "-" u 2:xtic(1) title "Ангар" lc rgb "#277e89", "-" u 2:xtic(1) title "Пещера" lc rgb "#69519e"'])
    for scene in ['hangar_bag1','cave']:
        commands.extend(f'{label} {rows[scene,m]}' for m,label in zip(modes,labels))
        commands.append('e')
subprocess.run(['gnuplot'],input='\n'.join(commands+['unset multiplot'])+'\n',text=True,check=True)
