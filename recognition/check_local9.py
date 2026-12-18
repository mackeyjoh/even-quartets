"""Compile and run the nine-vertex local-to-global enumeration from the 22 primitive words."""
from pathlib import Path
import tempfile,subprocess,json
P=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as temp:
    t=Path(temp);ws=json.loads((P/'partitions22.json').read_text());out=t/'patterns.tsv'
    with out.open('w') as f:
        for h,r in ws.items():
            z=int(r['signature'],16);f.write(f'{int(h)} {z%2**64} {z>>64}\n')
    subprocess.run(['c++','-std=c++17','-O3',P/'local9.cpp','-o',t/'local'],check=True)
    subprocess.run([t/'local',out],check=True)
