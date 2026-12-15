"""Genera las figuras y tablas de las dos partes reproducibles del repositorio."""
from pathlib import Path
import subprocess
import sys

BASE = Path(__file__).resolve().parent

if __name__ == '__main__':
    for caso in ('bellus', 'wadhwa', 'ozcelik_pbe', 'ozcelik_hse', 'kang_oz_pbe', 'kang_oz_hse'):
        subprocess.run([sys.executable, str(BASE/'Heterounion/alineamiento_N1.py'), '--caso', caso], check=True)
    for script in ('Heterounion/bandas_curvadas.py', 'Heterounion/figuras_presentacion.py', 'Montecarlo/montecarlo.py'):
        subprocess.run([sys.executable, str(BASE/script)], check=True)
    print('Figuras y tablas regeneradas. KPFM permanece intacta.')
