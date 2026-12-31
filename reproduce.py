"""Repository entry point for the Fifth Edition laboratory."""
import runpy
from pathlib import Path
if __name__=='__main__':
    runpy.run_path(str(Path(__file__).resolve().parent/'v5/reproduce.py'),run_name='__main__')
