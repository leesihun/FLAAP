"""FLAAP Studio launcher (forwards to studio/start_studio.py).

    python start_studio.py [--port 8765] [--no-browser] [--verbose]
"""
import runpy
from pathlib import Path

runpy.run_path(str(Path(__file__).resolve().parent / "studio" / "start_studio.py"), run_name="__main__")
