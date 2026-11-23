"""pytest setup: the project is a flat layout (modules at the repo root), so put the root on sys.path."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
