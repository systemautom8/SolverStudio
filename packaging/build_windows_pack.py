"""Build the Windows solver pack - the builder lives in the program (solverstudio/core/packbuild.py) so the all-in-one
exe can run it too (Help > Install the Windows solver pack). This keeps the old command working:

    .venv\\Scripts\\python packaging\\build_windows_pack.py <pack folder> [options]      (see packbuild's options)
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core.packbuild import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
