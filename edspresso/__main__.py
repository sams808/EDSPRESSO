import sys

# absolute import: PyInstaller runs this file as the frozen app's top-level script (no package context)
from edspresso.cli import main

sys.exit(main())
