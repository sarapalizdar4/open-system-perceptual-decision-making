"""Use the same Taylor generator, a larger step and looser final term in the search.
Every stored endpoint is evaluated with the unmodified archived solver."""
from pathlib import Path
import subprocess
s=Path('single.cpp').read_text().replace('rad/6.0','rad/11.0')
Path('search.cpp').write_text(s)
subprocess.run(['sh','-c',Path('build.sh').read_text().replace('single.cpp','search.cpp').replace('propagator.so','search.so')],check=True)
