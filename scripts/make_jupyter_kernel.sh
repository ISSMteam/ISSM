#!/bin/bash
# Kernels to create: 1 = create, 0 = skip.
MATLAB_KERNEL=0
PYTHON_KERNEL=1
export MATLAB_KERNEL PYTHON_KERNEL

# Create a user-level Jupyter kernelspec "ISSM" that starts with the ISSM
# environment already loaded (needed so shared libraries such as libtriangle.so
# are found at kernel startup, e.g. on JupyterHub).
#
# Usage (from a terminal on the machine running the kernels):
#   export ISSM_DIR=~/ISSM
#   bash $ISSM_DIR/etc/make_jupyter_kernel.sh [kernel_name]
#
# Uses the python3 found on PATH (override with PYTHON=/path/to/python).
# MATLAB_KERNEL=1 also creates a MATLAB kernel "<kernel_name>-matlab" (needs
# `pip install jupyter-matlab-proxy` and matlab on PATH).
# Re-run it whenever environment.sh changes, then restart the kernel.

set -e

if [ -z "$ISSM_DIR" ]; then
	echo "Error: ISSM_DIR is not set (e.g. export ISSM_DIR=~/ISSM)" >&2
	exit 1
fi
if [ ! -f "$ISSM_DIR/etc/environment.sh" ]; then
	echo "Error: $ISSM_DIR/etc/environment.sh not found" >&2
	exit 1
fi

if [ "$MATLAB_KERNEL" != "1" ] && [ "$PYTHON_KERNEL" != "1" ]; then
	echo "Error: nothing to do, both MATLAB_KERNEL and PYTHON_KERNEL are off" >&2
	exit 1
fi

KERNEL_NAME="${1:-issm}"
PYTHON="${PYTHON:-$(command -v python3)}"

# Load the ISSM environment into this shell
source "$ISSM_DIR/etc/environment.sh"

"$PYTHON" - "$KERNEL_NAME" "$PYTHON" <<'EOF'
import json, os, sys

name, python = sys.argv[1], sys.argv[2]
issm = os.environ['ISSM_DIR']

# Only forward ISSM-related variables (not SSH_*, JUPYTERHUB_*, PWD, ...)
keys = ['ISSM_DIR', 'PATH', 'LD_LIBRARY_PATH', 'DYLD_LIBRARY_PATH',
        'PETSC_DIR', 'MPI_DIR', 'MATLAB_DIR']
env = {k: os.environ[k] for k in keys if os.environ.get(k)}

# Make `import devpath` work without sys.path tricks
pp = os.path.join(issm, 'src', 'm', 'dev')
if os.environ.get('PYTHONPATH'):
    pp += os.pathsep + os.environ['PYTHONPATH']
env['PYTHONPATH'] = pp

spec = {
    'display_name': 'ISSM python',
    'language': 'python',
    'argv': [python, '-m', 'ipykernel_launcher', '-f', '{connection_file}'],
    'env': env,
}

def write_kernel(kname, spec):
    kdir = os.path.expanduser(os.path.join('~', '.local', 'share', 'jupyter', 'kernels', kname))
    os.makedirs(kdir, exist_ok=True)
    path = os.path.join(kdir, 'kernel.json')
    with open(path, 'w') as f:
        json.dump(spec, f, indent=2)
    return path

if os.environ.get('PYTHON_KERNEL') == '1':
    print('Wrote', write_kernel(name, spec))
    print('Python :', python)
print('Env    :', ', '.join(sorted(env)))

# MATLAB kernel (MathWorks jupyter-matlab-proxy), same environment. MATLABPATH
# puts devpath.m on MATLAB's path: run `devpath` in the first cell.
if os.environ.get('MATLAB_KERNEL') == '1':
    menv = dict(env)
    menv['MATLABPATH'] = os.path.join(issm, 'src', 'm', 'dev')
    mspec = {
        'display_name': 'ISSM MATLAB',
        'language': 'matlab',
        'argv': [python, '-m', 'jupyter_matlab_kernel', '-f', '{connection_file}'],
        'env': menv,
    }
    print('Wrote', write_kernel(name + '-matlab', mspec))
EOF

# Kernel logo (optional: needs network access and Pillow; failure is not fatal)
KBASE="$HOME/.local/share/jupyter/kernels"
KDIRS=()
[ "$PYTHON_KERNEL" = "1" ] && KDIRS+=("$KBASE/$KERNEL_NAME")
[ "$MATLAB_KERNEL" = "1" ] && KDIRS+=("$KBASE/$KERNEL_NAME-matlab")
LOGO_URL="https://issmteam.github.io/ISSM-Documentation/assets/img/brand/ISSMlogo.png"
LOGO_TMP="$(mktemp "${TMPDIR:-/tmp}/ISSMlogo.XXXXXX")"
if curl -fsSL -o "$LOGO_TMP" "$LOGO_URL" && "$PYTHON" - "$LOGO_TMP" "${KDIRS[@]}" <<'PYEOF'
import os, sys
from PIL import Image

src, kdirs = sys.argv[1], sys.argv[2:]
im = Image.open(src).convert('RGBA')
side = max(im.size)
sq = Image.new('RGBA', (side, side), (0, 0, 0, 0))  # transparent square canvas
sq.paste(im, ((side - im.width) // 2, (side - im.height) // 2))
for kdir in kdirs:
    for s in (32, 64):
        sq.resize((s, s), Image.LANCZOS).save(os.path.join(kdir, 'logo-%dx%d.png' % (s, s)))
PYEOF
then
	echo "Logo   : installed"
else
	echo "Warning: could not install kernel logo (needs network access and Pillow); continuing without it" >&2
fi
rm -f "$LOGO_TMP"

# MATLAB kernel checks
if [ "$MATLAB_KERNEL" = "1" ]; then
	"$PYTHON" -c "import jupyter_matlab_kernel" 2>/dev/null || echo "Warning: jupyter_matlab_kernel not importable from $PYTHON; install it with: $PYTHON -m pip install jupyter-matlab-proxy" >&2
	command -v matlab >/dev/null 2>&1 || echo "Warning: matlab not found on PATH; the MATLAB kernel needs it (add the MATLAB bin directory to PATH and re-run)" >&2
fi

# Sanity check: is ipykernel available (Python kernel), and is libtriangle findable?
if [ "$PYTHON_KERNEL" = "1" ]; then
	"$PYTHON" -c "import ipykernel" 2>/dev/null || echo "Warning: ipykernel not importable from $PYTHON; the kernel will not start" >&2
fi
if ! echo "$LD_LIBRARY_PATH$DYLD_LIBRARY_PATH" | tr ':' '\n' | while read -r d; do ls "$d"/libtriangle* 2>/dev/null; done | grep -q .; then
	echo "Warning: libtriangle not found in LD_LIBRARY_PATH; check the Triangle install" >&2
fi

echo "Done. Refresh the launcher and pick the ISSM kernel(s) (restart any running kernel)."
