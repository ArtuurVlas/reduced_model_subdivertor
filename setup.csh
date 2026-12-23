# Environment for the reduced sub-divertor model (tcsh/csh). Usage, from this folder:
#     source setup.csh
# On the VSC cluster it loads one consistent module set (2024a toolchain, Python 3.12):
# nothing is installed. Elsewhere it only checks that python3 has the needed packages.

set _rm_mods = "gmsh/4.14.0-foss-2024a SciPy-bundle/2024.05-gfbf-2024a matplotlib/3.9.2-gfbf-2024a pytest/8.3.3-GCCcore-13.3.0"

if ( -e run.py && -d radiosity ) then
    setenv RMODEL_HOME "$cwd"
else if ( $?VSC_DATA ) then
    setenv RMODEL_HOME "$VSC_DATA/reduced_model_subdivertor"
endif

# Lmod defines "module" as an alias in csh; check the alias, not a command on PATH
alias module >& /dev/null
if ( $status == 0 && "`alias module`" != "" ) then
    module load $_rm_mods
else
    echo "setup.csh: no module system; using `which python3`"
endif

# no display (VS Code tunnel, batch job): draw to files instead of windows
if ( ! $?DISPLAY ) setenv MPLBACKEND Agg

# check every package the model imports
python3 -c "import sys, tomllib, numpy, scipy, matplotlib, gmsh, pytest; print('reduced model ready: Python', sys.version.split()[0], '| gmsh', gmsh.__version__)"
if ( $status != 0 ) then
    echo "setup.csh: missing packages. Need Python >= 3.11 with numpy, scipy, matplotlib, gmsh, pytest"
    echo "           e.g.  python3 -m venv venv; venv/bin/pip install numpy scipy matplotlib gmsh pytest"
endif

unset _rm_mods
