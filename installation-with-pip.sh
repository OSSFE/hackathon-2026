#!/bin/bash
set -e

# Everything goes into one virtual environment, all from wheels. openmc, dolfinx, basix
# and petsc all come from the same custom index, the rest from PyPI. Nothing is compiled,
# so the apt list is only what cadquery and pyvista need to open a window.

sudo apt update
sudo apt install -y \
  python3-venv \
  libgl1 libglu1-mesa libxrender1 libxext6 \
  libxft2 libxinerama1 libxcursor1 libxfixes3 libfontconfig1

python3 -m venv venv
source venv/bin/activate
pip install --upgrade pip

# openmc wheel, which bundles dagmc and moab so no separate install is needed
pip install --extra-index-url https://shimwell.github.io/wheels openmc

# the cad and neutronics side, these all have wheels. openmc-data-downloader is here so
# that getting the nuclear data for the first script is one command, see the README.
pip install cadquery cad_to_dagmc dagmc_h5m_file_inspector numpy h5py pyvista openmc-data-downloader

# mpich supplies the MPI runtime. The petsc wheels are built against it, so it has to be
# the MPI in use. openmc is a serial build and links no MPI, so nothing clashes.
pip install mpich

# dolfinx, basix, ffcx, ufl, petsc and petsc4py, all as wheels. petsc4py comes in
# through the fenics-dolfinx extra and brings petsc with it. PyPI only has source
# distributions of petsc and petsc4py, and they can be newer than the wheels on the
# custom index. --only-binary stops pip from picking one of those and trying to
# compile PETSc, so it takes the newest wheel instead.
pip install --extra-index-url https://shimwell.github.io/wheels \
  --only-binary petsc,petsc4py "fenics-dolfinx[petsc4py]"

# Install the newest scifem wheel from the custom index without allowing a newer
# source distribution on PyPI to take precedence. Its dependencies are installed
# above or by FESTIM below.
pip install --no-deps --index-url https://shimwell.github.io/wheels scifem

# FESTIM and its remaining dependencies are available from PyPI.
pip install festim

python -c "import openmc, cadquery, cad_to_dagmc, dolfinx; print('dolfinx', dolfinx.__version__)"
