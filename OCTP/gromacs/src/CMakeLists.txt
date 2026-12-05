# OCTP - On-the-fly Calculation of Transport Properties
# Order-n module for GROMACS (https://www.gromacs.org/)
#
# This file is distributed under the GNU Lesser General Public License,
# version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
# directory.

gmx_add_libgromacs_sources(
    molecule_tracker.cpp
    observables_transport.cpp
    ordern_mdmodule.cpp
    ordern_sampler.cpp
)
