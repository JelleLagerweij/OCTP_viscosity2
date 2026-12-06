.. _mdp-ordern:

OCTP Order-n transport properties
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

These options enable and configure on-the-fly Equilibrium Molecular Dynamics (EMD)
transport and multi-:math:`\tau` correlation sampling via the OCTP Order-:math:`n`
module (see :ref:`ordern` for equations and normalization factors).

The module requires a constant box volume, i.e. an NVE or NVT production run (any
thermostat). mdrun stops with an error as soon as the box volume changes, e.g. with
:mdp:`pcoupl` other than ``no`` or with :mdp:`deform`. Equilibrate the density in a
preceding NPT run and enable the ``ordern-*`` observables only for the constant-volume
production run.

.. mdp:: ordern-diffusivity

   (false) Compute per-species molecular center-of-mass self-diffusion MSDs on the fly.

.. mdp:: ordern-onsager

   (false) Compute multicomponent barycentric Onsager cross-diffusion MSDs for all species pairs.

.. mdp:: ordern-elec-cond

   (false) Compute collective translational and intramolecular dipole MSDs for electrical conductivity
   (requires a charge-neutral topology).

.. mdp:: ordern-viscosity

   (false) Compute shear and bulk viscosity Einstein--Helfand MSDs via composite Simpson 1/3 integration
   of the pressure tensor.

.. mdp:: ordern-dxyz

   (false) Also output Cartesian ``x``, ``y``, ``z`` MSD components in ``selfdiffusivity.dat`` and
   ``onsagercoefficient.dat``.

.. mdp:: ordern-nb

   (15) Number of logarithmic Order-:math:`n` blocks (:math:`\ge 1`).

.. mdp:: ordern-nbe

   (20) Number of lag elements per block (:math:`\ge 2`). Block :math:`b` samples lag multiples of
   :math:`\text{ordern-nbe}^b`.

.. mdp:: ordern-nstpos

   (100) Sampling period in MD steps for diffusivity, Onsager, and electrical conductivity observables.
   Must divide ``ordern-nstout``. Setting ``ordern-nstpos`` to a multiple of ``nstlist`` avoids extra
   GPU-to-host coordinate copies on GPU-resident runs.

.. mdp:: ordern-nstvisc

   (2) Pressure-tensor sampling period in MD steps for ``ordern-viscosity``. Because composite Simpson
   integration pairs two intervals per base lag, ``2 * ordern-nstvisc`` must divide ``ordern-nstout``.

.. mdp:: ordern-nstout

   (10000) Output file rewrite interval in MD steps.

.. mdp:: ordern-diff-file

   (selfdiffusivity.dat) Output filename for ``ordern-diffusivity``.

.. mdp:: ordern-onsager-file

   (onsagercoefficient.dat) Output filename for ``ordern-onsager``.

.. mdp:: ordern-elec-file

   (electricalconductivity.dat) Output filename for ``ordern-elec-cond``.

.. mdp:: ordern-visc-file

   (viscosity.dat) Output filename for ``ordern-viscosity``.

.. mdp:: ordern-format

   (%g) C ``printf`` floating-point format string used when writing numeric values.
