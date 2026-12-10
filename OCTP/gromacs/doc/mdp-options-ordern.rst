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

The Order-:math:`n` hierarchy is fixed at 15 blocks of 20 lag elements (block :math:`b` samples lag
multiples of :math:`20^b`), as in the OCTP LAMMPS plugin, so both engines write the same lag grid.

.. mdp:: ordern-diffusivity

   (false) Compute per-species molecular center-of-mass self-diffusion MSDs on the fly.

.. mdp:: ordern-onsager

   (false) Compute multicomponent barycentric Onsager cross-diffusion MSDs for all species pairs.

.. mdp:: ordern-elec-cond

   (false) Compute collective translational and intramolecular dipole MSDs for electrical conductivity
   (requires a charge-neutral topology).

.. mdp:: ordern-elec-charges

   () Molecule types with a fixed charge in the ``ordern-elec-cond`` dipole, as pairs of a molecule
   type name and a charge in e, e.g. ``SOL 0 NA 1 CL -1``. A listed type enters as a fixed,
   non-polarizable point charge at its molecular center of mass (no intramolecular dipole). A charge
   of 0 leaves the type out (e.g. a neutral solvent). Types not listed enter with their real dipole,
   :math:`\sum_i q_i \mathbf{r}_i`, from the current atom charges at each sample step, so charge that
   moves between atoms or molecules is followed. The fixed and topology charges together must give a
   neutral system. The charges change only the conductivity dipole, not the dynamics, and are written
   as ``#ELEC_CHARGES:`` (``name=charge`` or ``name=dynamic``) in ``electricalconductivity.xvg``.
   Example: ions of a scaled-charge force field (Madrid-Transport, +/-0.75 e) sampled with integer charges
   and without water, as LAMMPS ``compute dipole/charge`` with fixed per-type charges.

.. mdp:: ordern-viscosity

   (false) Compute shear and bulk viscosity Einstein--Helfand MSDs via composite Simpson 1/3 integration
   of the pressure tensor.

.. mdp:: ordern-dxyz

   (false) Also output Cartesian ``x``, ``y``, ``z`` MSD components in ``selfdiffusivity.xvg`` and
   ``onsagercoefficient.xvg``.

.. mdp:: ordern-start

   (0) First MD step that is sampled: all observables start accumulating Order-:math:`n`
   correlations at this step (counted as ``step`` in the log, i.e. including ``init-step``), so
   equilibration and production can share one run. Must be a multiple of ``ordern-nstpos`` (and of
   ``2 * ordern-nstvisc`` with ``ordern-viscosity``). As ``start`` in LAMMPS ``fix ordern``.

.. mdp:: ordern-nstpos

   (100) Sampling period in MD steps for diffusivity, Onsager, and electrical conductivity observables.
   Must divide ``ordern-nstout``. Setting ``ordern-nstpos`` to a multiple of ``nstlist`` avoids extra
   GPU-to-host coordinate copies on GPU-resident runs.

.. mdp:: ordern-nstvisc

   (2) Pressure-tensor sampling period in MD steps for ``ordern-viscosity``. Because composite Simpson
   integration pairs two intervals per base lag, ``2 * ordern-nstvisc`` must divide ``ordern-nstout``.

.. mdp:: ordern-nstout

   (10000) Output file rewrite interval in MD steps. The output files are GROMACS ``.xvg`` files
   in the format set by ``gmx mdrun -xvg`` (see :ref:`ordern`).

.. mdp:: ordern-diff-file

   (selfdiffusivity.xvg) Output filename for ``ordern-diffusivity``.

.. mdp:: ordern-onsager-file

   (onsagercoefficient.xvg) Output filename for ``ordern-onsager``.

.. mdp:: ordern-elec-file

   (electricalconductivity.xvg) Output filename for ``ordern-elec-cond``.

.. mdp:: ordern-visc-file

   (viscosity.xvg) Output filename for ``ordern-viscosity``.

.. mdp:: ordern-format

   (%g) C ``printf`` floating-point format string used when writing numeric values.

.. mdp:: ordern-title

   () Free text written as a ``#TITLE:`` line in the header of every output file (no line when
   empty). As ``title`` in LAMMPS ``fix ordern``.
