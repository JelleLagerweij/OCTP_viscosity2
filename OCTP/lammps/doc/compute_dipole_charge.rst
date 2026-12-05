.. index:: compute dipole/charge

compute dipole/charge command
=============================

Syntax
""""""

.. code-block:: LAMMPS

   compute ID group-ID dipole/charge keyword args ...

* ID, group-ID are documented in :doc:`compute <compute>` command
* dipole/charge = style name of this compute command
* zero or more keyword/arg pairs may be appended
* keyword = *charges* or *dynamic*

  .. parsed-literal::

       *charges* args = q_1 q_2 ... q_Ntypes
         q_1 ... q_Ntypes = custom charge assigned to each atom type 1..Ntypes for this compute only (charge units)
       *dynamic* arg = *yes* or *no*
         yes = read live per-atom charges, per-atom point dipoles, and net-charge corrections every step
         no = assume static charges, ignore per-atom point dipoles, and check net charge once at initialization

Examples
""""""""

.. code-block:: LAMMPS

   compute dip all dipole/charge
   compute dip_fixed ions dipole/charge dynamic no
   compute dip_dms all dipole/charge charges 0.0 0.0 1.0 -1.0 dynamic no

Description
"""""""""""

.. versionadded:: TBD

Define a computation that calculates the unwrapped dipole vector
:math:`\mathbf{M}(t)` and total dipole magnitude :math:`|\mathbf{M}(t)|` for a
group of atoms, tailored for Einstein--Helfand electrical conductivity
calculations with :doc:`fix ordern/electrical/conductivity <fix_ordern>`
:ref:`(Blazquez2023) <Blazquez2023_dipcharge>`.

.. math::

   \mathbf{M}(t) = \sum_{i \in G} q_i \, \mathbf{r}_i^{\text{unwrap}}(t)
   + \sum_{i \in G} \boldsymbol{\mu}_i(t)

Atomic coordinates contribute in unwrapped form via each atom's periodic image
flags so particle crossings across periodic boundaries are tracked
continuously. Atoms whose effective charge :math:`q_i` is ``0.0`` (and without
an active point dipole) are skipped prior to coordinate unwrapping.

The *charges* keyword assigns a custom charge to each atom type. It needs one
value for **every** atom type ``1..Ntypes`` in the simulation box, in type
order, also for the types you do not want to change (give those their
force-field charge, or ``0.0`` to leave them out). These charges are used
**only** inside this compute. Per-atom charges ``atom->q``, Coulombic forces,
long-range solvers, and thermodynamic energies are not affected.

Atom types are the only labels LAMMPS gives a compute, so the charges are set
per atom type, but choose them **per molecule**. Write

.. math::

   \mathbf{M}(t) = \sum_{m} Q_m \, \mathbf{R}_m^{\text{unwrap}}(t)
   + \sum_{m} \boldsymbol{\mu}_m(t)

with :math:`Q_m` the net charge of molecule :math:`m`, :math:`\mathbf{R}_m` its
center of mass, and :math:`\boldsymbol{\mu}_m` its dipole about the center of
mass. For molecules that keep their identity, :math:`\boldsymbol{\mu}_m` is
bounded, so the long-time slope of the dipole MSD, and with it the electrical
conductivity, depends only on the net molecular charges :math:`Q_m`. The
per-type charges only have to add up to the intended net charge of each
molecule:

* **Monatomic ions**: the ion charge itself, e.g. ``1.0`` and ``-1.0`` for
  Na\ :sup:`+` and Cl\ :sup:`-`, also when the force field uses scaled charges.
* **Molecular ions**: charges on the atom types of the ion that add up to its
  net charge, e.g. ``-1.0`` for SCN\ :sup:`-` (the force-field charges of S, C,
  and N scaled to a sum of :math:`-1`, or :math:`-1` on one atom and ``0.0`` on
  the others). How the charge is spread over the atoms changes only the bounded
  :math:`\boldsymbol{\mu}_m` term, i.e. the short-time part of the MSD, not
  its slope.
* **Neutral molecules** (solvent): ``0.0`` on all their atom types. Their atoms
  are skipped, which removes the bounded rotational dipole fluctuations of the
  solvent from :math:`\mathbf{M}(t)` without changing the long-time slope.

An atom type that occurs in two molecules gets the same charge in both. If the
two molecules need different net charges (e.g. a hydrogen type shared by water
and an ion), give them separate atom types in the data file.

Typical uses:

#. **Unscaled dipole moment surfaces ("Two Surfaces, One Property"):** In
   scaled-charge electrolyte models (such as Madrid-2019 or Madrid-Transport,
   where MD forces use scaled ionic charges like :math:`\pm 0.85\,e` or
   :math:`\pm 0.75\,e`), *charges* evaluates :math:`\mathbf{M}(t)` with
   formal integer ionic charges (:math:`\pm 1\,e`) in the same trajectory
   :ref:`(Blazquez2023) <Blazquez2023_dipcharge>`.
#. **Ignoring neutral solvent species:** set the solvent atom types (e.g.
   ``Ow`` and ``Hw``) to ``0.0``.

.. important::

   Fixed per-type charges assume that every molecule keeps its atoms and its
   net charge during the whole run. With proton hopping (e.g. between
   OH\ :sup:`-` and water), charge transfer, reactive or machine-learned
   potentials with varying charges, or any other change of which atoms carry
   which charge, the net charges :math:`Q_m` change in time. Do **not** use
   *charges* then. Use the live atom charges (no *charges* keyword, *dynamic*
   *yes*, the default), so that :math:`\mathbf{M}(t)` follows the charge as it
   moves. Charge that moves between atoms in different periodic images still
   causes a jump in :math:`\mathbf{M}(t)` (see the restrictions of
   :doc:`fix ordern <fix_ordern>`).

The OCTP GROMACS module sets the same override per molecule type
(``ordern-elec-charges``) and places the net charge at the molecular center of
mass, without the :math:`\boldsymbol{\mu}_m` term. With the same net charges,
the two engines give the same slope, and their MSDs differ only by the bounded
intramolecular term at short times.

When *charges* is specified and *dynamic* is not explicitly given, *dynamic*
defaults to *no*.

The *dynamic* keyword controls whether time-varying polarization or charge
transfer is evaluated:

* When *dynamic* is *yes* (the default if *charges* is omitted), live per-atom
  charges ``atom->q`` (unless overridden by *charges*) and per-atom point
  dipoles ``atom->mu`` (if present) are read at every invocation, and the net
  group charge :math:`Q_{\text{tot}} = \sum_{i \in G} q_i` is checked each
  step.
* When *dynamic* is *no* (the default if *charges* is specified), charges are
  treated as fixed, point dipoles ``atom->mu`` are ignored, and
  :math:`Q_{\text{tot}}` is checked once during ``init()``. For electroneutral
  groups (:math:`|Q_{\text{tot}}| \le 10^{-8}`), each step performs only a
  single 3-component ``MPI_Allreduce`` over nonzero-charge atoms.

If the selected group has a nonzero net charge (:math:`|Q_{\text{tot}}| > 10^{-8}`),
position independence is preserved by subtracting :math:`Q_{\text{tot}} \mathbf{R}_{\text{COM}}`
from :math:`\mathbf{M}(t)`, where :math:`\mathbf{R}_{\text{COM}}` is the
unwrapped center of mass of the group (with a warning issued at initialization
when *dynamic* is *no*).

Output info
"""""""""""

This compute calculates a global scalar containing the magnitude
:math:`|\mathbf{M}|` of the dipole vector and a global vector of length 3
containing :math:`(M_x, M_y, M_z)`. See the :doc:`Howto output <Howto_output>`
page for an overview of LAMMPS output options.

The computed values are "intensive" and have dipole units (charge
:doc:`units <units>` times distance :doc:`units <units>`).

Restrictions
""""""""""""

Unless *charges* is specified (or point dipoles are active with *dynamic* set
to *yes*), the :doc:`atom style <atom_style>` must store per-atom charges.
Unlike :doc:`compute dipole/tip4p <compute_dipole>`, this compute uses the
oxygen atom coordinate rather than reconstructing the massless M-site of 4-site
TIP4P water molecules; when using TIP4P water in electrical conductivity
calculations, set the ``Ow`` and ``Hw`` charges to ``0.0`` via *charges* (or
use :doc:`compute dipole/tip4p <compute_dipole>` if solvent dipoles are
desired).

Related commands
""""""""""""""""

:doc:`fix ordern/electrical/conductivity <fix_ordern>`,
:doc:`compute dipole <compute_dipole>`,
:doc:`compute dipole/chunk <compute_dipole_chunk>`

Default
"""""""

By default, live ``atom->q`` charges are used and *dynamic* = ``yes`` (or
*dynamic* = ``no`` when *charges* is specified).

----------

.. _Blazquez2023_dipcharge:

**(Blazquez2023)** S. Blazquez, J. L. F. Abascal, J. Lagerweij, P. Habibi,
P. Dey, T. J. H. Vlugt, O. A. Moultos, and C. Vega, J. Chem. Theory Comput.,
19, 5380-5393 (2023).
