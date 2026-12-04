.. index:: compute centroid/stress/kspace/atom

compute centroid/stress/kspace/atom command
===========================================

Syntax
""""""

.. code-block:: LAMMPS

   compute ID group-ID centroid/stress/kspace/atom temp-ID keyword ...

* ID, group-ID are documented in :doc:`compute <compute>` command
* centroid/stress/kspace/atom = style name of this compute command
* temp-ID = ID of compute that calculates temperature, can be NULL if not needed
* zero or more keywords may be appended
* keyword = *ke* or *pair* or *bond* or *angle* or *dihedral* or *improper* or *kspace* or *fix* or *virial*

Examples
""""""""

.. code-block:: LAMMPS

   compute ST all centroid/stress/kspace/atom NULL virial
   compute ST mobile centroid/stress/kspace/atom NULL pair bond angle dihedral improper kspace fix
   compute ST_full all centroid/stress/kspace/atom myTemp

Description
"""""""""""

.. versionadded:: TBD

Define a computation that calculates a 9-component asymmetric per-atom stress
tensor for each atom in a group, designed for equilibrium Green--Kubo and
Einstein--Helfand heat-flux calculations via :doc:`compute heat/flux
<compute_heat_flux>`, :doc:`fix ordern/thermal/conductivity <fix_ordern>`, and
:doc:`fix ordern/soret <fix_ordern>` in polar, molecular, and electrolyte
fluids where long-range KSpace solvers (PPPM or Ewald) are active alongside
intramolecular angles, dihedrals, impropers, or rigid/SHAKE constraints.

In standard LAMMPS, :doc:`compute stress/atom <compute_stress_atom>` distributes
cluster virials equally across participating atoms, producing unphysical
intramolecular heat-flux contributions for 3- and 4-body interactions
(:ref:`Surblys2019 <Surblys2019_cska>`, :ref:`Boone2019 <Boone2019_cska>`) and
constraints (:ref:`Surblys2021 <Surblys2021_cska>`). Conversely, core LAMMPS
:doc:`compute centroid/stress/atom <compute_stress_atom>` implements the exact
9-component centroid stress for short-range and molecular interactions, but
aborts with an error whenever a ``kspace_style`` (such as PPPM or Ewald) is
active.

Compute *centroid/stress/kspace/atom* bridges these two regimes purely within
OCTP by delegating to two synchronized internal sub-computes:

#. **Full centroid atomic stress for molecular and short-range terms** (*ke*,
   *pair*, *bond*, *angle*, *dihedral*, *improper*, and *fix*): Evaluated via
   :doc:`compute centroid/stress/atom <compute_stress_atom>` using the exact
   asymmetric 9-component centroid virial
   :math:`\mathbf{W}_I^{\text{cntr}} = \sum_{\phi \ni I} (\mathbf{r}_I^\phi - \mathbf{r}_0^\phi) \otimes \mathbf{F}_{I\phi}`,
   where :math:`\mathbf{r}_0^\phi` is the geometric centroid of the unwrapped
   interacting atom cluster :math:`\phi` (including CPU :doc:`fix shake
   <fix_shake>` and non-OpenMP :doc:`fix rigid/small <fix_rigid>` constraints).
#. **Standard symmetric per-atom virial for long-range KSpace** (*kspace*):
   Evaluated via :doc:`compute stress/atom <compute_stress_atom>` (``NULL
   kspace``) using the reciprocal-space strain-derivative formulation of
   :ref:`Heyes (1994) <Heyes1994_cska>` and :ref:`Sirk et al. (2013)
   <Sirk2013_cska>`, and added into the symmetric components of the 9-element
   per-atom tensor.

.. warning::

   Compute *centroid/stress/kspace/atom* evaluates the **full centroid atomic
   stress** for short-range pairwise, bonded (*bond*, *angle*, *dihedral*,
   *improper*), and molecular constraint (*shake*, *rigid/small*) interactions,
   **NOT** for the long-range PPPM/Ewald (*kspace*) contribution. Because
   reciprocal-space lattice sums act globally in Fourier space rather than over
   finite real-space clusters with a unique geometric centroid, the *kspace*
   term uses the standard non-centroid per-atom virial of :doc:`compute
   stress/atom <compute_stress_atom>`. Whenever a ``kspace_style`` is active, a
   warning is emitted to the LAMMPS log and a ``#WARNING:`` line is written
   into the output files of :doc:`fix ordern/thermal/conductivity <fix_ordern>`
   and :doc:`fix ordern/soret <fix_ordern>`.

Keyword handling matches :doc:`compute centroid/stress/atom
<compute_stress_atom>`: if no extra keywords are listed, *ke* and all virial
contributions (*pair*, *bond*, *angle*, *dihedral*, *improper*, *kspace*,
*fix*) are included; if keywords are specified, only those terms are summed;
*virial* includes all terms except *ke*. For heat-flux calculations with
:doc:`compute heat/flux <compute_heat_flux>`, pass ``NULL virial`` so kinetic
energy is not double-counted.

Output info
"""""""""""

This compute calculates a per-atom array with 9 columns in the identical
component order as :doc:`compute centroid/stress/atom <compute_stress_atom>`:
``xx``, ``yy``, ``zz``, ``xy``, ``xz``, ``yz``, ``yx``, ``zx``, ``zy``. Values
are in pressure\*volume :doc:`units <units>` (i.e., ``-pressure * volume``) and
can be passed directly as the *stress-ID* argument of :doc:`compute heat/flux
<compute_heat_flux>`.

Restrictions
""""""""""""

All non-KSpace restrictions of :doc:`compute centroid/stress/atom
<compute_stress_atom>` apply: non-bonded many-body pair styles (such as
Tersoff, Stillinger--Weber, AIREBO, ReaxFF, and machine-learning potentials;
:doc:`EAM <pair_eam>` is supported as pairwise), granular pair styles with
tangential forces, ``fix cmap``, non-``small`` :doc:`fix rigid <fix_rigid>`
styles, OpenMP ``fix rigid/small/omp``, and INTEL or KOKKOS variants of angle,
dihedral, improper, or SHAKE styles are not supported and will generate an
error.

Note that when PPPM is active, evaluating per-atom KSpace virials requires 6
additional reverse FFTs on timesteps where this compute is invoked (for
example, every ``Nevery`` timesteps in :doc:`fix ordern/thermal/conductivity
<fix_ordern>`).

Related commands
""""""""""""""""

:doc:`compute centroid/stress/atom <compute_stress_atom>`,
:doc:`compute stress/atom <compute_stress_atom>`,
:doc:`compute heat/flux <compute_heat_flux>`,
:doc:`fix ordern/thermal/conductivity <fix_ordern>`,
:doc:`fix ordern/soret <fix_ordern>`

Default
"""""""

By default, all contributions are included:
``ke pair bond angle dihedral improper kspace fix``.

----------

.. _Heyes1994_cska:

**(Heyes1994)** D. M. Heyes, Phys. Rev. B, 49, 755 (1994).

.. _Sirk2013_cska:

**(Sirk2013)** T. W. Sirk, S. Moore, and E. F. Brown, J. Chem. Phys., 138,
064505 (2013).

.. _Surblys2019_cska:

**(Surblys2019)** D. Surblys, H. Matsubara, G. Kikugawa, and T. Ohara, Phys.
Rev. E, 99, 051301(R) (2019).

.. _Boone2019_cska:

**(Boone2019)** P. Boone, H. Babaei, and C. E. Wilmer, J. Chem. Theory Comput.,
15, 5579-5587 (2019).

.. _Surblys2021_cska:

**(Surblys2021)** D. Surblys, H. Matsubara, G. Kikugawa, and T. Ohara, J. Appl.
Phys., 130, 215104 (2021).
