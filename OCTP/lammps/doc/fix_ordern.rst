.. index:: fix ordern/diffusivity
.. index:: fix ordern/onsager
.. index:: fix ordern/viscosity
.. index:: fix ordern/thermal/conductivity
.. index:: fix ordern/soret
.. index:: fix ordern/electrical/conductivity

fix ordern/diffusivity command
==============================

fix ordern/onsager command
==========================

fix ordern/viscosity command
============================

fix ordern/thermal/conductivity command
=======================================

fix ordern/soret command
========================

fix ordern/electrical/conductivity command
==========================================

Syntax
""""""

.. code-block:: LAMMPS

   fix ID group-ID style Nevery Nfreq c_ID1 [c_ID2 ...] keyword value ...

* ID, group-ID are documented in :doc:`fix <fix>` command
* style = *ordern/diffusivity* or *ordern/onsager* or *ordern/viscosity* or *ordern/thermal/conductivity* or *ordern/soret* or *ordern/electrical/conductivity*
* Nevery = sample input quantities every this many timesteps
* Nfreq = write mean-squared displacement (MSD) output file every this many timesteps
* one or more compute references ``c_ID`` must be listed depending on *style*:

  .. parsed-literal::

       *ordern/diffusivity*             : one or more :doc:`compute chunk/atom <compute_chunk_atom>` IDs (one per species)
       *ordern/onsager*                 : one or more :doc:`compute chunk/atom <compute_chunk_atom>` IDs (one per species)
       *ordern/viscosity*               : one :doc:`compute pressure <compute_pressure>` ID
       *ordern/thermal/conductivity*    : one :doc:`compute heat/flux <compute_heat_flux>` ID
       *ordern/soret*                   : one :doc:`compute heat/flux <compute_heat_flux>` ID followed by one or more :doc:`compute chunk/atom <compute_chunk_atom>` IDs (one per species)
       *ordern/electrical/conductivity* : one 3-component dipole compute ID (e.g., :doc:`compute dipole/charge <compute_dipole_charge>`, :doc:`compute dipole <compute_dipole>`, or :doc:`compute dipole/tip4p <compute_dipole>`)

* zero or more keyword/value pairs may be appended
* keyword = *file* or *start* or *format* or *title* or *Dxyz* or *TCconvective*

  .. parsed-literal::

       *file* value = filename
         filename = name of output file for Order-n MSD data
       *start* value = Nstart
         Nstart = start accumulating Order-n correlations on this timestep (must be a multiple of *Nevery*, or *2 \* Nevery* for Simpson styles)
       *format* value = string
         string = C-style printf format for floating-point values (e.g., %.10g)
       *title* value = string
         string = custom text written as a ``#TITLE:`` line at the top of the output file
       *Dxyz* value = *yes* or *no* (*ordern/diffusivity*, *ordern/onsager*, and *ordern/soret* only)
         include directional x, y, and z MSD columns in addition to the isotropic average
       *TCconvective* value = *yes* or *no* (*ordern/thermal/conductivity* and *ordern/soret* only)
         include convective heat-flux MSD columns in addition to total heat-flux MSD columns

Examples
""""""""

.. code-block:: LAMMPS

   reset_atoms mol all single yes
   group wat type 1 2
   group nacl_na type 3
   group nacl_cl type 4

   compute cwat wat     chunk/atom molecule compress yes nchunk once ids once
   compute cna  nacl_na chunk/atom molecule compress yes nchunk once ids once
   compute ccl  nacl_cl chunk/atom molecule compress yes nchunk once ids once

   fix f_self all ordern/diffusivity 100 100000 c_cwat c_cna c_ccl file diffself.dat
   fix f_ons  all ordern/onsager     100 100000 c_cwat c_cna c_ccl Dxyz yes file diffonsag.dat

   compute T all temp
   compute P all pressure T
   fix f_visc all ordern/viscosity 5 100000 c_P file viscosity.dat

   compute KE all ke/atom
   compute PE all pe/atom
   compute ST all centroid/stress/kspace/atom NULL virial
   compute HF all heat/flux KE PE ST
   fix f_tcond all ordern/thermal/conductivity 5 100000 c_HF TCconvective yes file tconductivity.dat
   fix f_soret all ordern/soret                5 100000 c_HF c_cwat c_cna c_ccl file soret.dat

   compute dip all dipole/charge charges 0.0 0.0 1.0 -1.0 dynamic no
   fix f_econd all ordern/electrical/conductivity 10 100000 c_dip file econductivity.dat

Description
"""""""""""

.. versionadded:: TBD

The *ordern/\** family of fixes (OCTP: On-the-Fly Calculation of Transport
Properties) computes equilibrium molecular dynamics (EMD) transport-property
mean-squared displacements (MSDs) on the fly using the Einstein--Helfand
relations :ref:`(Jamali2019) <Jamali2019_octp>` combined with the logarithmic
multi-block Order-:math:`n` algorithm of :ref:`(Dubbeldam2009) <Dubbeldam2009_octp>`.

The Order-:math:`n` correlator maintains 15 hierarchical blocks of 20 lag
elements each, where block :math:`b \in \{0, 1, \dots, 14\}` samples at stride
:math:`20^b \Delta t_{\text{sample}}`. Because :math:`20^{15} > 2^{63} - 1`,
the correlator automatically spans the entire 64-bit LAMMPS timestep range
without user block tuning. Internally, all 20 lag elements per block are
retained for the shift register, while on file output the first lag element of
each higher block (:math:`b \ge 1`, lag :math:`1 \times 20^b \Delta t_{\text{sample}}`)
is omitted because the identical lag time is already output as the 20th element
of block :math:`b - 1` with 20 times more statistical samples. The resulting
``Time`` column is strictly increasing.

----------

**Self-diffusivity** (*ordern/diffusivity*)

Each ``c_ID`` argument must reference a :doc:`compute chunk/atom
<compute_chunk_atom>` that groups atoms into molecules for one chemical
species. Unwrapped molecule center-of-mass (COM) positions
:math:`\mathbf{r}_{k,i}(t)` are reduced and sharded evenly across MPI ranks
via ``MPI_Reduce_scatter``, so Order-:math:`n` history memory and correlation
work scale inversely with the number of MPI processes.

For each species :math:`i` containing :math:`N_i` populated molecule chunks,
the isotropic output column ``MSD__<species>`` stores

.. math::

   \mathrm{MSD}^{\text{self}}_i(t) = \frac{1}{6 N_i} \left\langle \sum_{k=1}^{N_i}
   \left[ \mathbf{r}_{k,i}(t_0 + t) - \mathbf{r}_{k,i}(t_0) \right]^2 \right\rangle

i.e. the per-molecule MSD (the header states ``#MSD_DIVIDED_BY: N_i`` and lists
:math:`N_i` in ``#SPECIES_MOLECULES``), so the self-diffusion coefficient is
the long-time linear slope:

.. math::

   D_i = \lim_{t \to \infty} \frac{\mathrm{d}}{\mathrm{d}t}
   \mathrm{MSD}^{\text{self}}_i(t)

When *Dxyz* is *yes*, directional columns (``_x``, ``_y``, ``_z``) divided by
2 instead of 6 are written prior to the isotropic column for each species.

----------

**Onsager transport coefficients** (*ordern/onsager*)

Using the identity :math:`\sum_{k=1}^{N_i} \Delta \mathbf{r}_{k,i}(t) = N_i \Delta \mathbf{R}_{\text{COM},i}(t)`
for equal-mass molecules within species :math:`i`, *ordern/onsager* reduces the
unwrapped species COM vectors (``3 * Nspecies`` doubles) to rank 0 and evaluates
all :math:`S(S+1)/2` self and cross species pairs :math:`(i, j)` with
:math:`i \le j`:

.. math::

   \mathrm{MSD}^{\text{Ons}}_{ij}(t) = \frac{1}{6 N} \left\langle
   \left[ \sum_{k=1}^{N_i} \Delta \mathbf{r}_{k,i}(t) \right] \cdot
   \left[ \sum_{l=1}^{N_j} \Delta \mathbf{r}_{l,j}(t) \right] \right\rangle

already divided by the total number of tracked molecules :math:`N = \sum_i N_i`
(header ``#MSD_DIVIDED_BY: N_total``), so the long-time slope directly yields the
Onsager coefficients :math:`\Lambda_{ij}`:

.. math::

   \Lambda_{ij} = \lim_{t \to \infty} \frac{\mathrm{d}}{\mathrm{d}t}
   \mathrm{MSD}^{\text{Ons}}_{ij}(t)

All molecules belonging to a given ``chunk/atom`` compute in *ordern/onsager*
must have equal mass, and no atom may belong to more than one input chunk
compute.

----------

**Shear and bulk viscosity** (*ordern/viscosity*)

Style *ordern/viscosity* takes one :doc:`compute pressure <compute_pressure>`
ID and integrates the traceless symmetric stress components and scalar pressure
over intervals of :math:`2 \times Nevery` timesteps via Simpson's rule
(:math:`\Delta t_{\text{sample}} = 2 \, Nevery \, \Delta t`). At each output
interval *Nfreq* (which must be a multiple of :math:`2 \, Nevery`), it writes
``Time``, the six stress-integral MSDs (``MSD_xx``, ``MSD_yy``, ``MSD_zz``,
``MSD_xy``, ``MSD_xz``, ``MSD_yz``), the off-diagonal average ``MSD_off``, the
ten-weight isotropic shear average ``MSD_all``, the pure-traceless Method 2
isotropic shear average ``MSD_all2``, and the bulk-viscosity MSD
``MSD_bulkvisc``. The prefactor :math:`V / (2 k_{\mathrm{B}})` (with pressure-to-energy
unit conversion ``1 / nktv2p`` and invariant weighting) is already applied, so
dividing the long-time slope of ``MSD_all`` (or ``MSD_all2``) or
``MSD_bulkvisc`` by temperature :math:`T` yields the shear viscosity
:math:`\eta` or bulk viscosity :math:`\kappa`:

.. math::

   \eta = \lim_{t \to \infty} \frac{1}{T} \frac{\mathrm{d}}{\mathrm{d}t}
   \mathrm{MSD}_{\text{all}}(t), \qquad
   \kappa = \lim_{t \to \infty} \frac{1}{T} \frac{\mathrm{d}}{\mathrm{d}t}
   \mathrm{MSD}_{\text{bulkvisc}}(t)

----------

**Thermal conductivity** (*ordern/thermal/conductivity*)

Style *ordern/thermal/conductivity* takes one :doc:`compute heat/flux
<compute_heat_flux>` ID and integrates the microscopic energy-flux vector
:math:`V \mathbf{J}_q(t)` via Simpson's rule
(:math:`\Delta t_{\text{sample}} = 2 \, Nevery \, \Delta t`, requiring *Nfreq*
to be a multiple of :math:`2 \, Nevery`). Setting
:math:`\Delta \mathbf{E}_q(t) = \int_{t_0}^{t_0+t} V \mathbf{J}_q(\tau)\,\mathrm{d}\tau`,
it writes ``Time``, ``MSD_x``, ``MSD_y``, ``MSD_z``, and ``MSD_all`` (plus
``MSDconvect_x``, ``MSDconvect_y``, ``MSDconvect_z``, and ``MSDconvect_all``
when *TCconvective* is *yes*), with ``MSD_all`` defined as

.. math::

   \mathrm{MSD}^{\text{TC}}_{\text{all}}(t) = \frac{1}{6 V k_{\mathrm{B}}}
   \left\langle \left| \Delta \mathbf{E}_q(t) \right|^2 \right\rangle

Its long-time slope equals the unprimed heat--heat Onsager coefficient
:math:`L_{qq}`. For a pure one-component fluid, dividing the slope by
:math:`T^2` directly yields the Fourier thermal conductivity :math:`\lambda`:

.. math::

   \lambda = \lim_{t \to \infty} \frac{1}{T^2} \frac{\mathrm{d}}{\mathrm{d}t}
   \mathrm{MSD}^{\text{TC}}_{\text{all}}(t) = \frac{L_{qq}}{T^2}

For multicomponent mixtures, subtracting the Dufour mass-diffusion coupling via
*ordern/soret* and *ordern/onsager* yields the experimental thermal
conductivity at zero mass flux (see *ordern/soret* below).

For polyatomic molecules with angles, dihedrals, impropers, or SHAKE/rigid
constraints, pass :doc:`compute centroid/stress/kspace/atom
<compute_centroid_stress_kspace_atom>` (or :doc:`compute centroid/stress/atom
<compute_stress_atom>` when no KSpace solver is used) to :doc:`compute heat/flux
<compute_heat_flux>` instead of :doc:`compute stress/atom
<compute_stress_atom>` (:ref:`Surblys2019 <Surblys2019_octp>`,
:ref:`Boone2019 <Boone2019_octp>`, :ref:`Surblys2021 <Surblys2021_octp>`).

.. warning::

   When :doc:`compute centroid/stress/kspace/atom
   <compute_centroid_stress_kspace_atom>` is used with an active
   ``kspace_style`` (PPPM or Ewald), the **full centroid atomic stress** is
   evaluated for molecular bonded/constraint and short-range pairwise
   interactions, **NOT** for the long-range PPPM/Ewald (*kspace*) part, which
   uses the standard non-centroid per-atom virial (:ref:`Sirk2013
   <Sirk2013_octp>`). Whenever a KSpace solver is active, *ordern/thermal/conductivity*
   and *ordern/soret* emit a LAMMPS warning and write an explicit ``#WARNING:``
   header line into their output files.

----------

**Thermodiffusion / Soret and Dufour effects** (*ordern/soret*)

Style *ordern/soret* takes one :doc:`compute heat/flux <compute_heat_flux>` ID
followed by one :doc:`compute chunk/atom <compute_chunk_atom>` ID per chemical
species, and cross-correlates the Simpson-integrated microscopic energy flux
:math:`\Delta \mathbf{E}_q(t) = \int_{t_0}^{t_0+t} V \mathbf{J}_q(\tau)\,\mathrm{d}\tau`
with the unwrapped molecular displacement sums
:math:`\Delta \mathbf{R}_i(t) = \sum_{k=1}^{N_i} \left[\mathbf{r}_{k,i}(t_0+t) - \mathbf{r}_{k,i}(t_0)\right]`
at intervals of :math:`\Delta t_{\text{sample}} = 2 \, Nevery \, \Delta t`
(*Nfreq* must be a multiple of :math:`2 \, Nevery`). Unwrapped species COM sums
are evaluated only at even Simpson endpoints.

For each species :math:`i`, the isotropic column ``MSD__<species>_q`` stores

.. math::

   \mathrm{MSD}^{\text{Soret}}_{i,q}(t) = \frac{1}{6 V k_{\mathrm{B}}}
   \left\langle \Delta \mathbf{R}_i(t) \cdot \Delta \mathbf{E}_q(t) \right\rangle

(with ``_x``, ``_y``, ``_z`` columns normalized by :math:`1 / (2 V k_{\mathrm{B}})`
when *Dxyz* is *yes*, and convective counterparts ``MSDconvect__<species>_q``
when *TCconvective* is *yes*). In the center-of-mass frame with zero total
linear momentum, :math:`\sum_i m_i \, \mathrm{MSD}^{\text{Soret}}_{i,q}(t) = 0`
for molecular masses :math:`m_i`.

The long-time slope yields the unprimed heat--mass Onsager cross-coefficient

.. math::

   L_{iq} = \lim_{t \to \infty} \frac{\mathrm{d}}{\mathrm{d}t}
   \mathrm{MSD}^{\text{Soret}}_{i,q}(t)

Because :doc:`compute heat/flux <compute_heat_flux>` evaluates the total
microscopic energy flux :math:`\mathbf{J}_q` rather than the reduced measurable
heat flux :math:`\mathbf{J}_q' = \mathbf{J}_q - \sum_j \bar{h}_j \mathbf{J}_{N,j}`,
combining :math:`L_{iq}` with the number-flux Onsager matrix
:math:`L_{ij} = \frac{N}{V k_{\mathrm{B}}} \Lambda_{ij}` from *ordern/onsager*
and partial molecular enthalpies :math:`\bar{h}_j = (\partial H / \partial N_j)_{T,P,N_{r \ne j}}`
(in LAMMPS energy units) gives the reduced heat--mass coefficients in
postprocessing:

.. math::

   L_{iq}' = L_{iq} - \sum_{j=1}^{S} \bar{h}_j L_{ij}

For a binary mixture in the barycentric frame (:math:`m_1 \mathbf{J}_{N,1} + m_2 \mathbf{J}_{N,2} = \mathbf{0}`),
setting :math:`\tilde{h}_1 = \bar{h}_1 - (m_1 / m_2) \bar{h}_2` yields the
molar/molecular heat of transport :math:`Q_1^*`, Soret coefficient :math:`S_T`,
and Dufour-corrected Fourier thermal conductivity :math:`\lambda` at zero mass
flux (:math:`\mathbf{J}_{N,i} = \mathbf{0}`, where :math:`\bar{h}_j` cancels
identically):

.. math::

   Q_1^* = \frac{L_{1q}'}{L_{11}} = \frac{L_{1q}}{L_{11}} - \tilde{h}_1, \qquad
   S_T = \frac{D_T}{D_{12}} = \frac{Q_1^*}{x_2 (\partial \mu_1 / \partial x_1)_{T,P} \, T}, \qquad
   \lambda = \frac{1}{T^2} \left( L_{qq} - \frac{L_{1q}^2}{L_{11}} \right)

----------

**Electrical conductivity** (*ordern/electrical/conductivity*)

Style *ordern/electrical/conductivity* takes a 3-component unwrapped dipole
vector compute (such as :doc:`compute dipole/charge <compute_dipole_charge>`,
:doc:`compute dipole <compute_dipole>`, or :doc:`compute dipole/tip4p
<compute_dipole>`) calculating :math:`\mathbf{M}(t) = \sum_i q_i \mathbf{r}_i^{\text{unwrap}}(t) + \sum_i \boldsymbol{\mu}_i(t)`
:ref:`(Blazquez2023) <Blazquez2023_octp>`. Because an electroneutral fluid has
zero net charge (:math:`\sum_i q_i = 0`), :math:`\mathbf{M}(t)` is independent
of coordinate origin and accommodates monoatomic and polyatomic ions, polar
solvents, Drude oscillators, point dipoles, and intramolecular fluctuating
charges.

The output file writes ``Time``, ``MSD_x``, ``MSD_y``, ``MSD_z`` (each divided
by 2), and ``MSD_all`` (divided by 6):

.. math::

   \mathrm{MSD}^{\text{elec}}_{\text{all}}(t) = \frac{1}{6} \left\langle
   \left[ \mathbf{M}(t_0 + t) - \mathbf{M}(t_0) \right]^2 \right\rangle

Dividing the long-time slope of ``MSD_all`` by :math:`V k_{\mathrm{B}} T`
(with unit conversion from ``(charge * length)^2 / (time * energy)`` to S/m)
yields the electrical conductivity :math:`\sigma`:

.. math::

   \sigma = \lim_{t \to \infty} \frac{1}{V k_{\mathrm{B}} T}
   \frac{\mathrm{d}}{\mathrm{d}t} \mathrm{MSD}^{\text{elec}}_{\text{all}}(t)

For scaled-charge electrolyte force fields (e.g., Madrid-2019 or
Madrid-Transport), :doc:`compute dipole/charge <compute_dipole_charge>` allows
evaluating :math:`\mathbf{M}(t)` directly with formal unscaled ion charges and
zeroed solvent charges without altering MD forces. Its charges are given per
atom type but chosen per molecule: only the net charge of each molecule sets the
conductivity. With proton hopping or other charge transfer, use the live atom
charges instead (see :doc:`compute dipole/charge <compute_dipole_charge>`).

Restart, fix_modify, output, run start/stop, minimize info
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

All six *ordern/\** fixes write their complete Order-:math:`n` correlator and
accumulator state to :doc:`binary restart files <restart>`, allowing long
transport-property runs to be continued seamlessly across restarts. Style
*ordern/diffusivity* gathers and re-shards per-chunk histories on restart, so a
restarted simulation may use a different number of MPI processes than the prior
run, provided the species chunk definitions and counts remain unchanged.

Every output file is self-describing and uses the same layout as the OCTP
GROMACS module, so the same post-processing code can read both: an optional
``#TITLE:`` line, machine-readable ``#KEY: value`` metadata lines, ``#WARNING:``
and ``#NOTE:`` lines stating the time and MSD units of the active
:doc:`units <units>` style and the SI conversion factor, and the ``#Time``
column header. Metadata keys are ``OCTP_VERSION`` (2.0.0), ``ENGINE``
(``lammps``), ``PROPERTY``, ``UNITS`` (active LAMMPS units style),
``TIME_UNIT``, ``MSD_UNIT``, ``MEAN_VOLUME_NM3`` (all styles; constant box
volume in nm\ :sup:`3`), ``SPECIES_MOLECULES`` (*ordern/diffusivity*,
*ordern/onsager*, and *ordern/soret*), ``MSD_DIVIDED_BY`` (*ordern/diffusivity*
and *ordern/onsager*), ``MEAN_PRESSURE_BAR`` (*ordern/viscosity*), and
``ELEC_CHARGES`` (*ordern/electrical/conductivity* when using
``compute dipole/charge``). For :doc:`units lj <units>`, ``MEAN_VOLUME_SIGMA3``
and ``MEAN_PRESSURE_LJ`` are written instead. The file is rewritten at every
*Nfreq* step and flushed at the end of the run if the final step is not a
multiple of *Nfreq*.

Note that each restart or new ``run`` command rewrites the output file from the
accumulated state at the next *Nfreq* step; specify a new *file* name after
:doc:`read_restart <read_restart>` if you wish to preserve an earlier output
file separately.

None of the :doc:`fix_modify <fix_modify>` options are relevant to these fixes.
Each fix computes a global scalar equal to the last timestep on which it
sampled input data. No per-atom quantities are stored. No parameter of these
fixes can be used with the *start/stop* keywords of the :doc:`run <run>`
command. These fixes are not invoked during :doc:`energy minimization
<minimize>`.

Restrictions
""""""""""""

These fixes require a constant box volume, i.e. the NVE or NVT ensemble
(any thermostat may be used). An error is raised if a fix changes the box size
during the run (e.g. :doc:`fix npt, nph <fix_nh>`, :doc:`fix press/berendsen
<fix_press_berendsen>`, :doc:`fix deform <fix_deform>`, :doc:`fix box/relax
<fix_box_relax>`, or shrink-wrapped boundaries), or if the box volume changed
between runs (e.g. via :doc:`change_box <change_box>`) after the fix started
sampling. Equilibrate the density in a preceding NPT run and define the
*ordern/\** fixes only for the constant-volume production run.

Dynamic groups are not supported. For *ordern/diffusivity*, *ordern/onsager*,
and *ordern/soret*, chunk counts must remain static throughout the simulation
(using ``nchunk once ids once compress yes`` in :doc:`compute chunk/atom
<compute_chunk_atom>` is recommended), no atom in the fix group may belong to
multiple input chunk computes simultaneously, and all molecules within each
species chunk in *ordern/onsager* and *ordern/soret* must have equal mass. Note
that ``reset_atoms mol`` assigns molecule IDs by topological bonds; for rigid
polyatomic molecules or ions (:doc:`fix rigid/small <fix_rigid>`) defined
without bond topology in the data file, preserve their data-file molecule IDs
(or restrict ``reset_atoms mol`` to the non-rigid group) rather than running
``reset_atoms mol all``.

In *ordern/electrical/conductivity*, unwrapped translational dipoles assume no
discontinuous intermolecular charge hopping across periodic boundaries (e.g.,
reactive Grotthuss proton transfer). When nonzero charges are retained on
4-site TIP4P water molecules, use :doc:`compute dipole/tip4p <compute_dipole>`
so massless M-site coordinates are reconstructed; alternatively, set water atom
types to ``0.0`` via :doc:`compute dipole/charge <compute_dipole_charge>`.

Related commands
""""""""""""""""

:doc:`compute centroid/stress/kspace/atom <compute_centroid_stress_kspace_atom>`,
:doc:`compute centroid/stress/atom <compute_stress_atom>`,
:doc:`compute dipole/charge <compute_dipole_charge>`,
:doc:`compute dipole <compute_dipole>`,
:doc:`compute chunk/atom <compute_chunk_atom>`,
:doc:`compute msd/chunk <compute_msd_chunk>`,
:doc:`compute pressure <compute_pressure>`,
:doc:`compute heat/flux <compute_heat_flux>`,
:doc:`fix ave/correlate/long <fix_ave_correlate_long>`

Default
"""""""

The option defaults are *start* = 0, *format* = ``%g``, *title* = none,
*Dxyz* = ``no``, and *TCconvective* = ``no``. Default *file* names are
``selfdiffusivity.dat``, ``onsagercoefficient.dat``, ``viscosity.dat``,
``thermconductivity.dat``, ``soret.dat``, and ``electricalconductivity.dat``,
respectively.

----------

.. _Jamali2019_octp:

**(Jamali2019)** S. H. Jamali, L. Wolff, T. M. Becker, M. de Groen, M. Ramdin,
R. Hartkamp, A. Bardow, T. J. H. Vlugt, and O. A. Moultos, J. Chem. Inf.
Model., 59, 1290-1294 (2019).

.. _Dubbeldam2009_octp:

**(Dubbeldam2009)** D. Dubbeldam, D. C. Ford, D. E. Ellis, and R. Q. Snurr,
Mol. Simul., 35, 1084-1097 (2009).

.. _Sirk2013_octp:

**(Sirk2013)** T. W. Sirk, S. Moore, and E. F. Brown, J. Chem. Phys., 138,
064505 (2013).

.. _Surblys2019_octp:

**(Surblys2019)** D. Surblys, H. Matsubara, G. Kikugawa, and T. Ohara, Phys.
Rev. E, 99, 051301(R) (2019).

.. _Boone2019_octp:

**(Boone2019)** P. Boone, H. Babaei, and C. E. Wilmer, J. Chem. Theory Comput.,
15, 5579-5587 (2019).

.. _Surblys2021_octp:

**(Surblys2021)** D. Surblys, H. Matsubara, G. Kikugawa, and T. Ohara, J. Appl.
Phys., 130, 215104 (2021).

.. _Blazquez2023_octp:

**(Blazquez2023)** S. Blazquez, J. L. F. Abascal, J. Lagerweij, P. Habibi,
P. Dey, T. J. H. Vlugt, O. A. Moultos, and C. Vega, J. Chem. Theory Comput.,
19, 5380-5393 (2023).
