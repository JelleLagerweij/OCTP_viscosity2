.. _ordern:

On-the-fly transport and correlation properties with the OCTP Order-n module
----------------------------------------------------------------------------

The OCTP ``ordern`` module computes Equilibrium Molecular Dynamics (EMD) transport
properties and multi-:math:`\tau` time correlations on the fly during ``gmx mdrun``
using Einstein--Helfand relations and the hierarchical Order-:math:`n` algorithm
of Jamali et al. (`DOI: 10.1021/acs.jcim.8b00939 <https://doi.org/10.1021/acs.jcim.8b00939>`_)
and Dubbeldam et al. (*Mol. Simul.* 2009, 35, 1084--1097).

Unlike post-processing trajectory tools (`gmx msd`, `gmx current`, `gmx energy -vis`),
on-the-fly Order-:math:`n` sampling avoids storing multi-gigabyte coordinate or pressure
trajectories, spans logarithmic lag times up to :math:`\text{nbe}^{\text{nb}}` steps in
constant memory per block, and unwraps molecular centers of mass incrementally against
the triclinic box :math:`\mathbf{B}` on every sampling step (compatible with both Leap-Frog
``md`` and velocity-Verlet ``md-vv`` integrators).

.. note::

   Green--Kubo and Einstein--Helfand thermal conductivity and Soret thermodiffusion
   observables are intentionally omitted in |Gromacs| because |Gromacs| accumulates only
   global :math:`3\times 3` shift-force virials rather than per-atom centroid virials for
   LINCS/SHAKE/SETTLE constraints and SPME electrostatics. Use non-equilibrium
   Müller-Plathe / RNEMD methods for thermal conductivity in |Gromacs|.

Using the Order-n module
^^^^^^^^^^^^^^^^^^^^^^^^

Order-:math:`n` sampling is controlled directly through :ref:`mdp` parameters in the
``ordern-*`` namespace (see :ref:`mdp-ordern` for all options):

.. code-block:: ini

   ; OCTP on-the-fly Order-n transport properties
   ordern-diffusivity       = yes
   ordern-onsager           = yes
   ordern-elec-cond         = yes
   ordern-viscosity         = yes
   ordern-dxyz              = no
   ordern-start             = 0
   ordern-nstpos            = 100
   ordern-nstvisc           = 2
   ordern-nstout            = 10000

Setting any of :mdp-value:`ordern-diffusivity = yes`, :mdp-value:`ordern-onsager = yes`,
:mdp-value:`ordern-elec-cond = yes`, or :mdp-value:`ordern-viscosity = yes` activates the
module during ``gmx grompp`` and ``gmx mdrun``. Output files are rewritten atomically every
``ordern-nstout`` steps (and on the final simulation step), and full accumulator state is
saved to and restored from ``.cpt`` checkpoint files across restarts (including across
changes in MPI PP rank count).

Output files and transport property normalizations
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The output files are GROMACS ``.xvg`` files, written in the format set by ``gmx mdrun -xvg``
(default ``xmgrace``), so they can be read by ``xmgrace`` and the ``gmx`` analysis tools. The
first column is the lag time (in ``ps``). Duplicate lag times at block boundaries are omitted so
it is strictly increasing. Each output file documents its units, species molecule counts, mean
box volume, and slope divisor in ``#NOTE:`` header lines.

Each file starts with the comment block that GROMACS tools write (creation time, program,
executable, working directory, and command line). It is followed by a machine-readable metadata
header shared with the OCTP LAMMPS plugin (``#TITLE:`` when set, ``#OCTP_VERSION: 2.0.0``,
``#ENGINE: gromacs``, ``#PROPERTY:``, ``#UNITS: gromacs``, ``#TIME_UNIT: ps``, ``#MSD_UNIT:``,
``#MEAN_VOLUME_NM3:``, and property-specific keys such as ``#SPECIES_MOLECULES:``,
``#MSD_DIVIDED_BY:``, ``#MEAN_PRESSURE_BAR:``, and ``#ELEC_CHARGES:``), and by ``#NOTE:`` lines.
With :mdp:`ordern-title` set, a ``#TITLE:`` line comes first, as in LAMMPS. Then come the xvg
title, the axis labels, and one legend per data column (``@ s0 legend "MSD__SOL"``, ...), which
holds the column name (``MSD__SOL``, ``MSD_xy``, ...). With ``gmx mdrun -xvg none`` the GROMACS
comment block and the ``@`` lines are left out, and a ``#Time`` line with the tab-separated column
names follows the ``#NOTE:`` lines instead.

Self-diffusivity (``selfdiffusivity.xvg``)
""""""""""""""""""""""""""""""""""""""""""

Tracks unwrapped center-of-mass (COM) displacements of all massive molecule types in the
topology (merging repeated ``molblock`` entries of the same ``moltype``) and shards
per-molecule accumulators across PP ranks (:math:`\mathcal{O}(N_{\text{mol}}/P)` memory per rank).
Directional ``x``, ``y``, ``z`` columns are divided by :math:`2` and the isotropic column
``MSD__<species>`` by :math:`6`, and all are per molecule, i.e. divided by the number
:math:`N_i` of molecules of species :math:`i` (header ``#MSD_DIVIDED_BY: N_i``):

.. math::

   D_i = \frac{\mathrm{d}(\mathrm{MSD}_i)}{\mathrm{d}t}
   \qquad [\mathrm{nm^2\,ps^{-1}} = 10^{-6}\,\mathrm{m^2\,s^{-1}}].

Multicomponent Onsager coefficients (``onsagercoefficient.xvg``)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Tracks collective species COM displacements in the barycentric (system COM) reference frame
for all upper-triangular species pairs :math:`(i \le j)`, guaranteeing the mass-conservation
sum rule :math:`\sum_i M_i L_{ij} = 0`. Factors :math:`6` (isotropic) and :math:`2` (per axis)
and the division by the total number of tracked molecules :math:`N_{\text{tot}} = \sum_k N_k`
are already applied (header ``#MSD_DIVIDED_BY: N_total``), so the linear-regime slope is
:math:`\Lambda_{ij}` in :math:`\mathrm{nm^2\,ps^{-1}}`; multiply by
:math:`N_{\text{tot}} / (\langle V \rangle k_{\mathrm{B}})` for number-flux Onsager coefficients :math:`L_{ij}`
defined with thermodynamic forces :math:`-\nabla(\mu_j / T)` (the same convention as the OCTP LAMMPS plugin).

Electrical conductivity (``electricalconductivity.xvg``)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Requires an overall charge-neutral system and tracks the total unwrapped translational plus
intramolecular dipole moment (including massless virtual sites such as TIP4P ``MW``):

.. math::

   \mathbf{M}(t) = \sum_{m=1}^{N_{\text{mol}}}
   \left[ Q_m(t) \mathbf{R}_m^{\text{unwrap}}(t)
   + \sum_{k \in m} q_k(t) \left(\mathbf{r}_k^{\text{whole}}(t) - \mathbf{R}_m^{\text{whole}}(t)\right) \right]
   \qquad [e\cdot\mathrm{nm}],

with the current atom charges :math:`q_k(t)` and molecular charges :math:`Q_m(t) = \sum_{k \in m} q_k(t)`.
A molecule type listed in :mdp:`ordern-elec-charges` instead contributes
:math:`Q_m^{\text{fixed}} \mathbf{R}_m^{\text{unwrap}}(t)` (a fixed, non-polarizable point charge at its center of
mass), or nothing when its fixed charge is 0.

With factors :math:`6` (``MSD_all``) and :math:`2` (``MSD_x``, ``MSD_y``, ``MSD_z``) applied,
the static ionic/electrical conductivity in SI :math:`\mathrm{S\,m^{-1}}` is:

.. math::

   \sigma = \frac{e^2 \cdot 10^{21}}{k_{\mathrm{B}} \langle V \rangle_{\mathrm{nm^3}} T_{\mathrm{K}}}
   \frac{\mathrm{d}(\mathrm{MSD\_all})}{\mathrm{d}t_{\mathrm{ps}}}.

Shear and bulk viscosity (``viscosity.xvg``)
""""""""""""""""""""""""""""""""""""""""""""

Integrates the full :math:`3\times 3` pressure tensor (including pair, PME reciprocal,
dispersion-correction, constraint, and Leap-Frog full-step averaged kinetic contributions)
using the composite Simpson :math:`1/3` rule over panels of :math:`2 \times \text{ordern-nstvisc}` steps.
Outputs ``MSD_xx``, ``MSD_yy``, ``MSD_zz``, ``MSD_xy``, ``MSD_xz``, ``MSD_yz``, the 3-component
off-diagonal average ``MSD_off``, the 10-weight isotropic average ``MSD_all``, the 6-component
Franco & Firoozabadi average ``MSD_all2``, and the mean-subtracted bulk-viscosity integral
``MSD_bulkvisc``. Values are pre-multiplied by :math:`\langle V \rangle \cdot 10^{-29} / (2 k_{\mathrm{B}})`
so dividing the slope (versus ``ps``) by :math:`T` (in ``K``) gives :math:`\eta` and :math:`\zeta`
directly in SI :math:`\mathrm{Pa\cdot s}`:

.. math::

   \eta = \frac{1}{T_{\mathrm{K}}} \frac{\mathrm{d}(\mathrm{MSD\_all2})}{\mathrm{d}t_{\mathrm{ps}}},
   \qquad
   \zeta = \frac{1}{T_{\mathrm{K}}} \frac{\mathrm{d}(\mathrm{MSD\_bulkvisc})}{\mathrm{d}t_{\mathrm{ps}}}
   \qquad [\mathrm{Pa\cdot s}].

CPU, MPI domain decomposition, and GPU execution
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* **Coordinate synchronization:** Position and dipole observables sample immediately after
  trajectory/checkpoint I/O prior to coordinate integration, where CPU and GPU update paths
  both hold synchronized :math:`\mathbf{r}(t)`. Choosing ``ordern-nstpos`` as a multiple of
  ``nstlist`` avoids any extra GPU-to-host coordinate transfers.
* **Viscosity on GPUs:** Requesting ``ordern-viscosity = yes`` enables full virial and
  Leap-Frog half-step kinetic energy evaluation on ``ordern-nstvisc`` steps. On GPU-resident
  runs (``-nb gpu -pme gpu -update gpu``), small ``ordern-nstvisc`` values trigger host
  virial reductions and CUDA-graph resets on virial steps; enable ``ordern-viscosity`` only
  in runs where viscosity is desired (typically ``ordern-nstvisc = 2`` to ``5``).

Extending Order-n with custom observables
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The correlation engine (``gmx::OrderNSampler`` in ``src/gromacs/applied_forces/ordern/ordern_sampler.h``)
supports two correlation modes:

1. ``OrderNCorrelationMode::AutoMSD``: :math:`\langle [X_k(t+\tau) - X_k(t)]^2 \rangle` (plus optional linear drift).
2. ``OrderNCorrelationMode::SymmetricCrossMSD``: :math:`\langle \Delta\mathbf{X}_a(\tau)\cdot\Delta\mathbf{X}_b(\tau) \rangle` for :math:`a \le b`.

To add a new observable, implement ``gmx::IOrderNObservable`` (``ordern_observable.h``), push
samples into a ``gmx::OrderNSampler``, and register it in ``createConfiguredObservables()`` inside
``ordern_mdmodule.cpp``.
