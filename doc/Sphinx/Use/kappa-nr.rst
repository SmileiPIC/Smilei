Sampling the isotropic, non-relativistic, kappa distribution
------------------------------------------------------------

With ``momentum_initialization = "kappa-nr"``, a species is initialized with the
isotropic, non-relativistic :math:`\kappa`-distribution

.. math::

  f^\kappa(\mathbf{v}) = \frac{1}{\left[\pi(2\kappa-3)v_T^2\right]^{3/2}}
  \frac{\Gamma(\kappa+1)}{\Gamma(\kappa-\tfrac12)}
  \left[1+\frac{\mathbf{v}^2}{(2\kappa-3)\,v_T^2}\right]^{-(\kappa+1)}

where :math:`\kappa > 3/2` is given by the parameter ``kappa`` and
:math:`v_T^2 = T/m` is fixed by ``temperature``. The width :math:`(2\kappa-3)v_T^2` is
chosen such that :math:`\langle \mathcal{E} \rangle = \tfrac32 T` exactly, consistant 
with the Maxwell-Jüttner distribution.

**Sampling method.** The :math:`\kappa`-distribution is a trivariate Student-t, which
can be generated exactly by dividing three normal variates by a single gamma
variate [`Abdul & Mace (2015) <https://doi.org/10.1063/1.4933005>`_; see also
`Zenitani & Nakano (2022) <https://doi.org/10.1063/5.0117628>`_]:

.. math::

  \mathbf{v} = v_T\,\sqrt{\frac{2\kappa-3}{2\,G}}\;\mathbf{g},
  \qquad \mathbf{g}\sim\mathcal{N}(0,I_3),
  \quad G\sim\Gamma\!\left(\kappa-\tfrac12,1\right).

This requires no tabulated cumulative distribution, and the direction is isotropic by construction. 
The gamma variate uses the `Marsaglia & Tsang (2000) <https://doi.org/10.1145/358407.358414>`_ generator, 
always applicable since its condition (shape :math:`=\kappa-1/2\geq 1`) is satisfied for :math:`\kappa > 3/2`.

Because the distribution is defined on velocities, its power-law tail formally
extends beyond :math:`c`. Samples with :math:`\gamma` above the parameter
``kappa_gamma_max`` (default 20) are rejected and redrawn. The discarded
fractions of particles and of kinetic energy are computed analytically and
printed at startup; an error is raised if the latter exceeds 10%, indicating
that the non-relativistic kappa distribution does not apply for the requested
:math:`(\kappa, T)`. The result is very insensitive to ``kappa_gamma_max``
itself beyond 20.

The distribution is sampled in the distribution rest frame.
A drift given by ``mean_velocity`` can be applied with the same Lorentz
transformation as for the other distributions (flipping method described in
`Zenitani (2015) <http://dx.doi.org/10.1063/1.4919383>`_), so the drifting
distribution is the Lorentz-boosted one (not a Galilean shift).

.. image:: /_static/kappa-nr_distribution.png
  :width: 100%
