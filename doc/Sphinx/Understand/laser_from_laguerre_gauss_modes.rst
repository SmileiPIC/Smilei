Lasers from Laguerre-Gauss modes
--------------------------------

The transverse field components of a paraxial laser pulse can be modeled as a sum of Laguerre-Gauss (LG) modes,
each with a complex coefficient.
The laser profile ``LaserLaguerreGaussianAM`` injects such a laser from the ``xmin`` boundary in ``"AMcylindrical"`` geometry
(see :doc:`azimuthal_modes_decomposition`). It can be used to inject one or few LG modes defined by the user, or for the many LG modes
of a laser field reconstructed from fluence images, for example by the cylindrical GSA-MD
(Gerchberg-Saxton algorithm with Mode Decomposition) described in
`F. Massimo et al., Laser field reconstruction for the modeling of laser-plasma interaction in cylindrical geometry (2026)
<https://doi.org/10.1103/m1lt-wz5hhi>`_ and implemented in the `GSA-MD library <https://github.com/GSA-MD/GSA-MD>`_.
Examples of namelists, for the propagation in vacuum and for laser wakefield acceleration
of a laser reconstructed by the GSA-MD, can be found in the repository
`Smilei_import_GSA_MD_results <https://github.com/SmileiPIC/Smilei_import_GSA_MD_results>`_.

This page presents the LG modes, the convention for their coefficients and the equations used
to compute the injected fields.
These equations generalize those of Section VII of the article cited above
to complex time envelopes (see :ref:`below <LGComplexTimeEnvelope>`).

----

The Laguerre-Gauss modes
^^^^^^^^^^^^^^^^^^^^^^^^

All the quantities are in normalized units (see :doc:`units`): in particular, lengths are in units of
:math:`c/\omega_r` and the laser angular frequency :math:`\omega` is in units of :math:`\omega_r`.
The LG modes propagate along the ``x`` axis, on the axis :math:`r=0`, with a waist :math:`w_0`
at the focal plane :math:`x=x_f`. Their waist, the radius of curvature of their wavefront
and their Gouy phase at the position :math:`x` are

.. math::
  :label: LGBeamParameters

  w(x) = w_0\sqrt{1+\left(\frac{x-x_f}{x_R}\right)^2}, \qquad
  \frac{1}{R(x)} = \frac{x-x_f}{(x-x_f)^2+x_R^2},

  \psi_{pl}(x) = (2p+|l|+1)\arctan\left(\frac{x-x_f}{x_R}\right),

where :math:`x_R = \omega w_0^2/2` is the Rayleigh length.
Note: that waist corresponds to the real value of the waist only for the fundamental mode, i.e. the Gaussian beam.

The LG mode with radial index :math:`p \geq 0` and azimuthal index :math:`l`
(the latter can take positive and negative values, or be equal to zero) is

.. math::
  :label: LGMode

  LG^{pl}(x,r,\theta) = \mathcal{LG}^{pl}(x,r)\, e^{il\theta},

  \mathcal{LG}^{pl}(x,r) = \sqrt{\frac{2\,p!}{\pi\,(p+|l|)!}}\;\frac{1}{w(x)}
  \left(\frac{\sqrt{2}\,r}{w(x)}\right)^{|l|} L_p^{|l|}\left(\frac{2r^2}{w(x)^2}\right)
  e^{-r^2/w(x)^2}\; e^{i\omega r^2/(2R(x))}\; e^{-i\psi_{pl}(x)},

where :math:`L_p^{|l|}` are the generalized Laguerre polynomials.
With this normalization, :math:`\int_0^{2\pi}\int_0^{\infty} |LG^{pl}|^2\, r\,dr\,d\theta = 1` at every position :math:`x`.
These are the helical LG modes of the article cited above (its Eq. 16), with the lengths in normalized units.

----

The coefficients
^^^^^^^^^^^^^^^^

The complex envelope of the Cartesian component of the transverse electric field of the laser
on the polarization direction, not counting its time dependence,
is the sum :math:`\sum_{p,l} C_{pl}\, LG^{pl}(x,r,\theta)`, where the complex coefficients :math:`C_{pl}`
are in normalized units, i.e. such that the field is in units of :math:`m_e\omega_r c/e`.

The coefficients are given to ``LaserLaguerreGaussianAM`` as a dictionary ``{(p, l): C_pl}``,
whose keys are the indices of the LG modes. The modes with a zero coefficient are ignored.
For example, a single LG mode with :math:`p=0` and :math:`l=1` is defined by::

  coefficients = {(0, 1): 50.}

**Coefficients from an array.**
Mode decompositions often store the coefficients in an array. For example, the GSA-MD library stores
the coefficient of the mode :math:`(p, l)` in the element ``[p, column]`` of an array of shape
``(max_index_p+1, 2*max_index_l+1)``, whose columns correspond to :math:`l = 0, 1, ..., l_{max}, -1, ..., -l_{max}`.
The dictionary of the non-zero coefficients can then be built in the namelist with::

  l_of_column           = list(range(0, max_index_l+1)) + list(range(-1, -max_index_l-1, -1))
  coefficients_LG_modes = { (p, l): coefficients_array[p, column]
                            for p in range(0, max_index_p+1)
                            for column, l in enumerate(l_of_column)
                            if coefficients_array[p, column] != 0. }

**Units of the modes and of the coefficients.**
Because of the factor :math:`1/w(x)` in Eq. :eq:`LGMode`, the LG modes have the dimension of the inverse of a length,
so that their normalization integral :math:`\int |LG^{pl}|^2\, r\,dr\,d\theta = 1` is dimensionless.
Since the electric field is the product of a coefficient and a LG mode, the coefficients have
the dimension of an electric field multiplied by a length:

* in SI units, the LG modes are in 1/m and the coefficients :math:`C_{pl}^{SI}` are in V;
* in normalized units (see :doc:`units`), the LG modes are in units of :math:`\omega_r/c` and the coefficients :math:`C_{pl}`
  are in units of :math:`E_r\, c/\omega_r = m_e c^2/e`, where :math:`E_r = m_e\omega_r c/e` is the reference electric field
  and :math:`c/\omega_r` the reference length.

Note that the unit of the coefficients, :math:`m_e c^2/e \simeq 511` kV, does not depend on the reference angular frequency :math:`\omega_r`.

**Energy.**
Since the LG modes are orthonormal, the integral of :math:`|E|^2` on a transverse plane is
:math:`\sum_{p,l}|C_{pl}|^2` (Parseval theorem). In SI units, a laser with this transverse field multiplied by a time envelope :math:`T(t)`
has an energy

.. math::
  :label: LGEnergy

  U_{laser} = \frac{1}{2}\,\varepsilon_0\, c \left(\sum_{p,l}|C_{pl}^{SI}|^2\right) \int |T(t)|^2\, dt ,

in J, with the coefficients :math:`C_{pl}^{SI}` in V and the time :math:`t` in s.

The coefficients are not rescaled by the laser profile: to obtain a given energy, the coefficients must be multiplied
by the appropriate real factor before being given to ``LaserLaguerreGaussianAM``.

**Maximum field.**
To define a laser with a given maximum value of the normalized vector potential :math:`a_{max}`,
i.e. with a maximum electric field :math:`a_{max}\,\omega` in normalized units,
the coefficient of a single LG mode can be chosen from the maximum of :math:`|\mathcal{LG}^{pl}|` at the focal plane
(for a time envelope with maximum 1 and a linear polarization).
For :math:`p=0`, this maximum is at :math:`r = w_0\sqrt{|l|/2}`, which gives

.. math::
  :label: LGMaximumField

  |C_{0l}| = \frac{a_{max}\,\omega\, w_0}{\sqrt{2/(\pi\,|l|!)}\;(|l|/e)^{|l|/2}},

i.e. :math:`|C_{00}| = a_{max}\,\omega\,w_0\sqrt{\pi/2}` for a Gaussian beam (:math:`l=0`).
For :math:`p>0`, the maximum can be computed numerically from Eq. :eq:`LGMode`, for example::

  import numpy as np
  from scipy.special import genlaguerre, factorial
  r              = np.linspace(0., 5*w0*np.sqrt(p+abs(l)+1), 200001)
  LG_pl_at_focus = ( np.sqrt(2*factorial(p)/(np.pi*factorial(p+abs(l)))) / w0
                     * (np.sqrt(2)*r/w0)**abs(l) * genlaguerre(p, abs(l))(2*r**2/w0**2)
                     * np.exp(-r**2/w0**2) )
  C_pl           = a_max * omega / np.max(np.abs(LG_pl_at_focus))

Only the modulus of the coefficient sets the amplitude: its phase is free.
For a superposition of LG modes, the maximum of the field depends on :math:`\theta` and on the relative phases of the coefficients,
and it is not necessarily at the focal plane: it can be found by evaluating the sum of the modes of Eq. :eq:`LGMode`
on a grid of :math:`(r,\theta)` at different positions :math:`x`.

**Conversion from SI units.**
If the coefficients :math:`C_{pl}^{SI}` in V are defined with the LG modes of Eq. :eq:`LGMode` with the lengths in meters
(as in the GSA-MD library, after a rescaling of the energy), the coefficients in normalized units are

.. math::
  :label: LGCoefficientsConversion

  C_{pl} = \frac{C_{pl}^{SI}}{E_r\; c/\omega_r} = \frac{e\, C_{pl}^{SI}}{m_e c^2}.

Dividing the coefficients only by :math:`E_r` would not be enough, because the numerical values of the LG modes
also depend on the unit of length: the value of a LG mode in normalized units is its value in SI units
multiplied by :math:`c/\omega_r` in meters, i.e. :math:`LG^{pl}_{SI}(r) = \frac{\omega_r}{c}\, LG^{pl}\left(\frac{\omega_r}{c}\,r\right)`,
with :math:`r` and :math:`c/\omega_r` in meters.

----

The injected laser field
^^^^^^^^^^^^^^^^^^^^^^^^

The laser is injected from the ``xmin`` boundary :math:`x=0`, by imposing the transverse magnetic field
:math:`\mathbf{B}_\perp = \mathbf{e}_x \times \mathbf{E}_\perp` (in normalized units).
Its time dependence is given by the time envelope :math:`T(t)` (the argument ``time_envelope``),
the carrier at the angular frequency :math:`\omega` and the phase offset :math:`\varphi_0` (the argument ``phase_offset``),
gathered in the time factor

.. math::
  :label: LGTimeFactor

  \mathcal{T}(t) = T(t)\; e^{-i\omega t}\; e^{-i\varphi_0}.

The field is then

.. math::
  :label: LGInjectedField

  \mathbf{B}_\perp(r,\theta,t) = \mathrm{Re}\left[\sum_{l} U_l(r)\, e^{il\theta}\; \mathcal{T}(t)
  \left( b_y \mathbf{e}_y + b_z \mathbf{e}_z \right) \right],
  \qquad U_l(r) = \sum_p C_{pl}\, \mathcal{LG}^{pl}(0,r),

where :math:`U_l` gathers the modes with the same azimuthal index :math:`l`.
The complex amplitudes :math:`(b_y, b_z)` of the magnetic field components are defined by the arguments ``polarization_phi``
and ``ellipticity``, as for the other laser profiles (:math:`|b_y|^2+|b_z|^2=1`).
For a linear polarization of the electric field along ``y`` (``polarization_phi = 0`` and ``ellipticity = 0``),
:math:`b_y = 0` and :math:`b_z = 1`.

**Decomposition in azimuthal modes.**
As shown in `F. Massimo et al., Phys. Rev. E. (2026) <https://doi.org/10.1103/m1lt-wz5h>`_
for linear polarization, the LG modes can be injected analytically in ``"AMcylindrical"`` geometry.
In this geometry, each cylindrical field component is decomposed as
:math:`G(x,r,\theta) = \sum_{m} \mathrm{Re}\left[\tilde{G}^m(x,r)\, e^{-im\theta}\right]`
(see :doc:`azimuthal_modes_decomposition`).
The cylindrical components of Eq. :eq:`LGInjectedField`,
:math:`B_r = B_y\cos\theta + B_z\sin\theta` and :math:`B_\theta = -B_y\sin\theta + B_z\cos\theta`, are

.. math::
  :label: LGBrBtheta

  B_r      = \mathrm{Re}\left[\sum_{l} U_l\,\mathcal{T}\left( \beta_r^{+}\, e^{i(l+1)\theta} + \beta_r^{-}\, e^{i(l-1)\theta} \right)\right],
  \qquad \beta_r^{\pm} = \frac{b_y \mp i b_z}{2},

  B_\theta = \mathrm{Re}\left[\sum_{l} U_l\,\mathcal{T}\left( \beta_\theta^{+}\, e^{i(l+1)\theta} + \beta_\theta^{-}\, e^{i(l-1)\theta} \right)\right],
  \qquad \beta_\theta^{\pm} = \frac{b_z \pm i b_y}{2}.

Each LG mode of index :math:`l` therefore contributes to the azimuthal modes :math:`m=|l+1|` and :math:`m=|l-1|`.
A term :math:`\mathrm{Re}\left[c\, e^{i(l\pm1)\theta}\right]` with :math:`l\pm1 \neq 0` contributes to the mode :math:`m=|l\pm1|` with :math:`c` if :math:`l\pm1<0`,
and with its complex conjugate :math:`c^*` if :math:`l\pm1>0`, since :math:`\mathrm{Re}[c\,e^{i(l\pm1)\theta}] = \mathrm{Re}[c^*\,e^{-i(l\pm1)\theta}]`.
A term with :math:`l\pm1=0` (i.e. :math:`l=\mp1`) contributes to the mode :math:`m=0`, which is the average over :math:`\theta` of the field.
Since the field is real, the mode :math:`m=0` is real: the term contributes with :math:`\mathrm{Re}[c] = (c+c^*)/2`.
Note that the relation :math:`\mathrm{Re}[c] = \mathrm{Re}[\tilde{G}^0]` alone would not determine the imaginary part of :math:`\tilde{G}^0`:
it is the condition that the mode :math:`m=0` is real, assumed in the azimuthal decomposition of real fields, that makes it unique.

.. _LGComplexTimeEnvelope:

**Complex time envelopes.**
The time envelope :math:`T(t)` can be complex, for example to define a chirp or a pulse with a given spectral phase.
Since :math:`c = \beta\, U_l\,\mathcal{T}` for each term, the conjugated terms contain :math:`\mathcal{T}^*`, and not :math:`\mathcal{T}`.
Each mode is thus the sum of a term proportional to :math:`\mathcal{T}` and of a term proportional to :math:`\mathcal{T}^*`:

.. math::
  :label: LGModes

  \tilde{B}_r^m(r,t)      = C_{r,\mathcal{T}}^m(r)\;\mathcal{T}(t) + C_{r,\mathcal{T}^*}^m(r)\;\mathcal{T}^*(t),

  \tilde{B}_\theta^m(r,t) = C_{\theta,\mathcal{T}}^m(r)\;\mathcal{T}(t) + C_{\theta,\mathcal{T}^*}^m(r)\;\mathcal{T}^*(t),

where the coefficient of the time factor :math:`C_{r,\mathcal{T}}^m` is the sum of the terms :math:`\beta_r^{\pm} U_l` contributing
to the mode :math:`m` without conjugate, and the coefficient of the conjugate time factor :math:`C_{r,\mathcal{T}^*}^m` is the sum of
the terms :math:`(\beta_r^{\pm} U_l)^*` contributing to the mode :math:`m` with conjugate (the same for :math:`B_\theta`).
For :math:`m \geq 1`, these two coefficients are independent, since they are sums of the contributions of different LG modes.
For :math:`m=0`, each term contributes half to each of them, so that :math:`C_{\mathcal{T}^*}^0 = (C_{\mathcal{T}}^0)^*`
and the mode :math:`m=0` is real.

For a linear polarization along ``y`` (:math:`\beta_r^{\pm} = \mp i/2`, :math:`\beta_\theta^{\pm} = 1/2`),
the contributions of a LG mode of index :math:`l` are:

.. math::
  :label: LGModesLinearPolarization

  l = 0:     & \qquad \tilde{B}_r^{1}         = \frac{i}{2}\left[U_0\,\mathcal{T} + U_0^*\,\mathcal{T}^*\right], \qquad
                       \tilde{B}_\theta^{1}    = \frac{1}{2}\left[U_0\,\mathcal{T} + U_0^*\,\mathcal{T}^*\right], \\
  l > 0:     & \qquad \tilde{B}_r^{l+1}       = \frac{i}{2}\, U_l^*\,\mathcal{T}^*, \qquad
                       \tilde{B}_\theta^{l+1}  = \frac{1}{2}\, U_l^*\,\mathcal{T}^*, \\
  l \geq 2:  & \qquad \tilde{B}_r^{l-1}       = -\frac{i}{2}\, U_l^*\,\mathcal{T}^*, \qquad
                       \tilde{B}_\theta^{l-1}  = \frac{1}{2}\, U_l^*\,\mathcal{T}^*, \\
  l = 1:     & \qquad \tilde{B}_r^{0}         = \mathrm{Re}\left[\frac{i}{2}\, U_1\,\mathcal{T}\right], \qquad
                       \tilde{B}_\theta^{0}    = \mathrm{Re}\left[\frac{1}{2}\, U_1\,\mathcal{T}\right], \\
  l < 0:     & \qquad \tilde{B}_r^{|l|+1}     = \frac{i}{2}\, U_l\,\mathcal{T}, \qquad
                       \tilde{B}_\theta^{|l|+1} = \frac{1}{2}\, U_l\,\mathcal{T}, \\
  l \leq -2: & \qquad \tilde{B}_r^{|l|-1}     = -\frac{i}{2}\, U_l\,\mathcal{T}, \qquad
                       \tilde{B}_\theta^{|l|-1} = \frac{1}{2}\, U_l\,\mathcal{T}, \\
  l = -1:    & \qquad \tilde{B}_r^{0}         = \mathrm{Re}\left[-\frac{i}{2}\, U_{-1}\,\mathcal{T}\right], \qquad
                       \tilde{B}_\theta^{0}    = \mathrm{Re}\left[\frac{1}{2}\, U_{-1}\,\mathcal{T}\right].

For a real time envelope and :math:`m \geq 1`, these are Eqs. 40-42 of the article cited above, where :math:`T` appears unconjugated
in all the terms (in the article, :math:`\mathcal{T}(t)` at :math:`x=0` corresponds to :math:`T(\xi)\,e^{ik_0\xi}`, with :math:`\xi = x-ct`).
For a complex time envelope, the conjugated terms must contain :math:`T^*`, as in Eq. :eq:`LGModesLinearPolarization`:
otherwise the chirp or the spectral phase would have the opposite sign in the conjugated terms.
For :math:`m=0`, the contributions of the LG modes with :math:`l=\pm1` are the real part of those of Eqs. 40-42 of the article,
which give the same physical field but also have an imaginary part. This imaginary part is not part of the field:
injected in a simulation, it would propagate in the mode :math:`m=0` without acting on the particles,
and it would be counted in the electromagnetic energy computed from the azimuthal modes (e.g. the scalar ``Uelm``).

**Number of azimuthal modes.**
The LG modes with :math:`|l| \leq l_{max}` contribute to the azimuthal modes up to :math:`m = l_{max}+1`,
so that all their contributions are taken into account if ``number_of_AM`` :math:`\geq l_{max}+2`.
Otherwise, the contributions to the modes :math:`m \geq` ``number_of_AM`` are neglected and a warning is printed.
The azimuthal modes of the simulation that receive no contribution are set to zero.

**Implementation.**
The functions of ``space_time_profile_AM`` are evaluated at every timestep for every radius of the ``xmin`` boundary.
To avoid recomputing the LG modes, the coefficients :math:`C_{\mathcal{T}}^m(r)` and :math:`C_{\mathcal{T}^*}^m(r)`
of all the functions are computed the first time a radius :math:`r` is met and stored in a dictionary.
Since all the functions are evaluated at the same time :math:`t` during a timestep, the time factor :math:`\mathcal{T}(t)`
is computed only when :math:`t` changes, and used for all the radii and all the azimuthal modes.
Each evaluation then requires only the two products of Eq. :eq:`LGModes`.