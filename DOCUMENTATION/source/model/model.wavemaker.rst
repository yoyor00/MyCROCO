.. _wavemaker:

Wavemaker
=========

``WAVE_MAKER`` is useful for wave-resolving simulations in the nearshore zone. 
In wave-resolving nearshore problems, a spectrum of linear waves can be forced at 
the offshore boundary via an analytical wavemaker (parameters set in ``croco.nml`` and 
used in ``wave_maker.h`` as part of the ana_bry subroutine). By default, the spectrum is based 
on a JONSWAP statistical distribution and has frequency and directional spreading.

A single-sum wavemaker (i.e. each component of the wave has a distinct frequency
and direction) is implemented in CROCO to avoid the problem of coherent wave
interference arising from double-summation methods (:cite:t:`treillou_wavemaker_2024`).
With a double sum, each frequency is repeated in several directions. These components
stay phase-locked and produce a fixed pattern of wave height in the domain, which shows
up as mean currents varying alongshore on an alongshore-uniform beach.
A single-sum wavemaker solves this problem and is also much more cost-effective 
(and does not require high-frequency resolution).

.. note:: 
    
    Wave breaking needs no specific treatment: with the non-hydrostatic solver (``NBQ``) and
    WENO5 advection scheme, breaking waves steepen into bores that are handled by the shock-capturing
    scheme, without a breaking criterion or roller model. The breaking energy goes to mean
    currents and, through the 3D turbulence closure, to subgrid turbulence
    (:cite:t:`marchesiello_tridimensional_2021`).


Formulation
-----------

The offshore wavemaker is used with ``OBC_WEST`` (default) or with ``OBC_EAST`` together
with ``WAVE_MAKER_EAST``, providing BRY array values 
for free surface elevation :math:`\eta` and the cross-shore, alongshore 
and vertical velocities :math:`(u,v,w)`. In the spectral case (``WAVE_MAKER_SPECTRUM``),
they read:

.. math::

  \eta_{bc}(x,y,t)=\sum_{i=1}^{N\times M} a_i \cos\psi_i, \qquad \psi_i = k_{x,i}x +k_{y,i}y - \omega_i t - \phi_{i}

  u_{bc}(x,y,z,t)=\left[\sum_{i=1}^{N\times M} a_i \frac{\omega_i}{k_i}\cos\theta_i \cos\psi_i\right] \frac{k_p\cosh(k_p(z+h))}{\sinh(k_p h)}

  v_{bc}(x,y,z,t)=\left[\sum_{i=1}^{N\times M} a_i \frac{\omega_i}{k_i}\sin\theta_i \cos\psi_i\right] \frac{k_p\cosh(k_p(z+h))}{\sinh(k_p h)}

  w_{bc}(x,y,z,t)=\left[\sum_{i=1}^{N\times M} a_i\, \omega_i \sin\psi_i\right] \frac{\sinh(k_p(z+h))}{\sinh(k_p h)}

with:

* :math:`a_i = a_m \sqrt{\frac{D(\theta_i) S(\omega_i) d\omega}{\sum_i D(\theta_i) S(\omega_i) d\omega}}` : 
  amplitude given by the statistical distribution 
  :math:`S(\omega_i,\theta_i)=S(\omega_i) \times D(\theta_i)`, the product of a 
  JONSWAP frequency spectrum :math:`S(\omega_i)` and a Gaussian-type directional 
  spectrum :math:`D(\theta_i)`. :math:`i` is the index of spectral distribution in 
  frequency and direction; N and M are the number of frequencies and directions; 
  and :math:`d\omega` is frequency resolution. With ``WAVE_MAKER_DSPREAD``, :math:`N=50` and
  :math:`M=31` (set in ``forces.h``); otherwise :math:`M=1` and :math:`\theta_i=\theta_m`.

* :math:`a_m=\sqrt{H_s^2/8}` is the root-mean-square (rms) wave amplitude (related to significant wave 
  height :math:`H_s`).

* :math:`\theta_i, \theta_m, \sigma_{\theta}`: the i-th wave direction, mean wave 
  direction, and directional spread around the mean. 

* :math:`k_{x,i}=k_i \cos(\theta_i)`, :math:`k_{y,i}=k_i \sin(\theta_i)` : cross-shore and
  alongshore wavenumbers (:math:`k_i` 
  being the linear theory wavenumber given by :math:`\omega_i^2 = g k_i \tanh(k_i h)` 
  with :math:`h` the water depth at the boundary)

* :math:`\omega_p, k_p` : peak frequency and wavenumber, 

* :math:`\phi_i` is a uniformly distributed random phase (for reproducibility, a fixed
  seed is used). 

The bracketed sums are the depth-integrated volume fluxes of linear theory: each component
carries its own transport :math:`a_i\,\omega_i/k_i` in its own direction :math:`\theta_i`,
while the vertical structure is that of the peak wavenumber :math:`k_p` (the profile
:math:`k_p\cosh(k_p(z+h))/\sinh(k_p h)` has a depth average of :math:`1/h`).
:math:`w_{bc}` is only imposed if ``W_FRC_BRY`` is defined.

At startup, the wave amplitudes are multiplied by a ramp :math:`\tanh(t/T_p)`.

Input parameters
----------------

Input parameters for the wavemaker are set in **croco.nml** in the ``&croco_wave_maker`` namelist group 
(e.g., :ref:`flashrip` test case):

::

    &croco_wave_maker
        ! CPP: WAVE_MAKER
        ! RMS wave amplitude [m].
        wmaker_amp = 0.24
        ! Peak wave period [s].
        wmaker_prd = 13.0
        ! Mean wave direction [degrees].
        wmaker_dir = 0.0
        ! Directional spread [degrees].
        wmaker_dsp = 30.0
        ! Frequency spread – gamma parameter in the JONSWAP spectrum.
        wmaker_fsp = 3.3
        ! First frequency [Hz] (WAVE_MAKER_BICHROMATIC mode).
        wmaker_wf1 = 0.0
        ! Second frequency [Hz] (WAVE_MAKER_BICHROMATIC mode).
        wmaker_wf2 = 0.0
        ! Amplitude of the first bichromatic component [m].
        wmaker_wa1 = 0.0
        ! Amplitude of the second bichromatic component [m].
        wmaker_wa2 = 0.0
    /

``wmaker_amp``: rms wave amplitude :math:`a_m=\sqrt{H_s^2/8}` 

``wmaker_prd``: peak period :math:`T_p = 2 \pi / \omega_p`

``wmaker_dir``: mean wave angle :math:`\theta_m` (0 for shore-normal incidence; 180° is added
internally with ``WAVE_MAKER_EAST``)

``wmaker_dsp``: directional spread :math:`\sigma_{\theta}`

``wmaker_fsp``: peak enhancement factor :math:`\gamma` of JONSWAP spectrum

``wmaker_wf1``, ``wmaker_wf2``: frequencies [Hz] of the two components (``WAVE_MAKER_BICHROMATIC`` only)

``wmaker_wa1``, ``wmaker_wa2``: amplitudes [m] of the two components (``WAVE_MAKER_BICHROMATIC`` only)

.. note:: 
    
    The directional spread is essential for generating short-crested waves 
    (and flash rips). The mean crest length should vary as 
    :math:`\lambda_p/(2 \sin{\sigma_{\theta}})`, with  :math:`\lambda_p=2 \pi / k_p` 
    the peak wavelength.

.. note:: 
    
    If neither ``WAVE_MAKER_SPECTRUM`` nor ``WAVE_MAKER_BICHROMATIC`` is defined, the wavemaker
    produces a monochromatic
    wave with a Stokes second-order correction (see `Monochromatic waves`_ section
    below).


**Related CPP options:**

====================== =================================================================
WAVE_MAKER             Activate Wavemaker for wave resolving nonhydrostatic case
WAVE_MAKER_EAST        Apply WAVE_MAKER at eastern boundary (default: western boundary)
WAVE_MAKER_SPECTRUM    Activate Wave spectrum with frequency spread (default: JONSWAP)
WAVE_MAKER_DSPREAD     Add directional spread in wave spectrum
WAVE_MAKER_JONSWAP     Activate JONSWAP spectrum (default)
WAVE_MAKER_GAUSSIAN    Activate Gaussian spectrum
WAVE_MAKER_BICHROMATIC Activate bichromatic waves (two components with prescribed frequencies and amplitudes)
WAVE_MAKER_DATA        Read wave components (amplitude, frequency, phase, wavenumber) from datwaves.txt
WAVE_MAKER_DSPREAD_PER Correct wave directions for periodicity (set automatically with WAVE_MAKER_DSPREAD and NS_PERIODIC)
====================== =================================================================

*Preselected options:*

::

#ifdef WAVE_MAKER
# if defined WAVE_MAKER_JONSWAP || defined WAVE_MAKER_GAUSSIAN
#  define WAVE_MAKER_SPECTRUM
# endif
# ifdef WAVE_MAKER_SPECTRUM
#  ifdef WAVE_MAKER_JONSWAP
#  elif defined WAVE_MAKER_GAUSSIAN
#  else
#   define WAVE_MAKER_JONSWAP /* default */
#  endif
# endif
# if defined WAVE_MAKER_DSPREAD && defined NS_PERIODIC
#  define WAVE_MAKER_DSPREAD_PER /* correct direction for periodicity */
# endif
# ifndef WAVE_MAKER_SPECTRUM
#  define STOKES_WAVES
# endif
#endif


JONSWAP spectrum
----------------

As previously said, the spectrum distribution is the product of a JONSWAP 
frequency spectrum :math:`S(\omega)` and a Gaussian-type directional 
spectrum :math:`D(\theta)` : :math:`S(\omega,\theta)=S(\omega) \times D(\theta)`. 

The JONSWAP spectrum is formulated in CROCO as follows:

.. math::

    S(\omega) = H_s^2 \beta_J \omega_p^4 \omega^{-5} \exp [-1.25 \omega^{-4}\omega_p^4] \gamma^r

function of the significant wave height :math:`H_s`, peak wave frequency :math:`\omega_p`, peak 
enhancement factor :math:`\gamma`, and:

.. math::

    r = \exp{ \left [ -\frac{1}{2} \left ( \frac{\omega - \omega_p}{\sigma_{\omega} \omega_p} \right )^2 \right ]}

.. math::

    \sigma_{\omega} = \begin{cases} 0.07 & \text{if } \omega \leq \omega_p \\ 0.09 & \text{if } \omega > \omega_p \end{cases}

.. math::

    \beta_J = \frac{0.06238 (1.094 - 0.01915 \log{\gamma})}{0.23+0.0336\gamma - 0.185(1.9+\gamma)^{-1}}

The directional spectrum around the mean direction :math:`\theta_m`, with directional 
spread :math:`\sigma_{\theta}`, is:

.. math::

    D(\theta) = \exp{\left[-\left(\frac{\theta - \theta_m}{1.5 \sigma_{\theta}}\right)^2\right]}

with :math:`\int_{\theta_{min}}^{\theta_{max}} D(\theta) d\theta = 1` to ensure that 
the directional spread (:math:`\sigma_{\theta}`) around the mean wave angle does not 
affect wave energy.

The spectrum is discretised into :math:`N \times M` components with distinct frequencies
evenly spaced between :math:`0.2\,\omega_p` and :math:`5\,\omega_p`, and the amplitudes are
normalised so that :math:`\sum_i a_i^2 = a_m^2`. With ``WAVE_MAKER_DSPREAD``, each frequency
is assigned one of :math:`M` directions spanning :math:`\theta_m \pm 90^\circ`, clipped to the
half-plane of waves entering the domain.

With ``WAVE_MAKER_GAUSSIAN``, the JONSWAP shape is replaced by a narrow Gaussian frequency
spectrum, :math:`S(\omega) \propto \exp[-((\omega-\omega_p)/0.05)^2]` with :math:`\omega` in
rad/s.


Monochromatic waves
-------------------

When neither ``WAVE_MAKER_SPECTRUM`` nor ``WAVE_MAKER_BICHROMATIC`` is defined, the
wavemaker produces a monochromatic wave of amplitude :math:`a` (``wmaker_amp``), period
:math:`T = 2\pi/\omega` (``wmaker_prd``) and mean direction :math:`\theta_m`
(``wmaker_dir``). In this case ``STOKES_WAVES`` is automatically activated, adding a
second-order Stokes correction to both the free surface and the velocity boundary
conditions.

Defining the phase :math:`\psi = k\cos\sigma_\theta\,(x\cos\theta_m + y\sin\theta_m) - \omega t`
and the spreading factor
:math:`C = \cos\left[k\sin\sigma_\theta\,(-x\sin\theta_m + y\cos\theta_m)\right]`, the
boundary conditions are:

.. math::

    \eta_{bc} = C\left[a\cos\psi + \frac{a^2 k\,(3 - \tanh^2(kh))}{4\,\tanh^3(kh)}\cos 2\psi\right]

.. math::

    u_{bc}(z) = a\omega\cos\theta_m\, C \Big[&
        \frac{\cosh(k(z+h))}{\sinh(kh)}\cos\psi \\
        &+ \frac{3\,ak}{4}\frac{\cosh(2k(z+h))}{\sinh^4(kh)}\cos 2\psi
    \Big]

and similarly for :math:`v_{bc}` with :math:`\sin\theta_m` in place of :math:`\cos\theta_m`.
The vertical velocity :math:`w_{bc}` (with ``W_FRC_BRY``) has the same form, with the
factor :math:`\cos\theta_m` removed, :math:`\cosh` replaced by :math:`\sinh` and
:math:`\cos` by :math:`\sin`.
The first terms are the linear solution and the second terms the Stokes second-order
correction, which improves the accuracy of the prescribed wave profile by accounting for
the bound harmonic associated with finite wave steepness :math:`ka`.

With :math:`\sigma_\theta = 0` (``wmaker_dsp = 0``), this is a plane wave travelling in
direction :math:`\theta_m`. With :math:`\sigma_\theta \neq 0`, the linear part is the
superposition of two wave trains of amplitude :math:`a/2` travelling in directions
:math:`\theta_m \pm \sigma_\theta`, giving short-crested waves whose nodes are fixed along
the boundary.

Bichromatic waves
-----------------

With ``WAVE_MAKER_BICHROMATIC``, two components of frequencies :math:`\omega_n = 2\pi f_n`
(``wmaker_wf1``, ``wmaker_wf2``, in Hz) and amplitudes :math:`a_n` (``wmaker_wa1``,
``wmaker_wa2``) are superposed, each with its own Stokes second-order harmonic:

.. math::

    \eta_{bc} = \sum_{n=1}^{2} \left[ a_n\cos(\omega_n t) + \frac{a_n^2 k_n\,(3 - \tanh^2(k_n h))}{4\,\tanh^3(k_n h)}\cos(2\omega_n t) \right]

The forcing is uniform along the boundary, and the second-order interactions between the
two components (sum and difference frequencies, including the bound infragravity wave)
are not included. This mode is used for laboratory cases such as GLOBEX B2/B3 in the
``SWASH`` test case.

.. note::

    Second-order Stokes corrections are only applied to monochromatic and bichromatic
    waves. In the spectral case (``WAVE_MAKER_SPECTRUM``), the boundary conditions rely
    on linear superposition.

Periodicity correction
----------------------

When using periodic lateral boundaries (``NS_PERIODIC``), wave components whose alongshore
wavelength :math:`\lambda_{y,i} = 2\pi / (k_i \sin\theta_i)` does not divide evenly into the
domain length :math:`L_y` create artificial discontinuities at the periodic boundaries.
The resulting energy deficit appears as a shadow zone of reduced wave height along the
lateral edges of the domain.
``WAVE_MAKER_DSPREAD_PER`` (automatically set when both ``WAVE_MAKER_DSPREAD`` and
``NS_PERIODIC`` are defined) corrects this by quantizing each component's alongshore
wavenumber to an integer multiple of the domain wavenumber :math:`k_{dom} = 2\pi / L_y`:

.. math::

    k_i \sin(\theta_i) = p \,\frac{2\pi}{L_y}, \quad p \in \mathbb{Z}

For each component with :math:`k_i > k_{dom}`, the angle :math:`\theta_i` is shifted in
steps of :math:`\pm 10^{-4}` rad as long as each step brings :math:`k_i \sin\theta_i / k_{dom}`
closer to an integer (at most :math:`10^4` steps, stopping early if the mismatch falls below
:math:`10^{-6}`). The condition above is therefore met to within the accuracy allowed by the
:math:`10^{-4}` rad step.

The corrected angles are kept only if the energy-weighted mean wave angle changes by less
than 0.5° or by less than 30% of its value, so that the spectral shape is not significantly
distorted. The mean wave angle before and after correction, and its
absolute (°) and relative (%) change, are printed at initialisation, whether or not the
correction is kept.

.. note::

    Components with :math:`k_i \le k_{dom}` (wavelength longer than :math:`L_y`) are left
    unchanged: for them, the only admissible solution is :math:`p = 0`, i.e. normal
    incidence.

Compensation flow
-----------------

The cross-shore velocity :math:`u_{bc}` is complemented by an anti-Stokes **compensation
flow**, which cancels the cross-shore Stokes transport of the incoming waves to conserve
the volume budget at the open boundary. For a spectrum:

.. math::

    u_{bc} \leftarrow u_{bc} - \frac{g}{2h}\sum_{i=1}^{N\times M} \frac{a_i^2\, k_i \cos\theta_i}{\omega_i}

and :math:`u_{bc} \leftarrow u_{bc} - g\,a^2 k\cos\theta_m / (2\,\omega\,h)` for monochromatic
and bichromatic waves (in the bichromatic case, :math:`a = \sqrt{(a_1^2+a_2^2)/2}` and
:math:`\omega`, :math:`k` are the means of the two components). The compensation is uniform
over the water column and always opposes the cross-shore propagation of the incoming
waves, at both western and eastern boundaries. It is not applied with ``WAVE_MAKER_DATA``.

At the offshore boundary:

.. math::

    \bar{u} = \frac{1}{2}\left[\bar{u}_{int} + \bar{u}_{bc} - \sqrt{\frac{g}{D}}\left(\eta_{int} - \eta_{bc}\right)\right]

where :math:`\bar{u}_{int}` and :math:`\eta_{int}` are interior values interpolated along the
outgoing characteristic and :math:`D = h + \eta` is the total depth. This allows infragravity waves
generated inside the domain to propagate outward as long waves, while ensuring
near-conservation of mass and energy through the open boundary.
