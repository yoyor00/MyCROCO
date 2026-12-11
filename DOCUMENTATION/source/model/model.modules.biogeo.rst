.. _CROCO_BIOGEO:

Biogeochemical models
=====================

CROCO includes 4 biogeochemical (BGC) models of increasing complexity, from relatively 
simple 5- or 7-component NPZD :cite:p:`gruber_eddy-resolving_2006,gruber_eddy-induced_2011` and 
N2P2Z2D2 BioEBUS model :cite:p:`gutknecht_coupled_2013` that proved well suited to upwelling regions 
to the PISCES model, which has three versions of increasing complexity :cite:year:`Aumont2015`.

BioEBUS is a nitrogen-based model (Fig. 1) derived from a N2P2Z2D2 evolution of ROMS NPZD 
model :cite:p:`gruber_eddy-resolving_2006,gruber_eddy-induced_2011` and accounting for the main 
planktonic communities in upwelling ecosystems associated with oxygen minimum zones (OMZs). It is 
validated in :cite:t:`gutknecht_coupled_2013` using available satellite and in situ data in the 
northern part of the Benguela upwelling system. In this model, phytoplankton and zooplankton are 
split into small (PS and ZS: flagellates and ciliates, respectively) and large (PL and ZL: diatoms 
and copepods, respectively) organisms. Detritus are also separated into small and large particulate 
compartments (DS and DL). A semi-labile dissolved organic nitrogen (DON) compartment was added because 
DON can be an important reservoir of OM and can potentially play an important role in supplying 
nitrogen or carbon from the coastal region to the open ocean :cite:p:`huret_coupling_2005`. The pool 
of dissolved inorganic nitrogen is split into nitrate (NO3-), nitrite (NO2-) and ammonium (NH4+) 
species to have a detailed description of the microbial loop: ammonification/nitrification processes 
under oxic conditions, and denitrification/anammox processes under suboxic conditions 
:cite:p:`yakushev_analysis_2007`. These processes are directly oxygen dependent, so an oxygen (O2) 
equation was also introduced in BioEBUS with the source term (photosynthesis), sink terms (zooplankton 
respiration, bacteria re-mineralisation) and sea–air O2 fluxes following 
:cite:t:`coba_de_la_pena_nitrogen_2010` and :cite:t:`yakushev_analysis_2007`. To complete this 
nitrogen-based model, nitrous oxide (N2O) was introduced using the parameterization of 
:cite:t:`suntharalingam_global_2000,suntharalingam_quantifying_2012`. It allows determining the N2O 
production under oxygenated conditions and at low-oxygen levels, mimicking the N2O production 
from nitrification and denitrification processes. The SMS terms of BioEBUS and parameter values are 
described in detail in :cite:t:`gutknecht_coupled_2013`.

**PISCES** (Pelagic Interactions Scheme for Carbon and Ecosystem Studies) is a marine biogeochemistry model that simulates the lower trophic levels of marine ecosystems (phytoplankton, microzooplankton and mesozooplankton) and the biogeochemical cycles of carbon, oxygen and major nutrients (P, N, Fe, Si). The model is used in regional and global ocean configurations at high and low spatial resolutions and for short (seasonal, interannual) and long term simulations (climate change, paleoceanography).

PISCES is implemented in two ocean modeling platforms, `NEMO <https://www.nemo-ocean.eu/>`__ and `CROCO <https://www.croco-ocean.org/>`__. It is the reference marine biogeochemistry model for the Earth system models of the `Institut Pierre-Simon Laplace <https://www.ipsl.fr/>`__, `Météo-France <https://meteofrance.com/carte-didentite-de-meteo-france>`__ and `EC-Earth <https://ec-earth.org/>`__, as well as for the operational oceanography services of `Mercator Ocean International <https://www.mercator-ocean.eu/>`__.

The `PISCES technical documentation website <https://pisco.pages.in2p3.fr/pisces-technical-documentation/>`__ presents the technical details of the PISCES model, primarily based on the version described in Aumont et al. (:cite:year:`Aumont2015`), and it incorporates several recent developments, including some that have not yet been published. Many of the scientific choices underlying PISCES are detailed in Aumont et al. (:cite:year:`Aumont2003`, :cite:year:`Aumont2006`, :cite:year:`Aumont2015`, :cite:year:`Aumont2017`) and Kwiatkowski et al., (:cite:year:`Kwiatkowski2018b`).

**Related CPP options:**

============= ==========================================================================
PISCES        Activate one of the 3 versions with dedicated keys
BIO_NChlPZD   Activate 5-component NPZD type model
BIO_N2PZD2    Activate 7-component NPZD type model
BIO_BioEBUS   Activate 12-component NPZD type model
============= ==========================================================================

*Preselected options:*
::

# ifdef BIOLOGY 
# define PISCES
# undef BIO_NChlPZD
# undef BIO_N2ChlPZD2 
# undef BIO_BioEBUS 
# endif

