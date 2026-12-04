/*
 * (C) Copyright 2021 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#ifndef UFO_OPERATORS_CRTM_CRTMPARAMETERS_OBSAODCRTMPARAMETERS_H_
#define UFO_OPERATORS_CRTM_CRTMPARAMETERS_OBSAODCRTMPARAMETERS_H_

#include <string>

#include "ufo/operators/crtm/crtmParameters/ObsRadianceCRTMParameters.h"

namespace ufo
{

  /// \brief Parameters controlling the CRTM AOD Forward Operator
  class ObsAodCRTMParameters : public ObsRadianceCRTMParameters
  {
    OOPS_CONCRETE_PARAMETERS(ObsAodCRTMParameters, ObsRadianceCRTMParameters)
   public:
    /// Column aerosol quantity simulated at each channel:
    ///   aod  : sum_k tau_k                                  (default, unchanged behaviour)
    ///   aaod : sum_k (tau_k - tau_s,k)                      absorption AOD
    ///   ssa  : sum_k tau_s,k / sum_k tau_k                  column single-scattering albedo
    ///   alh  : aerosol layer height (km above surface) from the tau_k-weighted profile;
    ///          see "alh definition".
    /// Forward operator only. ObsAodCRTMTLAD aborts unless this is "aod".
    oops::Parameter<std::string> aerosolQuantity{"aerosol quantity",
          "aod, aaod, ssa or alh (forward only)", "aod", this};
    /// ALH definition:
    ///   centroid  : zbar = sum_k z_k tau_k / sum_k tau_k
    ///   fastmapol : z_c of a surface-truncated Gaussian n(z) ~ exp(-(z-z_c)^2/(2 sigma^2))
    ///               whose first moment equals zbar (FastMAPOL profile model)
    oops::Parameter<std::string> alhDefinition{"alh definition",
          "centroid or fastmapol", "fastmapol", this};
    /// Width (km) of the FastMAPOL Gaussian profile
    oops::Parameter<double> alhSigma{"alh gaussian sigma km", 2.0, this};
    /// Bounds (km) applied to z_c (FastMAPOL retrieval bounds)
    oops::Parameter<double> alhMin{"alh minimum km", 0.1, this};
    oops::Parameter<double> alhMax{"alh maximum km", 12.0, this};
    /// Aerosol layer mass from the model's rho_d*dz (GeoVaLs dry_air_density and
    /// geopotential_height_levels = MPAS zgrid) instead of dp/[g(1+qv)], and ALH layer
    /// heights from zgrid instead of the hydrostatic integration. Applies to AodCRTM and
    /// its TL/AD. Default false = previous behaviour, bit for bit.
    oops::Parameter<bool> useModelDensityHeight{"use model density and height", false, this};
    /// Column AOD below which SSA and ALH are set missing
    oops::Parameter<double> minColumnAod{"minimum column aod", 1.0e-3, this};
  };  // end class ObsAodCRTMParameters

}  // namespace ufo

#endif  // UFO_OPERATORS_CRTM_CRTMPARAMETERS_OBSAODCRTMPARAMETERS_H_
