# For a complete user guide to this file, see GMAO MAPL wiki:
# https://github.com/GEOS-ESM/MAPL/wiki/ExtData-Next-Generation---User-Guide

######################################################################
######################################################################
#
# Collections:
#
# The 'Collections' section of this file is a list of key names. Each
# name corresponds to an input file or set of input files with the same path
# and filename format, i.e. representable by a template containing date tokens.
#
# Collections are used in the 'Exports' section of this file. Each entry in
# the 'Exports' section describes an array in the MAPL ExtData component in
# GCHP that can be used elsewhere in the model, i.e. exported from MAPL.
# Each export description includes a collection to indicate the offline
# source of the data to be read.
#
# In the 'Collections' section, collections not used do not need to be
# commented out. Excluding file read is done by commenting out entries
# in the `Exports` section instead.
#
# Collections:
#   dataset1:
#     template: character string
#     ref_time: optional, character string, default: simulation start time
#     freq: optional, character string
#     valid_range: optional, character string
#
######################################################################
######################################################################

Collections:

  #===================================================================
  # Meteorology collections
  #===================================================================
  MERRA2.A1.05x0625.nc4:
    template: ./MetDir/%y4/%m2/MERRA2.%y4%m2%d2.A1.05x0625.nc4
  MERRA2.A3cld.05x0625.nc4:
    template: ./MetDir/%y4/%m2/MERRA2.%y4%m2%d2.A3cld.05x0625.nc4
  MERRA2.A3dyn.05x0625.nc4:
    template: ./MetDir/%y4/%m2/MERRA2.%y4%m2%d2.A3dyn.05x0625.nc4
  MERRA2.A3mstC.05x0625.nc4:
    template: ./MetDir/%y4/%m2/MERRA2.%y4%m2%d2.A3mstC.05x0625.nc4
  MERRA2.A3mstE.05x0625.nc4:
    template: ./MetDir/%y4/%m2/MERRA2.%y4%m2%d2.A3mstE.05x0625.nc4
  MERRA2.I3.05x0625.nc4:
    template: ./MetDir/%y4/%m2/MERRA2.%y4%m2%d2.I3.05x0625.nc4
  MERRA2.CN.05x0625.nc4:
    template: ./MetDir/2015/01/MERRA2.20150101.CN.05x0625.nc4

  #==============================================================================
  # Land Map & LAI collections
  #==============================================================================
  Olson_2001_Land_Map.025x025.generic.nc:
    template: ./ChemDir/Olson_Land_Map_201203/Olson_2001_Land_Map.025x025.generic.nc
  Condensed_Yuan_proc_MODIS_XLAI.025x025.%y4.nc:
    template: ./HcoDir/Yuan_XLAI/v2021-06/Condensed_Yuan_proc_MODIS_XLAI.025x025.%y4.nc

  #==============================================================================
  # Masks & timezones collections
  #==============================================================================
  Mexico_Mask.01x01.nc:
    template: ./HcoDir/MASKS/v2024-04/Mexico_Mask.01x01.nc
  Mexico_Mask_Mirror.01x01.nc:
    template: ./HcoDir/MASKS/v2024-04/Mexico_Mask_Mirror.01x01.nc
  Canada_Mask.01x01.nc:
    template: ./HcoDir/MASKS/v2024-04/Canada_Mask.01x01.nc
  Canada_Mask_Mirror.01x01.nc:
    template: ./HcoDir/MASKS/v2024-04/Canada_Mask_Mirror.01x01.nc
  CONUS_Mask.01x01.nc:
    template: ./HcoDir/MASKS/v2024-04/CONUS_Mask.01x01.nc
  CONUS_Mask_Mirror.01x01.nc:
    template: ./HcoDir/MASKS/v2024-04/CONUS_Mask_Mirror.01x01.nc
  China_mask.generic.1x1.nc:
    template: ./HcoDir/MASKS/v2018-09/China_mask.generic.1x1.nc
  reservoir_mask.01x01.nc:
    template: ./HcoDir/CH4/v2024-01/ResME/reservoir_mask.01x01.nc
  timezones_vohra_2017_0.1x0.1.nc:
    valid_range: "2017-01-01/2017-12-01T00:00"
    template: ./HcoDir/TIMEZONES/v2024-02/timezones_vohra_2017_0.1x0.1.nc

  #==============================================================================
  # Chemistry (non-emissions) collections
  #==============================================================================

  # OH from the latest 10-year benchmark
  GLOBAL_OH.nc:
    template: ./HcoDir/GCClassic_Output/14.0.0/%y4/GEOSChem.SpeciesConc.%y4%m201_0000z.nc4
    valid_range: '2010-01-01/2019-12-31T00:00'

  # OH from GEOS-Chem v5-06-08 (used for CH4/IMI)
  OH_3Dglobal.geos5.72L.4x5.nc:
    template: ./HcoDir/OH/v2022-11/v5-07-08/OH_3Dglobal.geos5.72L.4x5.nc
    valid_range: '1985-01-01/1985-12-31T00:00'

  # Global Cl concentrations
  GEOSChem.SpeciesConc.%y4%m201_0000z.nc4:
    template: ./HcoDir/CH4/v2024-01/GCC_14_Output/%y4/GEOSChem.SpeciesConc.%y4%m201_0000z.nc4
    valid_range: '2010-01-01/2019-12-31T00:00'

  # Stratospheric L(CO) from GMI
  GCC14_72LM.ch4loss.4x5.nc4:
    template: ./HcoDir/CH4/v2024-01/GC_CH4_LOSS/GCC14_72LM.ch4loss.4x5.nc4
    valid_range: '1985-01-01/1985-12-31T00:00'

  # P(CO) from CH4 and NMVOC from the last 10-yr benchmark
  GEOSChem.ProdLoss.%y4%m201_0000z.nc4:
    template: ./HcoDir/CH4/v2024-01/GCC_14_Output/%y4/GEOSChem.ProdLoss.%y4%m201_0000z.nc4
    valid_range: '2010-01-01/2019-12-31T00:00'

  # GMI Chemistry: prod/loss rates (GMI_PROD_LOSS)
  gmi.clim.CO.geos5.2x25.nc:
    template: ./HcoDir/GMI/v2022-11/gmi.clim.CO.geos5.2x25.nc
    valid_range: '2005-01-01/2005-12-31T00:00'

  #==============================================================================
  # Scale factors collections
  #==============================================================================

  # GHGI seasonal scale factors
  GHGI_monthly_scale_factors:
    template: ./HcoDir/CH4/v2023-07/Gridded_GHGI_v2/Gridded_GHGI_Methane_v2_Monthly_Scale_Factors_%y4.nc
    valid_range: "2012-01-01/2018-12-01T00:00"

  # Scarpelli Mexico manure and rice scale factors
  EMICH4_Manure_ScalingFactors.WithClimatology.nc:
    valid_range: "2008-01-01/2016-12-31T00:00"
    template: ./HcoDir/CH4/v2017-10/Seasonal_SF/EMICH4_Manure_ScalingFactors.WithClimatology.nc
  EMICH4_Rice_ScalingFactors.SetMissing.nc:
    template: ./HcoDir/CH4/v2017-10/Seasonal_SF/EMICH4_Rice_ScalingFactors.SetMissing.nc
    valid_range: "2012-01-01/2012-12-31T00:00"

  # Seasonal scale factors for Edgarv7
  EDGARv6_CH4_MonthlyScaleFactors_ENF.0.1x0.1.nc:
    template: ./HcoDir/CH4/v2023-04/EDGARv6_SF/EDGARv6_CH4_MonthlyScaleFactors_ENF.0.1x0.1.nc
    valid_range: "2018-01-01/2018-12-31T00:00"
  EDGARv6_CH4_MonthlyScaleFactors_MNM.0.1x0.1.nc:
    template: ./HcoDir/CH4/v2023-04/EDGARv6_SF/EDGARv6_CH4_MonthlyScaleFactors_MNM.0.1x0.1.nc
    valid_range: "2018-01-01/2018-12-31T00:00"

  # CEDS vertical partitioning
  gc_layers.nc:
    template: ./HcoDir/VerticalScaleFactors/v2021-05/gc_layers.nc
    valid_range: '2017-01-01/2017-12-31T00:00'

  # National fossil fuel CO2 scale factors (Nassar et al, 2013)
  TIMES_diurnal_scale_factors.nc:
    template: ./HcoDir/CO2/v2015-04/FOSSIL/TIMES_diurnal_scale_factors.nc
    valid_range: '2006-01-01/2006-12-31T00:00'
  TIMES_weekly_scale_factors.nc:
    template: ./HcoDir/CO2/v2015-04/FOSSIL/TIMES_weekly_scale_factors.nc
    valid_range: '2006-01-01/2006-12-31T00:00'

  # Domestic aviation surface correction factor
  Aviation_SurfCorr_SclFac.1x1.nc:
    template: ./HcoDir/CO2/v2022-11/FOSSIL/Aviation_SurfCorr_SclFac.1x1.nc
    valid_range: '2004-01-01/2004-12-31T00:00'

  # OH scale factors
  OH_pert_factor:
    template: ./gridded_perturbation_oh_scale.nc

  # Posterior run scale factors
  EMIS_SF: 
    template: gridded_posterior.nc
    valid_range: '2000-01-01/2000-12-31T00:00'

  # Analytical inversions scale factors
  # Add perturbations to individual state vector element (N) following this format
  SCALE_PERT:
    template: ./gridded_pert_scale_1.nc
    valid_range: '2000-01-01/2000-12-31T00:00'

  SCALE_ELEM_000N.nc:
    template: ./StateVector.nc
    valid_range: '2000-01-01/2000-12-31T00:00'

  #==============================================================================
  # Aircraft emissions collections
  #==============================================================================
  # Monthly mean
  AEIC_monmean_2019%m2.0.5x0.625.36L.nc:
    template: ./HcoDir/AEIC2019/v2022-03/2019_monmean/AEIC_monmean_2019%m2.0.5x0.625.36L.nc
    valid_range: "2019-01-01/2019-12-01T00:00"

  # Daily
  AEIC_2019%m2%d2.0.5x0.625.36L.nc:
    template: ./HcoDir/AEIC2019/v2022-03/2019/%m2/AEIC_2019%m2%d2.0.5x0.625.36L.nc
    valid_range: "2019-01-01/2019-12-01T00:00"

  #==============================================================================
  # GFAS biomass burning 
  #==============================================================================
  GFAS:
    template: ./HcoDir/GFAS/v2026-06/%y4/%m2/GFAS-smoke-%y4%m2%d2.nc
    valid_range: '2009-01-01/2025-12-31T00:00'

  #==============================================================================
  # CH4 emissions collections
  #==============================================================================

  # Total prior emissions for IMI
  CH4_Emis_Prior:
    template: ../../prior_run/OutputDir/GEOSChem.Emissions.%y4%m2%d2_0000z.nc4

  # Gridded GHGI v2 Express Extension (Maasakkers et al., ES&T, 2023)
  Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc:
    template: ./HcoDir/CH4/v2023-07/Gridded_GHGI_v2/Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    valid_range: '2012-01-01/2020-12-31T00:00'

  # Scarpelli Mexico
  MEX_Tia2020_coal_2015.nc:
    template: ./HcoDir/CH4/v2022-11/Scarpelli_Mexico/MEX_Tia2020_coal_2015.nc
    valid_range: "2015-01-01/2015-12-31T00:00"
  MEX_Tia2020_gas_2015.nc:
    template: ./HcoDir/CH4/v2022-11/Scarpelli_Mexico/MEX_Tia2020_gas_2015.nc
    valid_range: "2015-01-01/2015-12-31T00:00"
  MEX_Tia2020_landfill_2015.nc:
    valid_range: "2015-01-01/2015-12-31T00:00"
    template: ./HcoDir/CH4/v2022-11/Scarpelli_Mexico/MEX_Tia2020_landfill_2015.nc
  MEX_Tia2020_livestock_A_2015.nc:
    valid_range: "2015-01-01/2015-12-31T00:00"
    template: ./HcoDir/CH4/v2022-11/Scarpelli_Mexico/MEX_Tia2020_livestock_A_2015.nc
  MEX_Tia2020_livestock_B_2015.nc:
    valid_range: "2015-01-01/2015-12-31T00:00"
    template: ./HcoDir/CH4/v2022-11/Scarpelli_Mexico/MEX_Tia2020_livestock_B_2015.nc
  MEX_Tia2020_oil_2015.nc:
    valid_range: "2015-01-01/2015-12-31T00:00"
    template: ./HcoDir/CH4/v2022-11/Scarpelli_Mexico/MEX_Tia2020_oil_2015.nc
  MEX_Tia2020_other_anthro_2015.nc:
    valid_range: "2015-01-01/2015-12-31T00:00"
    template: ./HcoDir/CH4/v2022-11/Scarpelli_Mexico/MEX_Tia2020_other_anthro_2015.nc
  MEX_Tia2020_rice_2015.nc:
    valid_range: "2015-01-01/2015-12-31T00:00"
    template: ./HcoDir/CH4/v2022-11/Scarpelli_Mexico/MEX_Tia2020_rice_2015.nc
  MEX_Tia2020_waste_2015.nc:
    valid_range: "2015-01-01/2015-12-31T00:00"
    template: ./HcoDir/CH4/v2022-11/Scarpelli_Mexico/MEX_Tia2020_waste_2015.nc

  # Scarpelli Canada
  can_emis_coal_2018.nc:
    valid_range: "2018-01-01/2018-12-31T00:00"
    template: ./HcoDir/CH4/v2022-01/Scarpelli_Canada/can_emis_coal_2018.nc
  can_emis_livestock_2018.nc:
    valid_range: "2018-01-01/2018-12-31T00:00"
    template: ./HcoDir/CH4/v2022-01/Scarpelli_Canada/can_emis_livestock_2018.nc
  can_emis_oil_gas_combustion_2018.nc:
    valid_range: "2018-01-01/2018-12-31T00:00"
    template: ./HcoDir/CH4/v2022-01/Scarpelli_Canada/can_emis_oil_gas_combustion_2018.nc
  can_emis_oil_gas_leakage_2018.nc:
    valid_range: "2018-01-01/2018-12-31T00:00"
    template: ./HcoDir/CH4/v2022-01/Scarpelli_Canada/can_emis_oil_gas_leakage_2018.nc
  can_emis_oil_gas_vent_flare_2018.nc:
    valid_range: "2018-01-01/2018-12-31T00:00"
    template: ./HcoDir/CH4/v2022-01/Scarpelli_Canada/can_emis_oil_gas_vent_flare_2018.nc
  can_emis_other_minor_sources_2018.nc:
    valid_range: "2018-01-01/2018-12-31T00:00"
    template: ./HcoDir/CH4/v2022-01/Scarpelli_Canada/can_emis_other_minor_sources_2018.nc
  can_emis_solid_waste_2018.nc:
    valid_range: "2018-01-01/2018-12-31T00:00"
    template: ./HcoDir/CH4/v2022-01/Scarpelli_Canada/can_emis_solid_waste_2018.nc
  can_emis_wastewater_2018.nc:
    valid_range: "2018-01-01/2018-12-31T00:00"
    template: ./HcoDir/CH4/v2022-01/Scarpelli_Canada/can_emis_wastewater_2018.nc

  # GFEI
  Global_Fuel_Exploitation_Inventory_v3_2020_Coal.nc:
    template: ./HcoDir/CH4/v2025-08/GFEIv3/Global_Fuel_Exploitation_Inventory_v3_2020_Coal.nc
  Global_Fuel_Exploitation_Inventory_v3_2020_Gas_All.nc:
    template: ./HcoDir/CH4/v2025-08/GFEIv3/Global_Fuel_Exploitation_Inventory_v3_2020_Gas_All.nc
  Global_Fuel_Exploitation_Inventory_v3_2020_Oil_All.nc:
    template: ./HcoDir/CH4/v2025-08/GFEIv3/Global_Fuel_Exploitation_Inventory_v3_2020_Oil_All.nc

#  # GRPI
  GRPI_01x01.nc:
    template: ./HcoDir/CH4/v2025-01/GRPI/GRPI_01x01.nc
    valid_range: '2022-01-01/2022-12-31T00:00'
#

  # EDGAR v8.0
  v8.0_FT2022_GHG_CH4_%y4_AGS_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_AGS_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_AWB_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_AWB_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_CHE_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_CHE_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_ENE_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_ENE_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_IND_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_IND_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_IRO_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_IRO_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_PRO_COAL_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_PRO_COAL_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_PRO_GAS_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_PRO_GAS_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_PRO_OIL_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_PRO_OIL_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_RCO_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_RCO_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_REF_TRF_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_REF_TRF_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_SWD_INC_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_SWD_INC_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_SWD_LDF_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_SWD_LDF_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_TNR_Aviation_CDS_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_TNR_Aviation_CDS_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_TNR_Aviation_CRS_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_TNR_Aviation_CRS_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_TNR_Aviation_LTO_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_TNR_Aviation_LTO_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_TNR_Other_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_TNR_Other_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_TNR_Ship_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_TNR_Ship_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_TRO_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_TRO_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_WWT_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_WWT_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_ENF_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_ENF_flx.nc
  v8.0_FT2022_GHG_CH4_%y4_MNM_flx.nc:
    template: ./HcoDir/CH4/v2024-02/EDGARv8/%y4/v8.0_FT2022_GHG_CH4_%y4_MNM_flx.nc

  # EDGAR v7 livestock
  v7.0_FT2021_CH4_%y4_ENF.0.1x0.1.nc:
    template: ./HcoDir/CH4/v2023-04/EDGARv7/%y4/v7.0_FT2021_CH4_%y4_ENF.0.1x0.1.nc

  v7.0_FT2021_CH4_%y4_MNM.0.1x0.1.nc:
    template: ./HcoDir/CH4/v2023-04/EDGARv7/%y4/v7.0_FT2021_CH4_%y4_MNM.0.1x0.1.nc
#
#
#  # CH4: CEDS (historical) or Shared Socioeconomic Pathways (Future)
#  # NOTE: This is only for GCAP2 meteorology
#  GCAP2SCENARIO:
#    template: ./HcoDir/CMIP6/v2021-01/$GCAP2SCENARIO/$

# tested below: ok
  # JPL WetCHARTs v1.0 (Bloom et al., https://doi.org/10.3334/ORNLDAAC/1502)
  JPL_WetCharts_2010-2019.Ensemble_Mean.0.5x0.5.nc:
    template: ./HcoDir/CH4/v2024-01/JPL_WetCharts/HEensemble/JPL_WetCharts_2010-2019.Ensemble_Mean.0.5x0.5.nc

  # LPJ MERRA2 (East et al., https://doi.org/10.1029/2024GL108494)
  LPJ_MERRA2_%y4_0.5x0.5.nc:
    template: ./HcoDir/CH4/v2025-09/LPJ_MERRA2/LPJ_MERRA2_%y4_0.5x0.5.nc 

  # Geological seeps
  Etiope_CH4GeologicalEmis_ScaledToHmiel.1x1.nc:
    template: ./HcoDir/CH4/v2020-04/Seeps/Etiope_CH4GeologicalEmis_ScaledToHmiel.1x1.nc

  # Emissions from reservoirs (Delwich et al 2022)
  ResME_Dam_Emissions.0.1x0.1.nc:
    template: ./HcoDir/CH4/v2024-01/ResME/ResME_Dam_Emissions.0.1x0.1.nc
  ResME_Surface_Emissions.0.1x0.1.nc:
    template: ./HcoDir/CH4/v2024-01/ResME/ResME_Surface_Emissions.0.1x0.1.nc

  # Emissions from termites (Fung et al 1991) 
  termites.geos.4x5.nc:
    template: ./HcoDir/CH4/v2022-11/4x5/termites.geos.4x5.nc

  # Soil absorption from MeMo model (Murguia-Flores et al. 2018, GMD) 
  MeMo_CH4uptake_Climatology.nc:
    template: ./HcoDir/CH4/v2019-10/MeMo_SoilAbs/MeMo_CH4uptake_Climatology.nc

  # Annual emissons
  MeMo_CH4uptake_1990-2009.nc:
    template: ./HcoDir/CH4/v2019-10/MeMo_SoilAbs/MeMo_CH4uptake_1990-2009.nc

  #==============================================================================
  # CO emission collections
  #==============================================================================
  # CEDS 0.1 x 0.1
  CEDS_CO_0.1x0.1_%y4.nc:
    template: ./HcoDir/CEDS/v2024-06/%y4/CEDS_CO_0.1x0.1_%y4.nc

  #==============================================================================
  # CO2 emission collections
  #==============================================================================

  # Fossil CO2
  ODIAC_CO2.monthly.generic.1x1.nc:
    template: ./HcoDir/CO2/v2022-11/FOSSIL/ODIAC_CO2.monthly.generic.1x1.nc

  # Ocean Exchange CO2
  Scaled_Ocean_CO2_monthly.nc:
    template: ./HcoDir/CO2/v2022-11/OCEAN/Scaled_Ocean_CO2_monthly.nc
    valid_range: "2000-01-01/2013-12-31T00:00"

  # Balanced Biosphere Exchange
  SiB3_3hr_NEP.nc:
    template: ./HcoDir/CO2/v2022-11/BIO/SiB3_3hr_NEP.nc
    valid_range: "2006-01-01/2010-12-31T00:00"

  # Net Terrestrial Exchange
  Net_terrestrial_exch_5.29Pg.generic.1x1.nc:
    template: ./HcoDir/CO2/v2022-11/BIO/Net_terrestrial_exch_5.29Pg.generic.1x1.nc 

  # Ship Emissions CO2
  CEDS_CO2_0.1x0.1_%y4.nc:
    template: ./HcoDir/CEDS/v2024-06/%y4/CEDS_CO2_0.1x0.1_%y4.nc

  # Surface correction for CO oxidation
  CH4_source.geos.2x25.nc:
    template: ./HcoDir/CO2/v2022-11/CHEM/CH4_source.geos.2x25.nc
  Isoprene-2004.geos.2x25.nc:
    template: ./HcoDir/CO2/v2022-11/CHEM/Isoprene-2004.geos.2x25.nc
  Monoterpene-2004.geos.2x25.nc:
    template: ./HcoDir/CO2/v2022-11/CHEM/Monoterpene-2004.geos.2x25.nc
    valid_range: "2004-01-01/2004-12-31T00:00"

  # CO2 production from CO
  CO2_prod_rates.GEOS5.2x25.72L.nc:
    template: ./HcoDir/CO2/v2024-01/CHEM/CO2_prod_rates.GEOS5.2x25.72L.nc
    valid_range: "2004-01-01/2009-12-01T00:00"

  #==============================================================================
  # OCS emission collections
  #==============================================================================
  ocs_anthro:
    template: ./HcoDir/OCS_FLUX/v2022-11/anthro_v3/v3_anthro/%y4/%m2.nc
    valid_range: "2012-01-01/2016-12-01T00:00"

  ocs_biomass:
    template: ./HcoDir/OCS_FLUX/v2022-11/Biomassburn/CMSV2-CO2-GFED3-ZC/%y4/%m2.nc
    valid_range: "2012-01-01/2016-12-01T00:00"

  ocs_missing_ocean:
    template: ./HcoDir/OCS_FLUX/v2022-11/MissingOcean/LUKAI/%y4/%m2.nc
    valid_range: "2012-01-01/2016-12-01T00:00"

  ocs_ocean:
    template: ./HcoDir/OCS_FLUX/v2022-11/OceanCOS/Kettle/%y4/%m2.nc
    valid_range: "2012-01-01/2016-12-01T00:00"

  #==============================================================================
  # GFED extension data
  #==============================================================================
  GFED4_gen.025x025.%y4%m2.nc:
    template: ./HcoDir/GFED4/v2023-03/%y4/GFED4_gen.025x025.%y4%m2.nc

  # GFED_daily scale factors
  GFED4_dailyfrac_gen.025x025.%y4%m2.nc:
    template: ./HcoDir/GFED4/v2023-03/%y4/GFED4_dailyfrac_gen.025x025.%y4%m2.nc

  # GFED_3hourly
  GFED4_3hrfrac_gen.025x025.%y4%m2.nc:
    template: ./HcoDir/GFED4/v2023-03/%y4/GFED4_3hrfrac_gen.025x025.%y4%m2.nc

######################################################################
######################################################################
#
# Samplings
#
# The 'Samplings' section of this file is a list of named rules for
# data read and interpolation.
#
# Samplings are used in the 'Exports' section of this file. Each entry in
# the 'Exports' section specifies sampling name to describe when to read
# data in the collection, whether it should be interpolated, and how to
# handle data not found.
#
# Samplings:
#   sample_label:
#     extrapolation: optional, character string, default: 'none'
#     source_time: optional, character string
#     time_interpolation: optional, logical
#     update_reference_time: optional, character string, default: simulation start
#     update_frequency: optional, character string, default: every timestep
#     update_offset: optional, character string
#     exact: optional, logical
#
######################################################################
######################################################################

Samplings:

  #===================================================================
  # Sampling rule for constant data
  #===================================================================

  constant:
    extrapolation: persist_closest

  #===================================================================
  # Sampling rules without extrapolation (*_noextrap)
  #
  # The model will crash if the data for the simulation year is not
  # found. To use the nearest year available use one of the sampling
  # rules with extrapolation instead (*_extrap).
  #===================================================================

  offset_1hr30min_nointerp_noextrap:
    update_offset: PT1H30M
    time_interpolation: False

  offset_30min_nointerp_noextrap:
    update_offset: PT30M
    time_interpolation: False

  offset_10min_interp_noextrap:
    update_offset: PT10M
    time_interpolation: True

  hourly_nointerp_noextrap:  
    update_frequency: PT1H
    update_reference_time: 0
    time_interpolation: False

  three_hourly_interp_noextrap:
    update_frequency: PT3H
    update_reference_time: 0

  daily_nointerp_noextrap:
    update_frequency: PT24H
    update_reference_time: 0
    time_interpolation: False

  daily_interp_noextrap:
    update_frequency: PT24H
    update_reference_time: 0
    time_interpolation: True

  monthly_nointerp_noextrap:
    update_frequency: P1M
    update_reference_time: 0
    time_interpolation: False

  monthly_1hr_offset_nointerp_noextrap:
    update_frequency: P1M
    update_offset: PT01H
    update_reference_time: 0
    time_interpolation: False

  monthly_interp_noextrap:
    update_frequency: P1M
    update_reference_time: 0
    time_interpolation: False

  annual_nointerp_noextrap:
    update_frequency: P1Y
    update_reference_time: 0
    time_interpolation: False

  #===================================================================
  # Sampling rules with extrapolation (*_extrap)
  #
  # The model will not crash if data for the current year is not found.
  # The nearest FULL YEAR of data will be reused cyclically (extrapolated).
  # The export collection must have a 'valid_range' specified in the
  # Collections section of this file. All data in that range must be
  # available on the file system or the model will crash in initialization.
  #===================================================================

  daily_nointerp_extrap:
    update_frequency: PT24H
    update_reference_time: 0
    time_interpolation: False
    extrapolation: clim

  hourly_nointerp_extrap:
    update_frequency: PT1H
    update_reference_time: 0
    time_interpolation: False
    extrapolation: clim

  monthly_offset_1hr_nointerp_extrap:
    update_frequency: P1M
    update_offset: PT01H
    update_reference_time: 0
    time_interpolation: False
    extrapolation: clim

  monthly_nointerp_extrap:
    update_frequency: P1M
    update_reference_time: 0
    time_interpolation: False
    extrapolation: clim

  monthly_1hr_offset_nointerp_extrap:
    update_frequency: P1M
    update_offset: PT01H
    update_reference_time: 0
    time_interpolation: False
    extrapolation: clim

  annual_nointerp_extrap:
    update_frequency: P1Y
    update_reference_time: 0
    time_interpolation: False
    extrapolation: clim

######################################################################
######################################################################
#
# Exports
#
# The 'Exports' section of this file is a list of MAPL objects that
# are created by reading offline files, regridding them, and sending
# them to gridded components in the model. For example, offline meteorology
# file variables are read by MAPL, regridding to cubed-sphere, and
# exported to GEOS-Chem as arrays. The information needed to transform
# an offline file variable to an export array is listed in this section.
# Each Export entry has a collection name from the 'Collections' section,
# the name of the variable in the file, and a sample name that maps to
# the read rules in the 'Samplings' section.
#
# Exports:
#   variable_name_in_field:
#     collection: character string
#     variable: character string
#     linear_transformation: optional, list of 2 real number
#     regrid: optional, character string
#     sample: either sample label or map with sampling options, optional
#     fail_on_missing_file: optional, logical
#
######################################################################
######################################################################

Exports:

  #==============================================================================
  # Meteorology
  #==============================================================================

  #-------------------------------------------------------------------
  # Fields from MERRA2.A3dyn.05x0625.nc4:
  #-------------------------------------------------------------------
  DTRAIN:
    collection: MERRA2.A3dyn.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: DTRAIN
  OMEGA:
    collection: MERRA2.A3dyn.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: OMEGA
  RH:
    collection: MERRA2.A3dyn.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: RH
  UA;VA:
    collection: MERRA2.A3dyn.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: U;V

  #-------------------------------------------------------------------
  # Fields from MERRA2.I3.05x0625.nc4:
  #-------------------------------------------------------------------
  PS1:
    collection: MERRA2.I3.05x0625.nc4
    linear_transformation:
      - 0.0
      - 0.01
    regrid: CONSERVE
    variable: PS
  PS2:
    collection: MERRA2.I3.05x0625.nc4
    linear_transformation:
      - 0.0
      - 0.01
    regrid: CONSERVE
    sample: offset_10min_interp_noextrap
    variable: PS
  SPHU1:
    collection: MERRA2.I3.05x0625.nc4
    regrid: CONSERVE
    variable: QV
  SPHU2:
    collection: MERRA2.I3.05x0625.nc4
    regrid: CONSERVE
    sample: offset_10min_interp_noextrap
    variable: QV
  TMPU1:
    collection: MERRA2.I3.05x0625.nc4
    regrid: CONSERVE
    variable: T
  TMPU2:
    collection: MERRA2.I3.05x0625.nc4
    regrid: CONSERVE
    sample: offset_10min_interp_noextrap
    variable: T
  
  #-------------------------------------------------------------------
  # Fields from MERRA2.A1.05x0625.nc4:
  #-------------------------------------------------------------------
  ALBD:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: ALBEDO
  CLDFRC:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: CLDTOT
  EFLUX:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: EFLUX
  EVAP:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: EVAP
  FRSEAICE:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: FRSEAICE
  FRSNO:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: FRSNO
  GRN:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: GRN
  GWETROOT:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: GWETROOT
  GWETTOP:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: GWETTOP
  HFLUX:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: HFLUX
  LAI:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: LAI
  PARDF:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: PARDF
  PARDR:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: PARDR
  PBLH:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: PBLH
  PRECANV:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: PRECANV
  PRECCON:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: PRECCON
  PRECLSC:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: PRECLSC
  PRECSNO:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: PRECSNO
  PRECTOT:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: PRECTOT
  QV2M:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: QV2M
  RADSWG:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: SWGDN
  SEAICE00:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: SEAICE00
  SEAICE10:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: SEAICE10
  SEAICE20:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: SEAICE20
  SEAICE30:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: SEAICE30
  SEAICE40:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: SEAICE40
  SEAICE50:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: SEAICE50
  SEAICE60:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: SEAICE60
  SEAICE70:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: SEAICE70
  SEAICE80:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: SEAICE80
  SEAICE90:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: SEAICE90
  SLP:
    collection: MERRA2.A1.05x0625.nc4
    linear_transformation:
      - 0.0
      - 0.01
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: SLP
  SNODP:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: SNODP
  SNOMAS:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: SNOMAS
  TO3:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: TO3
  TROPP:
    collection: MERRA2.A1.05x0625.nc4
    linear_transformation:
      - 0.0
      - 0.01
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: TROPPT
  TS:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: T2M
  TSKIN:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: TS
  U10M:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: U10M
  USTAR:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: USTAR
  V10M:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: V10M
  Z0:
    collection: MERRA2.A1.05x0625.nc4
    regrid: CONSERVE
    sample: offset_30min_nointerp_noextrap
    variable: Z0M

  #-------------------------------------------------------------------
  # Fields from MERRA2.A3cld.05x0625.nc4:
  #-------------------------------------------------------------------
  CLDF:
    collection: MERRA2.A3cld.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: CLOUD
  OPTDEP:
    collection: MERRA2.A3cld.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: OPTDEPTH
  QI:
    collection: MERRA2.A3cld.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: QI
  QL:
    collection: MERRA2.A3cld.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: QL
  TAUCLI:
    collection: MERRA2.A3cld.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: TAUCLI
  TAUCLW:
    collection: MERRA2.A3cld.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: TAUCLW

  #-------------------------------------------------------------------
  # Fields from MERRA2.A3mstC.05x0625.nc4:
  #-------------------------------------------------------------------
  DQRCU:
    collection: MERRA2.A3mstC.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: DQRCU
  DQRLSAN:
    collection: MERRA2.A3mstC.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: DQRLSAN
  REEVAPCN:
    collection: MERRA2.A3mstC.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: REEVAPCN
  REEVAPLS:
    collection: MERRA2.A3mstC.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: REEVAPLS
  
  #-------------------------------------------------------------------
  # Fields from MERRA2.A3mstE.05x0625.nc4:
  #-------------------------------------------------------------------
  CMFMC:
    collection: MERRA2.A3mstE.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: CMFMC
  PFICU:
    collection: MERRA2.A3mstE.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: PFICU
  PFILSAN:
    collection: MERRA2.A3mstE.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: PFILSAN
  PFLCU:
    collection: MERRA2.A3mstE.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: PFLCU
  PFLLSAN:
    collection: MERRA2.A3mstE.05x0625.nc4
    regrid: CONSERVE
    sample: offset_1hr30min_nointerp_noextrap
    variable: PFLLSAN

  #-------------------------------------------------------------------
  # Fields from MERRA2.20150101.CN.05x0625.nc4:
  #-------------------------------------------------------------------
  FRLAKE:
    collection: MERRA2.CN.05x0625.nc4
    regrid: CONSERVE
    sample: constant
    variable: FRLAKE
  FRLAND:
    collection: MERRA2.CN.05x0625.nc4
    regrid: CONSERVE
    sample: constant
    variable: FRLAND
  FRLANDIC:
    collection: MERRA2.CN.05x0625.nc4
    regrid: CONSERVE
    sample: constant
    variable: FRLANDIC
  FROCEAN:
    collection: MERRA2.CN.05x0625.nc4
    regrid: CONSERVE
    sample: constant
    variable: FROCEAN
  OCEAN_MASK:
    collection: MERRA2.CN.05x0625.nc4
    regrid: CONSERVE
    sample: constant
    variable: FROCEAN
  PHIS:
    collection: MERRA2.CN.05x0625.nc4
    regrid: CONSERVE
    sample: constant
    variable: PHIS 

  #==============================================================================
  # to be filled in
  #==============================================================================

  #-------------------------------------------------------------------
  # Fields from Olson Land Map
  #-------------------------------------------------------------------
  OLSON00:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;0
    sample: constant
    variable: OLSON
  OLSON01:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;1
    sample: constant
    variable: OLSON
  OLSON02:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;2
    sample: constant
    variable: OLSON
  OLSON03:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;3
    sample: constant
    variable: OLSON
  OLSON04:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;4
    sample: constant
    variable: OLSON
  OLSON05:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;5
    sample: constant
    variable: OLSON
  OLSON06:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;6
    sample: constant
    variable: OLSON
  OLSON07:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;7
    sample: constant
    variable: OLSON
  OLSON08:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;8
    sample: constant
    variable: OLSON
  OLSON09:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;9
    sample: constant
    variable: OLSON
  OLSON10:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;10
    sample: constant
    variable: OLSON
  OLSON11:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;11
    sample: constant
    variable: OLSON
  OLSON12:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;12
    sample: constant
    variable: OLSON
  OLSON13:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;13
    sample: constant
    variable: OLSON
  OLSON14:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;14
    sample: constant
    variable: OLSON
  OLSON15:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;15
    sample: constant
    variable: OLSON
  OLSON16:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;16
    sample: constant
    variable: OLSON
  OLSON17:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;17
    sample: constant
    variable: OLSON
  OLSON18:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;18
    sample: constant
    variable: OLSON
  OLSON19:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;19
    sample: constant
    variable: OLSON
  OLSON20:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;20
    sample: constant
    variable: OLSON
  OLSON21:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;21
    sample: constant
    variable: OLSON
  OLSON22:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;22
    sample: constant
    variable: OLSON
  OLSON23:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;23
    sample: constant
    variable: OLSON
  OLSON24:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;24
    sample: constant
    variable: OLSON
  OLSON25:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;25
    sample: constant
    variable: OLSON
  OLSON26:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;26
    sample: constant
    variable: OLSON
  OLSON27:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;27
    sample: constant
    variable: OLSON
  OLSON28:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;28
    sample: constant
    variable: OLSON
  OLSON29:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;29
    sample: constant
    variable: OLSON
  OLSON30:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;30
    sample: constant
    variable: OLSON
  OLSON31:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;31
    sample: constant
    variable: OLSON
  OLSON32:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;32
    sample: constant
    variable: OLSON
  OLSON33:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;33
    sample: constant
    variable: OLSON
  OLSON34:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;34
    sample: constant
    variable: OLSON
  OLSON35:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;35
    sample: constant
    variable: OLSON
  OLSON36:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;36
    sample: constant
    variable: OLSON
  OLSON37:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;37
    sample: constant
    variable: OLSON
  OLSON38:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;38
    sample: constant
    variable: OLSON
  OLSON39:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;39
    sample: constant
    variable: OLSON
  OLSON40:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;40
    sample: constant
    variable: OLSON
  OLSON41:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;41
    sample: constant
    variable: OLSON
  OLSON42:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;42
    sample: constant
    variable: OLSON
  OLSON43:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;43
    sample: constant
    variable: OLSON
  OLSON44:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;44
    sample: constant
    variable: OLSON
  OLSON45:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;45
    sample: constant
    variable: OLSON
  OLSON46:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;46
    sample: constant
    variable: OLSON
  OLSON47:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;47
    sample: constant
    variable: OLSON
  OLSON48:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;48
    sample: constant
    variable: OLSON
  OLSON49:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;49
    sample: constant
    variable: OLSON
  OLSON50:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;50
    sample: constant
    variable: OLSON
  OLSON51:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;51
    sample: constant
    variable: OLSON
  OLSON52:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;52
    sample: constant
    variable: OLSON
  OLSON53:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;53
    sample: constant
    variable: OLSON
  OLSON54:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;54
    sample: constant
    variable: OLSON
  OLSON55:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;55
    sample: constant
    variable: OLSON
  OLSON56:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;56
    sample: constant
    variable: OLSON
  OLSON57:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;57
    sample: constant
    variable: OLSON
  OLSON58:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;58
    sample: constant
    variable: OLSON
  OLSON59:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;59
    sample: constant
    variable: OLSON
  OLSON60:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;60
    sample: constant
    variable: OLSON
  OLSON61:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;61
    sample: constant
    variable: OLSON
  OLSON62:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;62
    sample: constant
    variable: OLSON
  OLSON63:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;63
    sample: constant
    variable: OLSON
  OLSON64:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;64
    sample: constant
    variable: OLSON
  OLSON65:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;65
    sample: constant
    variable: OLSON
  OLSON66:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;66
    sample: constant
    variable: OLSON
  OLSON67:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;67
    sample: constant
    variable: OLSON
  OLSON68:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;68
    sample: constant
    variable: OLSON
  OLSON69:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;69
    sample: constant
    variable: OLSON
  OLSON70:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;70
    sample: constant
    variable: OLSON
  OLSON71:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;71
    sample: constant
    variable: OLSON
  OLSON72:
    collection: Olson_2001_Land_Map.025x025.generic.nc
    regrid: FRACTION;72
    sample: constant
    variable: OLSON

  #-------------------------------------------------------------------
  # Fields from Condensed_Yuan_proc_MODIS_XLAI.025x025.%y4.nc:
  #-------------------------------------------------------------------
  XLAIMULTI:
    collection: Condensed_Yuan_proc_MODIS_XLAI.025x025.%y4.nc
    regrid: CONSERVE
    sample: daily_interp_noextrap
    variable: XLAIMULTI

  #-------------------------------------------------------------------
  # AEIC Fields
  #-------------------------------------------------------------------
  # Monthly mean
  AEIC19_MONMEAN_CO:
    collection: AEIC_monmean_2019%m2.0.5x0.625.36L.nc
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: CO
  AEIC19_MONMEAN_CO2:
    collection: AEIC_monmean_2019%m2.0.5x0.625.36L.nc
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: FUELBURN
  
  # Daily (off by default)
  #AEIC_DAILY_CO:
  #  collection: AEIC2019%m2%d2.0.5x0.625.36L.nc
  #  regrid: CONSERVE
  #  sample: 
  #  variable: CO
  #AEIC_DAILY_CO2:
  #  collection: AEIC2019%m2%d2.0.5x0.625.36L.nc
  #  sample:
  #  variable: FUELBURN

  #-------------------------------------------------------------------
  # GHGI Fields
  #-------------------------------------------------------------------

  GHGI_EE_COAL_ABANDONED:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_1B1a_Abandoned_Coal

  GHGI_EE_COAL_SURFACE:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_1B1a_Surface_Coal

  GHGI_EE_COAL_UNDERGROUND:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_1B1a_Underground_Coal

  GHGI_EE_GAS_DISTRIBUTION:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_1B2b_Natural_Gas_Distribution

  GHGI_EE_GAS_EXPLORATION:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_1B2b_Natural_Gas_Exploration

  GHGI_EE_GAS_POSTMETER:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_Supp_1B2b_PostMeter

  GHGI_EE_GAS_PROCESSING:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_1B2b_Natural_Gas_Processing

  GHGI_EE_GAS_PRODUCTION:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_1B2b_Natural_Gas_Production

  GHGI_EE_GAS_TRANSMISSION:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_1B2b_Natural_Gas_TransmissionStorage

  GHGI_EE_LANDFILLS_COMP:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_5B1_Composting

  GHGI_EE_LANDFILLS_IND:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_5A1_Landfills_Industrial

  GHGI_EE_LANDFILLS_MSW:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_5A1_Landfills_MSW 

  GHGI_EE_LIVESTOCK_ENT:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_3A_Enteric_Fermentation

  GHGI_EE_LIVESTOCK_MAN:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_3B_Manure_Management

  GHGI_EE_OIL_EXPLORATION:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_1B2a_Petroleum_Systems_Exploration

  GHGI_EE_OIL_PRODUCTION:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_1B2a_Petroleum_Systems_Production

  GHGI_EE_OIL_REFINING:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_1B2a_Petroleum_Systems_Refining

  GHGI_EE_OIL_TRANSPORT:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_1B2a_Petroleum_Systems_Transport

  GHGI_EE_OTHER_ABOG:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_1B2ab_Abandoned_Oil_Gas

  GHGI_EE_OTHER_BURN:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_3F_Field_Burning

  GHGI_EE_OTHER_FIND:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_2C2_Industry_Ferroalloy

  GHGI_EE_OTHER_MCOMB:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_1A_Combustion_Mobile

  GHGI_EE_OTHER_PIND:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_2B8_Industry_Petrochemical

  GHGI_EE_OTHER_SCOMB:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_1A_Combustion_Stationary

  GHGI_EE_RICE:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_3C_Rice_Cultivation

  GHGI_EE_WASTEWATER_DOM:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_5D_Wastewater_Treatment_Domestic

  GHGI_EE_WASTEWATER_IND:
    collection: Express_Extension_Gridded_GHGI_Methane_v2_%y4.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4_5D_Wastewater_Treatment_Industrial

  #==============================================================================
  # Fields from Scarpelli Mexico
  #==============================================================================

  MEX_COAL:
    collection: MEX_Tia2020_coal_2015.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: constant
    variable: emis_ch4

  MEX_GAS:
    collection: MEX_Tia2020_gas_2015.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: constant
    variable: emis_ch4

  MEX_LANDFILLS:
    collection: MEX_Tia2020_landfill_2015.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: constant
    variable: emis_ch4

  MEX_LIVESTOCK_A:
    collection: MEX_Tia2020_livestock_A_2015.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: constant
    variable: emis_ch4

  MEX_LIVESTOCK_B:
    collection: MEX_Tia2020_livestock_B_2015.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: constant
    variable: emis_ch4

  MEX_OIL:
    collection: MEX_Tia2020_oil_2015.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: constant
    variable: emis_ch4

  MEX_OTHER:
    collection: MEX_Tia2020_other_anthro_2015.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: constant
    variable: emis_ch4

  MEX_RICE:
    collection: MEX_Tia2020_rice_2015.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: constant
    variable: emis_ch4

  MEX_WASTEWATER:
    collection: MEX_Tia2020_waste_2015.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: constant
    variable: emis_ch4


  #==============================================================================
  # Fields from Scarpelli Canada
  #==============================================================================

  CAN_COAL:
    collection: can_emis_coal_2018.nc
    regrid: CONSERVE
    sample: constant
    variable: coal_total

  CAN_LIVESTOCK:
    collection: can_emis_livestock_2018.nc
    regrid: CONSERVE
    sample: constant
    variable: livestock_total

  CAN_OIL_GAS_COMBUSTION:
    collection: can_emis_oil_gas_combustion_2018.nc
    regrid: CONSERVE
    sample: constant
    variable: oil_gas_combustion_total

  CAN_OIL_GAS_LEAKAGE:
    collection: can_emis_oil_gas_leakage_2018.nc
    regrid: CONSERVE
    sample: constant
    variable: oil_gas_leakage_total

  CAN_OIL_GAS_VENT_FLARE:
    collection: can_emis_oil_gas_vent_flare_2018.nc
    regrid: CONSERVE
    sample: constant
    variable: oil_gas_vent_flare_total

  CAN_OTHER:
    collection: can_emis_other_minor_sources_2018.nc
    regrid: CONSERVE
    sample: constant
    variable: other_minor_sources_total

  CAN_SOLID_WASTE:
    collection: can_emis_solid_waste_2018.nc
    regrid: CONSERVE
    sample: constant
    variable: solid_waste_total

  CAN_WASTEWATER:
    collection: can_emis_wastewater_2018.nc
    regrid: CONSERVE
    sample: constant
    variable: wastewater_total
  
  #==============================================================================
  # GFEI Fields
  #==============================================================================
  GFEI_CH4_COAL:
    collection: Global_Fuel_Exploitation_Inventory_v3_2020_Coal.nc
    regrid: CONSERVE
    sample: constant
    variable: Coal
  GFEI_CH4_GAS:
    collection: Global_Fuel_Exploitation_Inventory_v3_2020_Gas_All.nc
    regrid: CONSERVE
    sample: constant
    variable: Gas_All
  GFEI_CH4_OIL:
    collection: Global_Fuel_Exploitation_Inventory_v3_2020_Oil_All.nc
    regrid: CONSERVE
    sample: constant
    variable: Oil_All
  
  #==============================================================================
  # GRPI Fields
  #==============================================================================
  GRPI_CH4_RICE:
    collection: GRPI_01x01.nc
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: emi_ch4

  #==============================================================================
  # EDGARv8.0 Fields
  #==============================================================================
  EDGAR8_CH4_AGS:
    collection: v8.0_FT2022_GHG_CH4_%y4_AGS_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_CHE:
    collection: v8.0_FT2022_GHG_CH4_%y4_CHE_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_ENE:
    collection: v8.0_FT2022_GHG_CH4_%y4_ENE_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_IND:
    collection: v8.0_FT2022_GHG_CH4_%y4_IND_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_IRO:
    collection: v8.0_FT2022_GHG_CH4_%y4_IRO_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_PRO_COAL:
    collection: v8.0_FT2022_GHG_CH4_%y4_PRO_COAL_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_PRO_GAS:
    collection: v8.0_FT2022_GHG_CH4_%y4_PRO_GAS_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_PRO_OIL:
    collection: v8.0_FT2022_GHG_CH4_%y4_PRO_OIL_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_RCO:
    collection: v8.0_FT2022_GHG_CH4_%y4_RCO_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_REF_TRF:
    collection: v8.0_FT2022_GHG_CH4_%y4_REF_TRF_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_SWD_LDF:
    collection: v8.0_FT2022_GHG_CH4_%y4_SWD_LDF_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_TNR_Aviation_CDS:
    collection: v8.0_FT2022_GHG_CH4_%y4_TNR_Aviation_CDS_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_TNR_Aviation_CRS:
    collection: v8.0_FT2022_GHG_CH4_%y4_TNR_Aviation_CRS_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_TNR_Aviation_LTO:
    collection: v8.0_FT2022_GHG_CH4_%y4_TNR_Aviation_LTO_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_TNR_Other:
    collection: v8.0_FT2022_GHG_CH4_%y4_TNR_Other_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_TNR_Ship:
    collection: v8.0_FT2022_GHG_CH4_%y4_TNR_Ship_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_TRO:
    collection: v8.0_FT2022_GHG_CH4_%y4_TRO_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4
  EDGAR8_CH4_WWT:
    collection: v8.0_FT2022_GHG_CH4_%y4_WWT_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4

  ### EDGARv8: commented out by default ###
  
  #EDGAR8_CH4_ENF:
  #  collection: v8.0_FT2022_GHG_CH4_%y4_ENF_flx.nc
  #  regrid: CONSERVE
  #  sample: monthly_nointerp_noextrap
  #  variable: emi_ch4
  #EDGAR_CH4_MNM:
  #  collection: v8.0_FT2022_GHG_CH4_%y4_MNM_flx.nc
  #  regrid: CONSERVE
  #  sample: monthly_nointerp_noextrap
  #  variable: emi_ch4
  
  ### Comment out to avoid double counting with GFED
  
  #EDGAR8_CH4_AWB
  #  collection: v8.0_FT2022_GHG_CH4_%y4_AWB_flx.nc
  #  regrid: CONSERVE
  #  sample: monthly_nointerp_noextrap
  #  variable: emi_ch4
  EDGAR8_CH4_SWD_INC:
    collection: v8.0_FT2022_GHG_CH4_%y4_SWD_INC_flx.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emi_ch4

  #==============================================================================
  # EDGARv7 Fields
  #==============================================================================
  EDGAR7_CH4_LIVESTOCK__4A:
    collection: v7.0_FT2021_CH4_%y4_ENF.0.1x0.1.nc
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4
  EDGAR7_CH4_LIVESTOCK__4B:
    collection: v7.0_FT2021_CH4_%y4_MNM.0.1x0.1.nc
    regrid: CONSERVE
    sample: annual_nointerp_noextrap
    variable: emi_ch4

  #==============================================================================
  # CH4: CEDS (historical) or Shared Socioeconomic Pathways (future)
  # NOTE: this is only for GCAP2 meteorology, so we can comment out
  #==============================================================================
  #CMIP6_CH4_AGR:
    #collection: $GCAP2SCENARIO_%y4.nc4
    #regrid: CONSERVE
    #sample: monthly_interp_noextrap
    #variable: CH4_agr
  #CMIP6_CH4_ENE:
    #collection: $GCAP2SCENARIO_%y4.nc4
    #regrid: CONSERVE
    #sample: monthly_interp_noextrap
    #variable: CH4_ene
  #CMIP6_CH4_IND:
    #collection: $GCAP2SCENARIO_%y4.nc4
    #regrid: CONSERVE
    #sample: monthly_interp_noextrap
    #variable: CH4_ind
  #CMIP6_CH4_TRA:
    #collection: $GCAP2SCENARIO_%y4.nc4
    #regrid: CONSERVE
    #sample: monthly_interp_noextrap
    #variable: CH4_tra
  #CMIP6_CH4_RCO:
    #collection: $GCAP2SCENARIO_%y4.nc4
    #regrid: CONSERVE
    #sample: monthly_interp_noextrap
    #variable: CH4_rco
  #CMIP6_CH4_SLV:
    #collection: $GCAP2SCENARIO_%y4.nc4
    #regrid: CONSERVE
    #sample: monthly_interp_noextrap
    #variable: CH4_slv
  #CMIP6_CH4_WST:
    #collection: $GCAP2SCENARIO_%y4.nc4
    #regrid: CONSERVE
    #sample: monthly_interp_noextrap
    #variable: CH4_wst
  #CMIP6_CH4_SHP:
    #collection: $GCAP2SCENARIO_%y4.nc4
    #regrid: CONSERVE
    #sample: monthly_interp_noextrap
    #variable: CH4_shp
  
  # --- CH4: BB4MIPs historical / SSP future biomass burning inventories ---
  #
  #CMIP6_BB_CH4:
    #collection: $GCAP2SCENARIO_%y4.nc4
    #sample: monthly_interp_noextrap
    #variable: CH4_shp

  #==============================================================================
  # Fields from JPL WetCHARTs
  #==============================================================================
  JPLW_CH4:
    collection: JPL_WetCharts_2010-2019.Ensemble_Mean.0.5x0.5.nc
    linear_transformation:
      - 0.0
      - 2.66350462e-22
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: emi_ch4

  #==============================================================================
  # Fields from LPJ MERRA2
  #==============================================================================
  LPJ_CH4:
    collection: LPJ_MERRA2_%y4_0.5x0.5.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: emis_ch4

  #==============================================================================
  # Geological Seeps Fields
  #==============================================================================
  CH4_SEEPS:
    collection: Etiope_CH4GeologicalEmis_ScaledToHmiel.1x1.nc
    regrid: CONSERVE
    sample: constant
    variable: emi_ch4

  #==============================================================================
  # Reservoir Emissions Fields (Delwich et al 2022)
  #==============================================================================
  CH4_RES_DAM:
    collection: ResME_Dam_Emissions.0.1x0.1.nc
    regrid: CONSERVE
    sample: constant
    variable: CH4emis

  CH4_RES_SFC:
    collection: ResME_Surface_Emissions.0.1x0.1.nc
    regrid: CONSERVE
    sample: constant
    variable: CH4emis

  #==============================================================================
  # Termite Emissions Fields
  #==============================================================================
  CH4_TERMITES:
    collection: termites.geos.4x5.nc
    regrid: CONSERVE
    sample: constant
    variable: CH4

  #==============================================================================
  # Soil Absorption fields from MeMo model
  #==============================================================================
  # Note: use climatology by default, annual emissions are disabled
  CH4_SOILABSORB:
    collection: MeMo_CH4uptake_Climatology.nc
    #collecton: MeMo_CH4uptake_1990-2009.nc
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: CH4uptake

  #==============================================================================
  # CEDS CO Fields 
  #==============================================================================
  CEDS_CO_AGR:
     collection: CEDS_CO_0.1x0.1_%y4.nc
     regrid: CONSERVE
     sample: monthly_nointerp_noextrap
     variable: CO_agr
  CEDS_CO_ENE:
     collection: CEDS_CO_0.1x0.1_%y4.nc
     regrid: CONSERVE
     sample: monthly_nointerp_noextrap
     variable: CO_ene
  CEDS_CO_IND:
     collection: CEDS_CO_0.1x0.1_%y4.nc
     regrid: CONSERVE
     sample: monthly_nointerp_noextrap
     variable: CO_ind
  CEDS_CO_RCO:
     collection: CEDS_CO_0.1x0.1_%y4.nc
     regrid: CONSERVE
     sample: monthly_nointerp_noextrap
     variable: CO_rco
  CEDS_CO_SHP:
     collection: CEDS_CO_0.1x0.1_%y4.nc
     regrid: CONSERVE
     sample: monthly_nointerp_noextrap
     variable: CO_shp
  CEDS_CO_SLV:
     collection: CEDS_CO_0.1x0.1_%y4.nc
     regrid: CONSERVE
     sample: monthly_nointerp_noextrap
     variable: CO_slv
  CEDS_CO_TRA:
     collection: CEDS_CO_0.1x0.1_%y4.nc
     regrid: CONSERVE
     sample: monthly_nointerp_noextrap
     variable: CO_tra
  CEDS_CO_WST:
     collection: CEDS_CO_0.1x0.1_%y4.nc
     regrid: CONSERVE
     sample: monthly_nointerp_noextrap
     variable: CO_wst

  #==============================================================================
  # CO2 Emissions fields
  #==============================================================================
  FOSSILCO2_MONTHLY:
     collection: ODIAC_CO2.monthly.generic.1x1.nc
     regrid: CONSERVE
     sample: monthly_offset_1hr_nointerp_extrap
     variable: CO2
  FOSSILCO2_ODIAC:
    collection: ODIAC_CO2.monthly.generic.1x1.nc
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: CO2
  OCEANCO2_SCALED_MONTHLY:
    collection: Scaled_Ocean_CO2_monthly.nc
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: CO2
  SIB_BBIO_CO2:
    collection: SiB3_3hr_NEP.nc
    regrid: CONSERVE
    sample: hourly_nointerp_extrap
    variable: CO2
  CO2_NET_TERRESTRIAL:
    collection: Net_terrestrial_exch_5.29Pg.generic.1x1.nc
    regrid: CONSERVE
    sample: constant
    variable: CO2
  CEDS_CO2_SHP:
    collection: CEDS_CO2_0.1x0.1_%y4.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: CO2_shp
  CO2_LIVESTOCK:
    collection: CH4_source.geos.2x25.nc
    regrid: CONSERVE
    sample: monthly_offset_1hr_nointerp_extrap
    variable: CH4_004
  CO2_NATURAL:
    collection: CH4_source.geos.2x25.nc
    regrid: CONSERVE
    sample: monthly_offset_1hr_nointerp_extrap
    variable: CH4_012
  CO2_RICE:
    collection: CH4_source.geos.2x25.nc
    regrid: CONSERVE
    sample: monthly_offset_1hr_nointerp_extrap
    variable: CH4_007
  CO2_WASTE:
    collection: CH4_source.geos.2x25.nc
    regrid: CONSERVE
    sample: monthly_offset_1hr_nointerp_extrap
    variable: CH4_005
  CO2_WETLANDS:
    collection: CH4_source.geos.2x25.nc
    regrid: CONSERVE
    sample: monthly_offset_1hr_nointerp_extrap
    variable: CH4_010
  CO2_ISOPRENE:
    collection: Isoprene-2004.geos.2x25.nc
    regrid: CONSERVE
    sample: monthly_offset_1hr_nointerp_extrap
    variable: ISOP
  CO2_MONOTERP:
    collection: Monoterpene-2004.geos.2x25.nc
    regrid: CONSERVE
    sample: monthly_1hr_offset_nointerp_extrap
    variable: MONOT
  CO2_COPROD:
    collection: CO2_prod_rates.GEOS5.2x25.72L.nc
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: LCO

  #==============================================================================
  # GFAS Biomass Burning Fields 
  #==============================================================================
  GFAS_CO_3D:
    collection: GFAS
    regrid: CONSERVE
    sample: daily_nointerp_extrap
    variable: cofire_3d
  GFAS_CO_2D:
    collection: GFAS
    regrid: CONSERVE
    sample: daily_nointerp_extrap
    variable: cofire
  GFAS_CH4_2D:
    collection: GFAS
    regrid: CONSERVE
    sample: daily_nointerp_extrap
    variable: ch4fire
  GFAS_CO2_2D:
    collection: GFAS
    regrid: CONSERVE
    sample: daily_nointerp_extrap
    variable: co2fire

  #==============================================================================
  # OCS emission flux fields (used if USE_OCS_DATA=true in HEMCO_Config.rc)
  #==============================================================================

  OCS_ANTHRO:
    collection: ocs_anthro
    linear_transformation:
      - 0.0
      - 1.0e-06
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: COS_Flux
  
  OCS_BIOMASS:
    collection: ocs_biomass
    linear_transformation:
      - 0.0
      - 1.0e-06
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: COS_Flux
  
  OCS_MISSING_OCEAN:
    collection: ocs_missing_ocean
    linear_transformation:
      - 0.0
      - 1.0e-06
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: COS_Flux
  
  OCS_OCEAN:
    collection: ocs_ocean
    linear_transformation:
      - 0.0
      - 1.0e-06
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: COS_Flux

  #==============================================================================
  # HEMCO extension fields
  #==============================================================================

# GFED4
  GFED_AGRI:
    collection: GFED4_gen.025x025.%y4%m2.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: DM_AGRI
  GFED_BORF:
    collection: GFED4_gen.025x025.%y4%m2.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: DM_BORF
  GFED_DEFO:
    collection: GFED4_gen.025x025.%y4%m2.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: DM_DEFO
  GFED_PEAT:
    collection: GFED4_gen.025x025.%y4%m2.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: DM_PEAT
  GFED_SAVA:
    collection: GFED4_gen.025x025.%y4%m2.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: DM_SAVA
  GFED_TEMP:
    collection: GFED4_gen.025x025.%y4%m2.nc
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: DM_TEMP

  # GFED daily scale factors
  GFED_FRAC_DAY:
    collection: GFED4_dailyfrac_gen.025x025.%y4%m2.nc
    regrid: CONSERVE
    sample: daily_interp_noextrap
    variable: GFED_FRACDAY

  # GFED 3hourly
  GFED_FRAC_3HOUR:
    collection: GFED4_3hrfrac_gen.025x025.%y4%m2.nc
    regrid: CONSERVE
    sample: three_hourly_interp_noextrap
    variable: GFED_FRAC_3HOUR

  #==============================================================================
  # Non-emissions data
  #==============================================================================

  TIMEZONES:
    collection: timezones_vohra_2017_0.1x0.1.nc
    regrid: VOTE
    sample: monthly_nointerp_extrap
    variable: UTC_OFFSET

  # Change collection input here if using the latest 10-year benchmark
  GLOBAL_OH:
    collection: OH_3Dglobal.geos5.72L.4x5.nc
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: OH

  GLOBAL_Cl:
    collection: GEOSChem.SpeciesConc.%y4%m201_0000z.nc4
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: SpeciesConc_Cl

  CH4_LOSS:
    collection: GCC14_72LM.ch4loss.4x5.nc4
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: CH4loss

  PCO_CH4:
    collection: GEOSChem.ProdLoss.%y4%m201_0000z.nc4
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: ProdCOfromCH4

  PCO_NMVOC:
    collection: GEOSChem.ProdLoss.%y4%m201_0000z.nc4
    regrid: CONSERVE
    sample: monthly_nointerp_noextrap
    variable: ProdCOfromNMVOC

  GMI_LOSS_CO:
    collection: gmi.clim.CO.geos5.2x25.nc
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: loss

  GMI_PROD_CO:
    collection: gmi.clim.CO.geos5.2x25.nc
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: prod

  #==============================================================================
  # Scale factors
  #==============================================================================

#==============================================================================
# -- Scale factors for CH4 emissions --
#==============================================================================

  # --- GHGI seasonal scale factors ---
  GHGI_GAS_EXP_SF:
    collection: GHGI_monthly_scale_factors
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: monthly_scale_factor_1B2b_Natural_Gas_Exploration

  GHGI_GAS_PRD_SF:
    collection: GHGI_monthly_scale_factors
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: monthly_scale_factor_1B2b_Natural_Gas_Production

  GHGI_LIV_MAN_SF:
    collection: GHGI_monthly_scale_factors
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: monthly_scale_factor_3B_Manure_Management

  GHGI_OIL_EXP_SF:
    collection: GHGI_monthly_scale_factors
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: monthly_scale_factor_1B2a_Petroleum_Systems_Exploration

  GHGI_OIL_PRD_SF:
    collection: GHGI_monthly_scale_factors
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: monthly_scale_factor_1B2a_Petroleum_Systems_Production

  GHGI_OIL_REF_SF:
    collection: GHGI_monthly_scale_factors
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: monthly_scale_factor_1B2a_Petroleum_Systems_Refining

  GHGI_OIL_TRA_SF:
    collection: GHGI_monthly_scale_factors
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: monthly_scale_factor_1B2a_Petroleum_Systems_Transport

  GHGI_OTH_BUR_SF:
    collection: GHGI_monthly_scale_factors
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: monthly_scale_factor_3F_Field_Burning

  GHGI_OTH_STA_SF:
    collection: GHGI_monthly_scale_factors
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: monthly_scale_factor_1A_Combustion_Stationary

  GHGI_RIC_CUL_SF:
    collection: GHGI_monthly_scale_factors
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: monthly_scale_factor_3C_Rice_Cultivation

  # Scarpelli Mexico manure and rice scale factors
  MANURE_SF:
    collection: EMICH4_Manure_ScalingFactors.WithClimatology.nc
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: sf_ch4

  RICE_SF:
    collection: EMICH4_Rice_ScalingFactors.SetMissing.nc
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: sf_ch4

  # Seasonal scale factors for EDGARv7
  EDGAR_SEASONAL_SF_ENF:
    collection: EDGARv6_CH4_MonthlyScaleFactors_ENF.0.1x0.1.nc
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: sf_ch4

  EDGAR_SEASONAL_SF_MNM:
    collection: EDGARv6_CH4_MonthlyScaleFactors_MNM.0.1x0.1.nc
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: sf_ch4


  #==============================================================================
  # -- Scale factors for CO emissions --
  #==============================================================================

  # CEDS vertical partitioning
  ENERGY_LEVS:
    collection: gc_layers.nc
    regrid: CONSERVE
    sample: constant
    variable: g_energy

  INDUSTRY_LEVS:
    collection: gc_layers.nc
    regrid: CONSERVE
    sample: constant
    variable: g_industry

  SHIP_LEVS:
    collection: gc_layers.nc
    regrid: CONSERVE
    sample: constant
    variable: cmv_c3

  #==============================================================================
  # Scale factors for CO2 emissions (used if USE_CO2_DATA=true in HEMCO_Config.rc)
  #==============================================================================

  # National fossil fuel CO2 scale factors (Nassar et al, 2013)
  CO2_DIURNAL:
    collection: TIMES_diurnal_scale_factors.nc
    regrid: CONSERVE
    sample: hourly_nointerp_extrap
    variable: diurnal_scale_factors

  CO2_WEEKLY:
    collection: TIMES_weekly_scale_factors.nc
    regrid: CONSERVE
    sample: daily_nointerp_extrap
    variable: weekly_scale_factors

  # Domestic aviation surface correction factor
  AVIATION_SURF_CORR:
    collection: Aviation_SurfCorr_SclFac.1x1.nc
    regrid: CONSERVE
    sample: daily_nointerp_extrap
    variable: CO2

  #========================================================
  # --- Scale factors for OH ---
  #========================================================
  OH_pert_factor:
     collection: gridded_perturbation_oh_scale.nc
     regrid: CONSERVE
     sample: constant
     variable: oh_scale
  
  #==============================================================================
  # --- Scale factors for posterior run ---
  #==============================================================================
  EMIS_SF:
     collection: gridded_posterior.nc
     regrid: CONSERVE
     sample: constant
     variable: ScaleFactor

  #==============================================================================
  # --- Scale factors for analytical inversions ---
  #==============================================================================

  # Add perturbations to individual state vector element (N) following this format
  SCALE_PERT:
     collection: gridded_pert_scale_1.nc
     regrid: CONSERVE
     sample: constant
     variable: scale
 
  SCALE_ELEM_000N:
     collection: StateVector.nc
     regrid: CONSERVE
     sample: constant
     variable: StateVector

  #==============================================================================
  # Masks
  #==============================================================================

  # Comment these lines if you are not using Scarpelli_Mexico
  MEX_MASK:
    collection: Mexico_Mask.01x01.nc
    regrid: CONSERVE
    sample: constant
    variable: MASK

  MEX_MASK_MIRROR:
    collection: Mexico_Mask_Mirror.01x01.nc
    regrid: CONSERVE
    sample: constant
    variable: MASK

  # Comment these lines if you are not using Scarpelli_Canada
  CAN_MASK:
    collection: Canada_Mask.01x01.nc
    regrid: CONSERVE
    sample: constant
    variable: MASK

  CAN_MASK_MIRROR:
    collection: Canada_Mask_Mirror.01x01.nc
    regrid: CONSERVE
    sample: constant
    variable: MASK

  # Comment these lines if you are not using GHGI_v2/GHGIv2_Express_Ext
  CONUS_MASK:
    collection: CONUS_Mask.01x01.nc
    regrid: CONSERVE
    sample: constant
    variable: MASK

  CONUS_MASK_MIRROR:
    collection: CONUS_Mask_Mirror.01x01.nc
    regrid: CONSERVE
    sample: constant
    variable: MASK

  # Comment these lines if you are not using any of the CEDS inventories
  CHINA_MASK:
    collection: China_mask.generic.1x1.nc
    regrid: CONSERVE
    sample: constant
    variable: MASK

  # For CH4 emissions from ResME
  SEASONAL_RES_MASK:
    collection: reservoir_mask.01x01.nc
    regrid: CONSERVE
    sample: monthly_nointerp_extrap
    variable: Mask

##==============================================================================
# --- Fields for lightning emissions (Extension 103) ---
# Not used but included in Chem_Registry.rc import list
##==============================================================================
  CONV_DEPTH:
    collection: /dev/null
    variable: CTH
  FLASH_DENS:
    collection: /dev/null
    variable: LDENS

##################################
## END EXTDATA.YAML
