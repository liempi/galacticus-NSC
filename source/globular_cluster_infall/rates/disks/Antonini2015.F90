!! Copyright 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018,
!!           2019, 2020, 2021, 2022, 2023, 2024, 2025
!!    Andrew Benson <abenson@carnegiescience.edu>
!!
!! This file is part of Galacticus.
!!
!!    Galacticus is free software: you can redistribute it and/or modify
!!    it under the terms of the GNU General Public License as published by
!!    the Free Software Foundation, either version 3 of the License, or
!!    (at your option) any later version.
!!
!!    Galacticus is distributed in the hope that it will be useful,
!!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!!    GNU General Public License for more details.
!!
!!    You should have received a copy of the GNU General Public License
!!    along with Galacticus.  If not, see <http://www.gnu.org/licenses/>.

  !!{RST
  Implementation of the rate of infall of globular clusters to the center of galactic disks by dynamical friction of
  :cite:t:`antonini_coevolution_2015`.
  !!}

  use :: Dark_Matter_Halo_Scales, only : darkMatterHaloScaleClass

  !![
  <globularClusterInfallRateDisks name="globularClusterInfallRateDisksAntonini2015" docformat="rst">
   <description>
   A rate of infall of globular clusters to the center of galactic disks by dynamical friction, following the model of
   :cite:t:`antonini_coevolution_2015`. A cluster of mass :math:`m` at radius :math:`r` loses its angular momentum, and falls in,
   on a timescale (their equations 18 to 20)

   .. math::

      \frac{1}{t_\mathrm{df}(m,r)} = \frac{G^2 m}{V_\mathrm{vir} r} \left( \frac{\Sigma_\star(r)}{\sigma_\star^2} + \frac{\Sigma_\mathrm{gas}(r)}{\sigma_\mathrm{gas}^2} \right),

   where :math:`V_\mathrm{vir}` is the virial velocity of the halo, :math:`\Sigma_\star(r)` and :math:`\Sigma_\mathrm{gas}(r)` are
   the surface densities of stars and gas in the disk, and the velocity dispersions of its stars and gas are
   :math:`\sigma_\star = 0.29 V_\mathrm{max}` and :math:`\sigma_\mathrm{gas} = 0.1 \sigma_\star`. Here :math:`V_\mathrm{max}` is the
   maximum of the rotation curve of the stars and gas of the disk (or of its stars alone if it has no gas). Clusters are
   distributed in radius like the stars of the disk, and in mass as :math:`\mathrm{d}N/\mathrm{d}m \propto m^{-2}` between
   :math:`m_\mathrm{min}=`\ ``[massMinimumGlobularClusters]`` and :math:`m_\mathrm{max}=`\ ``[massMaximumGlobularClusters]``. The
   mass in clusters, :math:`M_\mathrm{gc}`, then falls in at a rate

   .. math::

      \dot{M}_\mathrm{gc} = M_\mathrm{gc} \int_{m_\mathrm{min}}^{m_\mathrm{max}} \frac{\mathrm{d}m}{m \ln(m_\mathrm{max}/m_\mathrm{min})} \int_{r_\mathrm{cap}}^{10 R_\mathrm{d}} \frac{\Sigma_\star(r)}{M_\star} \frac{2 \pi r\,\mathrm{d}r}{t_\mathrm{df}(m,r)},

   where :math:`M_\star` is the mass of stars in the disk, and :math:`R_\mathrm{d}` is its scale length. Clusters are weighted by
   their mass, :math:`m\,\mathrm{d}N/\mathrm{d}m`, so that this is the rate at which cluster mass falls in. (Equation 16 of
   :cite:t:`antonini_coevolution_2015` weights clusters by number instead, which counts each one as having the mean cluster mass.)
   The integral over mass is evaluated analytically.

   Clusters that come within the capture radius, :math:`r_\mathrm{cap}`, join the nuclear star cluster. This is the radius of
   influence of the nuclear star cluster: the radius of the sphere within which the stars and gas of the disk and spheroid have
   the same mass as the nuclear star cluster (stars and gas), so that inside it the nuclear star cluster dominates the gravity of
   the galaxy. Dark matter and any central black hole are ignored. The capture radius is no less than 15 pc, and takes that value
   while there is no nuclear star cluster. :cite:t:`antonini_coevolution_2015` instead stop clusters at the edge of the nuclear
   star cluster, five times its half-mass radius, and 15 pc is the smallest edge in their model (their equation 25). If the
   nuclear star cluster outweighs the disk and spheroid out to :math:`10 R_\mathrm{d}`, no clusters fall in.
   </description>
  </globularClusterInfallRateDisks>
  !!]
  type, extends(globularClusterInfallRateDisksClass) :: globularClusterInfallRateDisksAntonini2015
     !!{RST
     Implementation of the :cite:t:`antonini_coevolution_2015` rate of infall of globular clusters to the center of galactic
     disks.
     !!}
     private
     class           (darkMatterHaloScaleClass), pointer :: darkMatterHaloScale_             => null()
     double precision                                    :: massMinimumGlobularClusters               , massMaximumGlobularClusters
     integer                                             :: globularClusterStellarMassDiskID
   contains
     final     ::         globularClusterInfallDisksAntonini2015Destructor
     procedure :: rate => globularClusterInfallDisksAntonini2015Rate
  end type globularClusterInfallRateDisksAntonini2015

  interface globularClusterInfallRateDisksAntonini2015
     !!{RST
     Constructors for the :galacticus-class:`globularClusterInfallRateDisksAntonini2015` globular cluster infall rate in disks
     class.
     !!}
     module procedure globularClusterInfallDisksAntonini2015ConstructorParameters
     module procedure globularClusterInfallDisksAntonini2015ConstructorInternal
  end interface globularClusterInfallRateDisksAntonini2015

contains

  function globularClusterInfallDisksAntonini2015ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`globularClusterInfallRateDisksAntonini2015` globular cluster infall rate in disks class
    which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (globularClusterInfallRateDisksAntonini2015)                :: self
    type            (inputParameters                           ), intent(inout) :: parameters
    class           (darkMatterHaloScaleClass                  ), pointer       :: darkMatterHaloScale_
    double precision                                                            :: massMinimumGlobularClusters, massMaximumGlobularClusters

    !![
    <inputParameter>
      <name>massMinimumGlobularClusters</name>
      <defaultValue>1.0d2</defaultValue>
      <description>Minimum mass of the globular clusters in the disk component.</description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter>
      <name>massMaximumGlobularClusters</name>
      <defaultValue>1.0d7</defaultValue>
      <description>Maximum mass of the globular clusters in the disk component.</description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="darkMatterHaloScale" name="darkMatterHaloScale_" source="parameters"/>
    !!]
    self=globularClusterInfallRateDisksAntonini2015(massMinimumGlobularClusters,massMaximumGlobularClusters,darkMatterHaloScale_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"/>
    !!]
    return
  end function globularClusterInfallDisksAntonini2015ConstructorParameters

  function globularClusterInfallDisksAntonini2015ConstructorInternal(massMinimumGlobularClusters,massMaximumGlobularClusters,darkMatterHaloScale_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`globularClusterInfallRateDisksAntonini2015` globular cluster infall rate in
    disks class.
    !!}
    implicit none
    type            (globularClusterInfallRateDisksAntonini2015)                        :: self
    double precision                                            , intent(in   )         :: massMinimumGlobularClusters, massMaximumGlobularClusters
    class           (darkMatterHaloScaleClass                  ), intent(in   ), target :: darkMatterHaloScale_

    !![
    <constructorAssign variables="massMinimumGlobularClusters, massMaximumGlobularClusters, *darkMatterHaloScale_"/>
    <addMetaProperty component="disk" name="globularClusterStellarMassDisk" id="self%globularClusterStellarMassDiskID" isEvolvable="yes" isCreator="no"/>
    !!]
    return
  end function globularClusterInfallDisksAntonini2015ConstructorInternal

  subroutine globularClusterInfallDisksAntonini2015Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`globularClusterInfallRateDisksAntonini2015` globular cluster infall rate in disks
    class.
    !!}
    implicit none
    type(globularClusterInfallRateDisksAntonini2015), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_"/>
    !!]
    return
  end subroutine globularClusterInfallDisksAntonini2015Destructor

  double precision function globularClusterInfallDisksAntonini2015Rate(self,node) result(rate)
    !!{RST
    Returns the rate (in :math:`\mathrm{M}_\odot\,\mathrm{Gyr}^{-1}`) at which the globular clusters in the disk of ``node`` fall
    in to the nuclear star cluster by dynamical friction.
    !!}
    use :: Galactic_Structure_Options          , only : componentTypeDisk                    , massTypeBaryonic         , massTypeGaseous, massTypeStellar
    use :: Galacticus_Nodes                    , only : nodeComponentDisk                    , nodeComponentDiskStandard, treeNode
    use :: Mass_Distributions                  , only : massDistributionClass
    use :: Nuclear_Star_Cluster_Radii_Influence, only : Nuclear_Star_Cluster_Radius_Influence
    use :: Numerical_Constants_Astronomical    , only : gigayear                             , megaParsec
    use :: Numerical_Constants_Prefixes        , only : kilo
    use :: Numerical_Integration               , only : integrator
    implicit none
    class           (globularClusterInfallRateDisksAntonini2015), intent(inout), target  :: self
    type            (treeNode                                  ), intent(inout), target  :: node
    class           (massDistributionClass                     ), pointer                :: massDistributionStellar_ , massDistributionGaseous_, &
         &                                                                                  massDistributionRotation_
    class           (nodeComponentDisk                         ), pointer                :: disk
    double precision                                            , parameter              :: radiusOuterDimensionless =10.0d0
    double precision                                                                     :: massStellar              , radiusDisk              , &
         &                                                                                  massGlobularClusterDisk  , velocityVirial          , &
         &                                                                                  velocityDispersionStellar, velocityDispersionGas   , &
         &                                                                                  radiusInner              , radiusOuter             , &
         &                                                                                  massMeanGlobularCluster  , integralRadius
    type            (integrator                                )                         :: integrator_

    rate =  0.0d0
    disk => node%disk()
    select type (disk)
    class is (nodeComponentDiskStandard)
       ! Check that the disk is physical.
       massStellar=disk%massStellar()
       radiusDisk =disk%radius     ()
       if (massStellar <= 0.0d0 .or. radiusDisk <= 0.0d0) return
       massGlobularClusterDisk=disk%floatRank0MetaPropertyGet(self%globularClusterStellarMassDiskID) ! M☉
       if (massGlobularClusterDisk <= 0.0d0) return
       ! Clusters that come within the capture radius, inside which the nuclear star cluster dominates the mass of the galaxy, join
       ! the nuclear star cluster, so integrate from there outward. If the nuclear star cluster dominates out to the outer radius, no
       ! clusters fall in.
       radiusOuter=+radiusOuterDimensionless &
            &      *radiusDisk
       radiusInner=Nuclear_Star_Cluster_Radius_Influence(node,radiusOuter)
       if (radiusInner >= radiusOuter) return
       ! The infall rate of a cluster is proportional to its mass, m. Average m over the cluster mass function weighted by mass,
       ! i.e. the fraction of the cluster mass per unit cluster mass, 1/[m ln(mₘₐₓ/mₘᵢₙ)], to find the mass-weighted mean mass.
       massMeanGlobularCluster=+(self%massMaximumGlobularClusters    -self%massMinimumGlobularClusters) &
            &                  /log(self%massMaximumGlobularClusters/self%massMinimumGlobularClusters)   ! M☉
       ! Scale the velocity dispersions of stars and gas from the maximum of the rotation curve of the disk. Use the curve of its
       ! stars and gas together: with stars alone the dispersions vanish as the stellar mass of a gas-rich disk goes to zero, and
       ! the infall rate per unit globular cluster mass then grows without limit. Gas is left out if its mass is not positive.
       if (disk%massGas() > 0.0d0) then
          massDistributionRotation_ => node%massDistribution(componentType=componentTypeDisk,massType=massTypeBaryonic)
       else
          massDistributionRotation_ => node%massDistribution(componentType=componentTypeDisk,massType=massTypeStellar )
       end if
       velocityDispersionStellar=0.29d0*massDistributionRotation_%velocityRotationCurveMaximum() ! km s⁻¹
       velocityDispersionGas    =0.10d0*velocityDispersionStellar                                ! km s⁻¹
       !![
       <objectDestructor name="massDistributionRotation_"/>
       !!]
       ! Average the infall rate per unit cluster mass over the stars of the disk outside the capture radius.
       velocityVirial           =   self%darkMatterHaloScale_%velocityVirial(node) ! km s⁻¹
       massDistributionStellar_ =>  node%massDistribution(componentType=componentTypeDisk,massType=massTypeStellar)
       massDistributionGaseous_ =>  node%massDistribution(componentType=componentTypeDisk,massType=massTypeGaseous)
       integrator_              =   integrator           (radialIntegrand,toleranceRelative=1.0d-3,hasSingularities=.true.)
       integralRadius           =  +integrator_%integrate(radiusInner,radiusOuter) & ! km s⁻¹ Mpc⁻¹
            &                      *kilo                                           &
            &                      /megaParsec                                     & ! s⁻¹
            &                      *gigayear                                       & ! Gyr⁻¹
            &                      /massStellar                                      ! Gyr⁻¹ M☉⁻¹
       !![
       <objectDestructor name="massDistributionStellar_"/>
       <objectDestructor name="massDistributionGaseous_"/>
       !!]
       rate=+massGlobularClusterDisk & ! M☉
            & *massMeanGlobularCluster & ! M☉
            & *integralRadius            ! Gyr⁻¹ M☉⁻¹
    end select
    return

  contains

    double precision function radialIntegrand(radius)
      !!{RST
      Integrand over radius: the stellar mass of the disk per unit radius, times the infall rate per unit cluster mass at that
      radius.
      !!}
      use :: Coordinates                     , only : coordinateCylindrical         , assignment(=)
      use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
      use :: Numerical_Constants_Math        , only : Pi
      implicit none
      double precision                       , intent(in   ) :: radius
      type            (coordinateCylindrical)                :: coordinates
      double precision                                       :: surfaceDensityStellar, surfaceDensityGas

      coordinates          =[radius,0.0d0,0.0d0]
      surfaceDensityStellar=massDistributionStellar_%surfaceDensity(coordinates) ! M☉ Mpc⁻²
      surfaceDensityGas    =massDistributionGaseous_%surfaceDensity(coordinates) ! M☉ Mpc⁻²
      radialIntegrand      =+2.0d0                                                &
           &                *Pi                                                   &
           &                *radius                                               &
           &                *surfaceDensityStellar                                & ! M☉ Mpc⁻¹
           &                *gravitationalConstant_internal**2                    & ! Mpc² (km s⁻¹)⁴ M☉⁻²
           &                /velocityVirial                                       & ! (km s⁻¹)⁻¹
           &                /radius                                               & ! Mpc⁻¹
           &                *(                                                    &
           &                  +surfaceDensityStellar/velocityDispersionStellar**2 &
           &                  +surfaceDensityGas    /velocityDispersionGas    **2 &
           &                 )                                                      ! M☉ Mpc⁻² (km s⁻¹)⁻²
      return
    end function radialIntegrand

  end function globularClusterInfallDisksAntonini2015Rate
