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
  Implementation of the rate of infall of globular clusters to the center of galactic spheroids by dynamical friction of
  :cite:t:`antonini_coevolution_2015`.
  !!}

  use :: Dark_Matter_Halo_Scales, only : darkMatterHaloScaleClass

  !![
  <globularClusterInfallRateSpheroids name="globularClusterInfallRateSpheroidsAntonini2015" docformat="rst">
   <description>
   A rate of infall of globular clusters to the center of galactic spheroids by dynamical friction, following the model of
   :cite:t:`antonini_coevolution_2015`. A cluster of mass :math:`m` at radius :math:`r` falls in on a timescale (their equation
   17)

   .. math::

      t_\mathrm{df}(m,r) = 15\,\mathrm{Gyr} \left(\frac{6}{\ln\Lambda}\right) \left(\frac{r}{5\,\mathrm{kpc}}\right)^2 \left(\frac{\sigma}{100\,\mathrm{km\,s}^{-1}}\right) \left(\frac{10^7\,\mathrm{M}_\odot}{m}\right),

   with :math:`\ln\Lambda=6`. The velocity dispersion of the spheroid is :math:`\sigma = 0.65 V_\mathrm{vir}`, where
   :math:`V_\mathrm{vir}` is the virial velocity of the halo. Clusters are distributed in radius like the stars of the spheroid,
   and in mass as :math:`\mathrm{d}N/\mathrm{d}m \propto m^{-2}` between :math:`m_\mathrm{min}=`\ ``[massMinimumGlobularClusters]``
   and :math:`m_\mathrm{max}=`\ ``[massMaximumGlobularClusters]``. The mass in clusters, :math:`M_\mathrm{gc}`, then falls in at a
   rate

   .. math::

      \dot{M}_\mathrm{gc} = M_\mathrm{gc} \int_{m_\mathrm{min}}^{m_\mathrm{max}} \frac{\mathrm{d}m}{m \ln(m_\mathrm{max}/m_\mathrm{min})} \int_{r_\mathrm{cap}}^{10 r_\mathrm{s}} \frac{\rho_\star(r)}{M_\star} \frac{4 \pi r^2\,\mathrm{d}r}{t_\mathrm{df}(m,r)},

   where :math:`\rho_\star(r)` and :math:`M_\star` are the density and mass of stars in the spheroid, and :math:`r_\mathrm{s}` is
   its radius. Clusters are weighted by their mass, :math:`m\,\mathrm{d}N/\mathrm{d}m`, so that this is the rate at which cluster
   mass falls in. (Equation 16 of :cite:t:`antonini_coevolution_2015` weights clusters by number instead, which counts each one as
   having the mean cluster mass.) The integral over mass is evaluated analytically.

   Clusters that come within the capture radius, :math:`r_\mathrm{cap}`, join the nuclear star cluster. This is the radius of
   influence of the nuclear star cluster: the radius of the sphere within which the stars and gas of the disk and spheroid have
   the same mass as the nuclear star cluster (stars and gas), so that inside it the nuclear star cluster dominates the gravity of
   the galaxy. Dark matter and any central black hole are ignored. The capture radius is no less than 15 pc, and takes that value
   while there is no nuclear star cluster. :cite:t:`antonini_coevolution_2015` instead stop clusters at the edge of the nuclear
   star cluster, five times its half-mass radius, and 15 pc is the smallest edge in their model (their equation 25). If the
   nuclear star cluster outweighs the disk and spheroid out to :math:`10 r_\mathrm{s}`, no clusters fall in. For a density
   profile with a central cusp, such as that of :cite:t:`hernquist_analytical_1990`, the integral over radius diverges
   logarithmically at small radii, so its value depends on the capture radius.
   </description>
  </globularClusterInfallRateSpheroids>
  !!]
  type, extends(globularClusterInfallRateSpheroidsClass) :: globularClusterInfallRateSpheroidsAntonini2015
     !!{RST
     Implementation of the :cite:t:`antonini_coevolution_2015` rate of infall of globular clusters to the center of galactic
     spheroids.
     !!}
     private
     class           (darkMatterHaloScaleClass), pointer :: darkMatterHaloScale_                 => null()
     double precision                                    :: massMinimumGlobularClusters                   , massMaximumGlobularClusters
     integer                                             :: globularClusterStellarMassSpheroidID
   contains
     final     ::         globularClusterInfallSpheroidsAntonini2015Destructor
     procedure :: rate => globularClusterInfallSpheroidsAntonini2015Rate
  end type globularClusterInfallRateSpheroidsAntonini2015

  interface globularClusterInfallRateSpheroidsAntonini2015
     !!{RST
     Constructors for the :galacticus-class:`globularClusterInfallRateSpheroidsAntonini2015` globular cluster infall rate in
     spheroids class.
     !!}
     module procedure globularClusterInfallSpheAntonini2015ConstructorParameters
     module procedure globularClusterInfallSpheAntonini2015ConstructorInternal
  end interface globularClusterInfallRateSpheroidsAntonini2015

contains

  function globularClusterInfallSpheAntonini2015ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`globularClusterInfallRateSpheroidsAntonini2015` globular cluster infall rate in
    spheroids class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (globularClusterInfallRateSpheroidsAntonini2015)                :: self
    type            (inputParameters                               ), intent(inout) :: parameters
    class           (darkMatterHaloScaleClass                      ), pointer       :: darkMatterHaloScale_
    double precision                                                                :: massMinimumGlobularClusters, massMaximumGlobularClusters

    !![
    <inputParameter>
      <name>massMinimumGlobularClusters</name>
      <defaultValue>1.0d2</defaultValue>
      <description>Minimum mass of the globular clusters in the spheroid component.</description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter>
      <name>massMaximumGlobularClusters</name>
      <defaultValue>1.0d7</defaultValue>
      <description>Maximum mass of the globular clusters in the spheroid component.</description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="darkMatterHaloScale" name="darkMatterHaloScale_" source="parameters"/>
    !!]
    self=globularClusterInfallRateSpheroidsAntonini2015(massMinimumGlobularClusters,massMaximumGlobularClusters,darkMatterHaloScale_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"/>
    !!]
    return
  end function globularClusterInfallSpheAntonini2015ConstructorParameters

  function globularClusterInfallSpheAntonini2015ConstructorInternal(massMinimumGlobularClusters,massMaximumGlobularClusters,darkMatterHaloScale_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`globularClusterInfallRateSpheroidsAntonini2015` globular cluster infall rate
    in spheroids class.
    !!}
    implicit none
    type            (globularClusterInfallRateSpheroidsAntonini2015)                        :: self
    double precision                                                , intent(in   )         :: massMinimumGlobularClusters, massMaximumGlobularClusters
    class           (darkMatterHaloScaleClass                      ), intent(in   ), target :: darkMatterHaloScale_

    !![
    <constructorAssign variables="massMinimumGlobularClusters, massMaximumGlobularClusters, *darkMatterHaloScale_"/>
    <addMetaProperty component="spheroid" name="globularClusterStellarMassSpheroid" id="self%globularClusterStellarMassSpheroidID" isEvolvable="yes" isCreator="no"/>
    !!]
    return
  end function globularClusterInfallSpheAntonini2015ConstructorInternal

  subroutine globularClusterInfallSpheroidsAntonini2015Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`globularClusterInfallRateSpheroidsAntonini2015` globular cluster infall rate in
    spheroids class.
    !!}
    implicit none
    type(globularClusterInfallRateSpheroidsAntonini2015), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_"/>
    !!]
    return
  end subroutine globularClusterInfallSpheroidsAntonini2015Destructor

  double precision function globularClusterInfallSpheroidsAntonini2015Rate(self,node) result(rate)
    !!{RST
    Returns the rate (in :math:`\mathrm{M}_\odot\,\mathrm{Gyr}^{-1}`) at which the globular clusters in the spheroid of ``node``
    fall in to the nuclear star cluster by dynamical friction.
    !!}
    use :: Galactic_Structure_Options          , only : componentTypeSpheroid                , massTypeStellar
    use :: Galacticus_Nodes                    , only : nodeComponentSpheroid                , nodeComponentSpheroidStandard, treeNode
    use :: Mass_Distributions                  , only : massDistributionClass
    use :: Nuclear_Star_Cluster_Radii_Influence, only : Nuclear_Star_Cluster_Radius_Influence
    use :: Numerical_Integration               , only : integrator
    implicit none
    class           (globularClusterInfallRateSpheroidsAntonini2015), intent(inout), target  :: self
    type            (treeNode                                      ), intent(inout), target  :: node
    class           (massDistributionClass                         ), pointer                :: massDistributionStellar_
    class           (nodeComponentSpheroid                         ), pointer                :: spheroid
    double precision                                                , parameter              :: radiusOuterDimensionless               = 10.0d0
    double precision                                                , parameter              :: timescaleDynamicalFrictionNormalization= 15.0d0  ! Gyr
    double precision                                                , parameter              :: massGlobularClusterNormalization       =  1.0d7  ! M☉
    double precision                                                , parameter              :: radiusNormalization                    =  5.0d-3 ! Mpc
    double precision                                                , parameter              :: velocityDispersionNormalization        =100.0d0  ! km s⁻¹
    double precision                                                , parameter              :: ratioVelocityDispersionVirial          =  0.65d0
    double precision                                                                         :: massStellar                                    , radiusSpheroid             , &
         &                                                                                      massGlobularClusterSpheroid                    , velocityDispersion         , &
         &                                                                                      radiusInner                                    , radiusOuter                , &
         &                                                                                      massMeanGlobularCluster                        , integralRadius
    type            (integrator                                    )                         :: integrator_

    rate     =  0.0d0
    spheroid => node%spheroid()
    select type (spheroid)
    class is (nodeComponentSpheroidStandard)
       ! Check that the spheroid is physical.
       massStellar   =spheroid%massStellar()
       radiusSpheroid=spheroid%radius     ()
       if (massStellar <= 0.0d0 .or. radiusSpheroid <= 0.0d0) return
       massGlobularClusterSpheroid=spheroid%floatRank0MetaPropertyGet(self%globularClusterStellarMassSpheroidID) ! M☉
       if (massGlobularClusterSpheroid <= 0.0d0) return
       ! Clusters that come within the capture radius, inside which the nuclear star cluster dominates the mass of the galaxy, join
       ! the nuclear star cluster, so integrate from there outward. If the nuclear star cluster dominates out to the outer radius, no
       ! clusters fall in.
       radiusOuter=+radiusOuterDimensionless &
            &      *radiusSpheroid
       radiusInner=Nuclear_Star_Cluster_Radius_Influence(node,radiusOuter)
       if (radiusInner >= radiusOuter) return
       ! The infall rate of a cluster is proportional to its mass, m. Average m over the cluster mass function weighted by mass,
       ! i.e. the fraction of the cluster mass per unit cluster mass, 1/[m ln(mₘₐₓ/mₘᵢₙ)], to find the mass-weighted mean mass.
       massMeanGlobularCluster=+(self%massMaximumGlobularClusters    -self%massMinimumGlobularClusters) &
            &                  /log(self%massMaximumGlobularClusters/self%massMinimumGlobularClusters)   ! M☉
       ! Find the velocity dispersion of the spheroid from the virial velocity of the halo.
       velocityDispersion=+ratioVelocityDispersionVirial                  &
            &             *self%darkMatterHaloScale_%velocityVirial(node)   ! km s⁻¹
       ! Average the radial dependence of the infall rate, (r/5 kpc)⁻², over the stars of the spheroid outside the capture radius.
       massDistributionStellar_ =>  node%massDistribution(componentType=componentTypeSpheroid,massType=massTypeStellar)
       integrator_              =   integrator           (radialIntegrand,toleranceRelative=1.0d-3,hasSingularities=.true.)
       integralRadius           =  +integrator_%integrate(radiusInner,radiusOuter) &
            &                      /massStellar
       !![
       <objectDestructor name="massDistributionStellar_"/>
       !!]
       rate=+massGlobularClusterSpheroid                          & ! M☉
            & *massMeanGlobularCluster                            &
            & /massGlobularClusterNormalization                   &
            & *integralRadius                                     &
            & /(velocityDispersion/velocityDispersionNormalization) &
            & /timescaleDynamicalFrictionNormalization              ! Gyr⁻¹
    end select
    return

  contains

    double precision function radialIntegrand(radius)
      !!{RST
      Integrand over radius: the stellar mass of the spheroid per unit radius, weighted by :math:`(r/5\,\mathrm{kpc})^{-2}`.
      !!}
      use :: Coordinates             , only : coordinateSpherical, assignment(=)
      use :: Numerical_Constants_Math, only : Pi
      implicit none
      double precision                     , intent(in   ) :: radius
      type            (coordinateSpherical)                :: coordinates

      coordinates    = [radius,0.0d0,0.0d0]
      radialIntegrand=+4.0d0                                         &
           &          *Pi                                            &
           &          *radius**2                                     &
           &          *massDistributionStellar_%density(coordinates) & ! M☉ Mpc⁻³
           &          /(radius/radiusNormalization)**2
      return
    end function radialIntegrand

  end function globularClusterInfallSpheroidsAntonini2015Rate
