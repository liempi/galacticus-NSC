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
  Implementation of the rate of tidal dissolution of globular clusters in galactic spheroids of :cite:t:`antonini_coevolution_2015`.
  !!}

  use :: Dark_Matter_Halo_Scales, only : darkMatterHaloScaleClass

  !![
  <globularClusterDissolutionRateSpheroids name="globularClusterDissolutionRateSpheroidsAntonini2015" docformat="rst">
   <description>
   A globular cluster dissolution rate in galactic spheroids following the model of :cite:t:`antonini_coevolution_2015`. A
   cluster of mass :math:`m` at radius :math:`r` is dissolved by tides on a timescale (their equations 11 and 12)

   .. math::

      t_\mathrm{tid}(m,r) = 10\,\mathrm{Gyr} \left(\frac{m}{2\times 10^5\,\mathrm{M}_\odot}\right)^{2/3} P(r), \quad P(r) = 41.4 \left(\frac{r}{\mathrm{kpc}}\right) \left(\frac{V_\mathrm{vir}}{\mathrm{km\,s}^{-1}}\right)^{-1},

   where :math:`V_\mathrm{vir}` is the virial velocity of the halo. Clusters are distributed in radius like the stars of the
   spheroid, and in mass as :math:`\mathrm{d}N/\mathrm{d}m \propto m^{-2}` between
   :math:`m_\mathrm{min}=`\ ``[massMinimumGlobularClusters]`` and :math:`m_\mathrm{max}=`\ ``[massMaximumGlobularClusters]``. The
   mass in clusters, :math:`M_\mathrm{gc}`, is then lost at a rate

   .. math::

      \dot{M}_\mathrm{gc} = M_\mathrm{gc} \int_{m_\mathrm{min}}^{m_\mathrm{max}} \frac{\mathrm{d}m}{m \ln(m_\mathrm{max}/m_\mathrm{min})} \int_0^{10 r_\mathrm{s}} \frac{\rho_\star(r)}{M_\star} \frac{4 \pi r^2\,\mathrm{d}r}{t_\mathrm{tid}(m,r)},

   where :math:`\rho_\star(r)` and :math:`M_\star` are the density and mass of stars in the spheroid, and :math:`r_\mathrm{s}` is
   its radius. Clusters are weighted by their mass, :math:`m\,\mathrm{d}N/\mathrm{d}m`, so that this is the rate at which cluster
   mass is lost. (Equation 10 of :cite:t:`antonini_coevolution_2015` weights clusters by number instead, which counts each one as
   having the mean cluster mass.) The integral over mass is evaluated analytically.
   </description>
  </globularClusterDissolutionRateSpheroids>
  !!]
  type, extends(globularClusterDissolutionRateSpheroidsClass) :: globularClusterDissolutionRateSpheroidsAntonini2015
     !!{RST
     Implementation of the :cite:t:`antonini_coevolution_2015` rate of tidal dissolution of globular clusters in galactic
     spheroids.
     !!}
     private
     class           (darkMatterHaloScaleClass), pointer :: darkMatterHaloScale_                 => null()
     double precision                                    :: massMinimumGlobularClusters                   , massMaximumGlobularClusters
     integer                                             :: globularClusterStellarMassSpheroidID
   contains
     final     ::         globularClusterDissolutionSpheroidsAntonini2015Destructor
     procedure :: rate => globularClusterDissolutionSpheroidsAntonini2015Rate
  end type globularClusterDissolutionRateSpheroidsAntonini2015

  interface globularClusterDissolutionRateSpheroidsAntonini2015
     !!{RST
     Constructors for the :galacticus-class:`globularClusterDissolutionRateSpheroidsAntonini2015` globular cluster dissolution rate
     in spheroids class.
     !!}
     module procedure globularClusterDssltnSpheAntonini2015ConstructorParameters
     module procedure globularClusterDssltnSpheAntonini2015ConstructorInternal
  end interface globularClusterDissolutionRateSpheroidsAntonini2015

contains

  function globularClusterDssltnSpheAntonini2015ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`globularClusterDissolutionRateSpheroidsAntonini2015` globular cluster dissolution rate
    in spheroids class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (globularClusterDissolutionRateSpheroidsAntonini2015)                :: self
    type            (inputParameters                                    ), intent(inout) :: parameters
    class           (darkMatterHaloScaleClass                           ), pointer       :: darkMatterHaloScale_
    double precision                                                                     :: massMinimumGlobularClusters, massMaximumGlobularClusters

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
    self=globularClusterDissolutionRateSpheroidsAntonini2015(massMinimumGlobularClusters,massMaximumGlobularClusters,darkMatterHaloScale_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"/>
    !!]
    return
  end function globularClusterDssltnSpheAntonini2015ConstructorParameters

  function globularClusterDssltnSpheAntonini2015ConstructorInternal(massMinimumGlobularClusters,massMaximumGlobularClusters,darkMatterHaloScale_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`globularClusterDissolutionRateSpheroidsAntonini2015` globular cluster
    dissolution rate in spheroids class.
    !!}
    implicit none
    type            (globularClusterDissolutionRateSpheroidsAntonini2015)                        :: self
    double precision                                                     , intent(in   )         :: massMinimumGlobularClusters, massMaximumGlobularClusters
    class           (darkMatterHaloScaleClass                           ), intent(in   ), target :: darkMatterHaloScale_

    !![
    <constructorAssign variables="massMinimumGlobularClusters, massMaximumGlobularClusters, *darkMatterHaloScale_"/>
    <addMetaProperty component="spheroid" name="globularClusterStellarMassSpheroid" id="self%globularClusterStellarMassSpheroidID" isEvolvable="yes" isCreator="no"/>
    !!]
    return
  end function globularClusterDssltnSpheAntonini2015ConstructorInternal

  subroutine globularClusterDissolutionSpheroidsAntonini2015Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`globularClusterDissolutionRateSpheroidsAntonini2015` globular cluster dissolution rate
    in spheroids class.
    !!}
    implicit none
    type(globularClusterDissolutionRateSpheroidsAntonini2015), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_"/>
    !!]
    return
  end subroutine globularClusterDissolutionSpheroidsAntonini2015Destructor

  double precision function globularClusterDissolutionSpheroidsAntonini2015Rate(self,node) result(rate)
    !!{RST
    Returns the rate (in :math:`\mathrm{M}_\odot\,\mathrm{Gyr}^{-1}`) at which the globular clusters in the spheroid of ``node``
    lose mass by tidal dissolution.
    !!}
    use :: Galactic_Structure_Options, only : componentTypeSpheroid, massTypeStellar
    use :: Galacticus_Nodes          , only : nodeComponentSpheroid, nodeComponentSpheroidStandard, treeNode
    use :: Mass_Distributions        , only : massDistributionClass
    use :: Numerical_Integration     , only : integrator
    implicit none
    class           (globularClusterDissolutionRateSpheroidsAntonini2015), intent(inout), target  :: self
    type            (treeNode                                           ), intent(inout), target  :: node
    class           (massDistributionClass                              ), pointer                :: massDistributionStellar_
    class           (nodeComponentSpheroid                              ), pointer                :: spheroid
    double precision                                                     , parameter              :: radiusInnerDimensionless         =1.0d-13, radiusOuterDimensionless=10.0d0
    double precision                                                     , parameter              :: timescaleDissolutionNormalization=10.0d0 ! Gyr
    double precision                                                     , parameter              :: massGlobularClusterNormalization =2.0d5  ! M☉
    double precision                                                     , parameter              :: periodRotationNormalization      =41.4d0
    double precision                                                     , parameter              :: radiusNormalization              =1.0d-3 ! Mpc
    double precision                                                                              :: massStellar                              , radiusSpheroid             , &
         &                                                                                           massGlobularClusterSpheroid              , velocityVirial             , &
         &                                                                                           integralMass                             , integralRadius
    type            (integrator                                         )                         :: integrator_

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
       ! Average the mass dependence of the dissolution rate, (m/2×10⁵M☉)^{-2/3}, over the cluster mass function weighted by mass,
       ! i.e. the fraction of the cluster mass per unit cluster mass, 1/[m ln(mₘₐₓ/mₘᵢₙ)]. The integral of m^{-5/3} is analytic.
       integralMass  =+1.5d0                                                                  &
            &         *(                                                                      &
            &           +self%massMinimumGlobularClusters**(-2.0d0/3.0d0)                     &
            &           -self%massMaximumGlobularClusters**(-2.0d0/3.0d0)                     &
            &          )                                                                      &
            &         /log(self%massMaximumGlobularClusters/self%massMinimumGlobularClusters) &
            &         *massGlobularClusterNormalization**(2.0d0/3.0d0)
       ! Average the radial dependence of the dissolution rate, (r/kpc)⁻¹, over the stars of the spheroid.
       massDistributionStellar_ =>  node%massDistribution(componentType=componentTypeSpheroid,massType=massTypeStellar)
       integrator_              =   integrator           (radialIntegrand,toleranceRelative=1.0d-3,hasSingularities=.true.)
       integralRadius           =  +integrator_%integrate(radiusSpheroid*radiusInnerDimensionless,radiusSpheroid*radiusOuterDimensionless) &
            &                      /massStellar
       !![
       <objectDestructor name="massDistributionStellar_"/>
       !!]
       ! Evaluate the rate. The virial velocity of the halo enters through the factor P(r) of the dissolution timescale.
       velocityVirial=self%darkMatterHaloScale_%velocityVirial(node) ! km s⁻¹
       rate          =+massGlobularClusterSpheroid       & ! M☉
            &         *integralMass                      &
            &         *integralRadius                    &
            &         *velocityVirial                    &
            &         /periodRotationNormalization       &
            &         /timescaleDissolutionNormalization   ! Gyr⁻¹
    end select
    return

  contains

    double precision function radialIntegrand(radius)
      !!{RST
      Integrand over radius: the stellar mass of the spheroid per unit radius, weighted by :math:`(r/\mathrm{kpc})^{-1}`.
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
           &          /(radius/radiusNormalization)
      return
    end function radialIntegrand

  end function globularClusterDissolutionSpheroidsAntonini2015Rate
