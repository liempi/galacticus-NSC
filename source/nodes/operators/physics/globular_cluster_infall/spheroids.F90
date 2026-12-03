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
  Implements a node operator class that moves globular clusters which fall in to the center of a spheroid to the nuclear star
  cluster.
  !!}

  use :: Globular_Cluster_Infall_Rates_Spheroids, only : globularClusterInfallRateSpheroidsClass

  !![
  <nodeOperator name="nodeOperatorglobularClusterInfallSpheroids" docformat="rst">
   <description>
   A node operator class that removes the globular clusters which fall in to the center of a spheroid by dynamical friction, at
   the rate given by ``[globularClusterInfallRateSpheroids]``. A fraction ``[fraction]`` of the mass that falls in reaches the
   nuclear star cluster, along with its share of the stellar abundances and histories of the spheroid. The rest is stripped from
   the clusters on their way in, and stays in the spheroid as field stars. This fraction is :math:`\mathcal{F}` in equation 21 of
   :cite:t:`antonini_coevolution_2015`. A nuclear star cluster is created if none exists.
   </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorglobularClusterInfallSpheroids
     !!{RST
     A node operator class that moves globular clusters which fall in to the center of a spheroid to the nuclear star cluster.
     !!}
     private
     class  (globularClusterInfallRateSpheroidsClass), pointer :: globularClusterInfallRateSpheroids_ => null()
     integer                                                   :: globularClusterStellarMassSpheroidID
     double precision                                          :: fraction
   contains
     final     ::                          globularClusterInfallSpheroidsDestructor
     procedure :: differentialEvolution => globularClusterInfallSpheroidDifferentialEvolution
  end type nodeOperatorglobularClusterInfallSpheroids

  interface nodeOperatorglobularClusterInfallSpheroids
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorglobularClusterInfallSpheroids` node operator class.
     !!}
     module procedure globularClusterInfallSpheroidsConstructorParameters
     module procedure globularClusterInfallSpheroidsConstructorInternal
  end interface nodeOperatorglobularClusterInfallSpheroids

contains

  function globularClusterInfallSpheroidsConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorglobularClusterInfallSpheroids` node operator class which takes a parameter
    set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type (nodeOperatorglobularClusterInfallSpheroids)                :: self
    type (inputParameters                           ), intent(inout) :: parameters
    class(globularClusterInfallRateSpheroidsClass   ), pointer       :: globularClusterInfallRateSpheroids_
    double precision                                                 :: fraction

    !![
    <inputParameter>
      <name>fraction</name>
      <defaultValue>0.5d0</defaultValue>
      <source>parameters</source>
      <description>Fraction of the mass of infalling globular clusters that reaches the nuclear star cluster. The rest is stripped from the clusters on their way in, and stays in the spheroid as field stars.</description>
    </inputParameter>
    <objectBuilder class="globularClusterInfallRateSpheroids" name="globularClusterInfallRateSpheroids_" source="parameters"/>
    !!]
    self=nodeOperatorglobularClusterInfallSpheroids(fraction,globularClusterInfallRateSpheroids_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="globularClusterInfallRateSpheroids_"/>
    !!]
    return
  end function globularClusterInfallSpheroidsConstructorParameters

  function globularClusterInfallSpheroidsConstructorInternal(fraction,globularClusterInfallRateSpheroids_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorglobularClusterInfallSpheroids` node operator class.
    !!}
    implicit none
    type (nodeOperatorglobularClusterInfallSpheroids)                        :: self
    class(globularClusterInfallRateSpheroidsClass   ), intent(in   ), target :: globularClusterInfallRateSpheroids_
    double precision                                 , intent(in   )         :: fraction
    !![
    <constructorAssign variables="fraction,*globularClusterInfallRateSpheroids_"/>
    !!]
    !![
    <addMetaProperty component="spheroid" name="globularClusterStellarMassSpheroid" id="self%globularClusterStellarMassSpheroidID" isEvolvable="yes" isCreator="no"/>
    !!]
    return
  end function globularClusterInfallSpheroidsConstructorInternal

  subroutine globularClusterInfallSpheroidsDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorglobularClusterInfallSpheroids` node operator class.
    !!}
    implicit none
    type(nodeOperatorglobularClusterInfallSpheroids), intent(inout) :: self

    !![
    <objectDestructor name="self%globularClusterInfallRateSpheroids_"/>
    !!]
    return
  end subroutine globularClusterInfallSpheroidsDestructor

  subroutine globularClusterInfallSpheroidDifferentialEvolution(self,node,interrupt,functionInterrupt,propertyType)
    !!{RST
    Move the globular clusters which fall in to the center of the spheroid to the nuclear star cluster.
    !!}
    use :: Galacticus_Nodes    , only : propertyInactive, propertyTypeActive      , propertyEvaluate, nodeComponentSpheroid, &
            &                           nodeComponentNSC, nodeComponentNSCStandard
    use :: Abundances_Structure, only : operator(*)     , abundances              , zeroAbundances  , max
    use :: Histories           , only : operator(*)     , history
    implicit none
    class           (nodeOperatorglobularClusterInfallSpheroids), intent(inout), target  :: self
    type            (treeNode                                  ), intent(inout), target  :: node
    logical                                                     , intent(inout)          :: interrupt
    procedure       (interruptTask                             ), intent(inout), pointer :: functionInterrupt
    integer                                                     , intent(in   )          :: propertyType
    class           (nodeComponentSpheroid                     )               , pointer :: spheroid
    class           (nodeComponentNSC                          )               , pointer :: nuclearStarCluster
    type            (abundances                                ), save                   :: stellarAbundancesRates
    !$omp threadprivate(stellarAbundancesRates)
    type            (history                                   )                         :: historyTransferRate
    double precision                                                                     :: rateGlobularClusterInfall, rateNuclearStarClusterGrowth, &
         &                                                                                  fractionTransferRate
    ! Check for a realistic spheroid, return immediately if spheroid is unphysical.
    spheroid => node%spheroid()
    if     (         spheroid%angularMomentum() <= 0.0d0 &
         &       .or.spheroid%radius         () <= 0.0d0 &
         &       .or.spheroid%massGas        () <  0.0d0 &
         &       .or.spheroid%massStellar    () <= 0.0d0 &
         & ) return
    if (propertyInactive(propertyType)) return
    ! Find the rate at which globular clusters fall in. All of them leave the cluster population, but only the fraction [fraction]
    ! of their mass reaches the nuclear star cluster (equation 21 of Antonini, Barausse & Silk 2015). The rest is stripped from the
    ! clusters on their way in, and stays in the spheroid as field stars. Since cluster mass is counted in the stellar mass of the
    ! spheroid, only the stars that reach the nuclear star cluster leave the spheroid.
    rateGlobularClusterInfall=self%globularClusterInfallRateSpheroids_%rate(node)
    if (rateGlobularClusterInfall <= 0.0d0) return
    rateNuclearStarClusterGrowth=+self%fraction                &
         &                       *rateGlobularClusterInfall
    ! Get the nuclear star cluster component.
    nuclearStarCluster => node%NSC()
    select type (nuclearStarCluster)
    type is (nodeComponentNSC)
       ! Generic type, so there is no nuclear star cluster yet. If any stars are to reach it, interrupt and create one.
       if (rateNuclearStarClusterGrowth > 0.0d0) then
          interrupt         =  .true.
          functionInterrupt => nuclearStarClusterCreate
          return
       end if
    end select
    ! Remove the infalling clusters from the part of the stellar mass of the spheroid that is in clusters.
    call spheroid%floatRank0MetaPropertyRate(self%globularClusterStellarMassSpheroidID,-rateGlobularClusterInfall)
    if (rateNuclearStarClusterGrowth <= 0.0d0) return
    ! Move the stars that reach the center from the spheroid to the nuclear star cluster.
    call           spheroid%massStellarRate(-rateNuclearStarClusterGrowth)
    call nuclearStarCluster%massStellarRate(+rateNuclearStarClusterGrowth)
    ! Clusters are assumed to share the stellar abundances and histories of the spheroid. Move the share of these carried by the
    ! stars that reach the center, i.e. the fraction of the stellar mass of the spheroid which reaches the nuclear star cluster per
    ! unit time.
    fractionTransferRate=+rateNuclearStarClusterGrowth &
         &               /spheroid%massStellar()
    stellarAbundancesRates=max(zeroAbundances,spheroid%abundancesStellar())*fractionTransferRate
    call           spheroid%abundancesStellarRate(-stellarAbundancesRates,interrupt,functionInterrupt)
    call nuclearStarCluster%abundancesStellarRate(+stellarAbundancesRates,interrupt,functionInterrupt)
    ! Stellar properties history.
    historyTransferRate=spheroid%stellarPropertiesHistory()
    if (historyTransferRate%exists()) then
       historyTransferRate=historyTransferRate*fractionTransferRate
       call           spheroid%stellarPropertiesHistoryRate(-historyTransferRate                            )
       call nuclearStarCluster%stellarPropertiesHistoryRate(+historyTransferRate,interrupt,functionInterrupt)
    end if
    call historyTransferRate%destroy()
    ! Star formation history.
    historyTransferRate=spheroid%starFormationHistory()
    if (historyTransferRate%exists()) then
       historyTransferRate=historyTransferRate*fractionTransferRate
       call           spheroid%starFormationHistoryRate(-historyTransferRate                            )
       call nuclearStarCluster%starFormationHistoryRate(+historyTransferRate,interrupt,functionInterrupt)
    end if
    call historyTransferRate%destroy()
    return
  end subroutine globularClusterInfallSpheroidDifferentialEvolution

  subroutine nuclearStarClusterCreate(node,timeEnd)
    !!{RST
    Creates the nuclear star cluster via interrupt.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentNSC, treeNode
    implicit none
    type             (treeNode        ), intent(inout), target  :: node
    double precision                   , intent(in   ), optional:: timeEnd
    class            (nodeComponentNSC),                pointer :: nuclearStarCluster
    !$GLC attributes unused :: timeEnd

    nuclearStarCluster => node%NSC(autoCreate=.true.)
    return
  end subroutine nuclearStarClusterCreate
