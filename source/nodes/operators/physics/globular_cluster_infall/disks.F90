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
  Implements a node operator class that moves globular clusters which fall in to the center of a disk to the nuclear star
  cluster.
  !!}

  use :: Globular_Cluster_Infall_Rates_Disks, only : globularClusterInfallRateDisksClass

  !![
  <nodeOperator name="nodeOperatorglobularClusterInfallDisks" docformat="rst">
   <description>
   A node operator class that removes the globular clusters which fall in to the center of a disk by dynamical friction, at the
   rate given by ``[globularClusterInfallRateDisks]``. A fraction ``[fraction]`` of the mass that falls in reaches the nuclear
   star cluster, along with its share of the stellar abundances and histories of the disk. The rest is stripped from the clusters
   on their way in, and stays in the disk as field stars. This fraction is :math:`\mathcal{F}` in equation 21 of
   :cite:t:`antonini_coevolution_2015`. A nuclear star cluster is created if none exists.
   </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorglobularClusterInfallDisks
     !!{RST
     A node operator class that moves globular clusters which fall in to the center of a disk to the nuclear star cluster.
     !!}
     private
     class  (globularClusterInfallRateDisksClass), pointer :: globularClusterInfallRateDisks_ => null()
     integer                                               :: globularClusterStellarMassDiskID
     double precision                                      :: fraction
   contains
     final     ::                                   globularClusterInfallDisksDestructor
     procedure :: differentialEvolutionScales    => globularClusterInfallDisksDifferentialEvolutionScales
     procedure :: differentialEvolution          => globularClusterInfallDisksDifferentialEvolution
  end type nodeOperatorglobularClusterInfallDisks

  interface nodeOperatorglobularClusterInfallDisks
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorglobularClusterInfallDisks` node operator class.
     !!}
     module procedure globularClusterInfallDisksConstructorParameters
     module procedure globularClusterInfallDisksConstructorInternal
  end interface nodeOperatorglobularClusterInfallDisks

contains

  function globularClusterInfallDisksConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorglobularClusterInfallDisks` node operator class which takes a parameter set
    as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type (nodeOperatorglobularClusterInfallDisks)                :: self
    type (inputParameters                       ), intent(inout) :: parameters
    class(globularClusterInfallRateDisksClass   ), pointer       :: globularClusterInfallRateDisks_
    double precision                                             :: fraction

    !![
    <inputParameter>
      <name>fraction</name>
      <defaultValue>0.5d0</defaultValue>
      <source>parameters</source>
      <description>Fraction of the mass of infalling globular clusters that reaches the nuclear star cluster. The rest is stripped from the clusters on their way in, and stays in the disk as field stars.</description>
    </inputParameter>
    <objectBuilder class="globularClusterInfallRateDisks" name="globularClusterInfallRateDisks_" source="parameters"/>
    !!]
    self=nodeOperatorglobularClusterInfallDisks(fraction,globularClusterInfallRateDisks_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="globularClusterInfallRateDisks_"/>
    !!]
    return
  end function globularClusterInfallDisksConstructorParameters

  function globularClusterInfallDisksConstructorInternal(fraction,globularClusterInfallRateDisks_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorglobularClusterInfallDisks` node operator class.
    !!}
    implicit none
    type (nodeOperatorglobularClusterInfallDisks)                        :: self
    class(globularClusterInfallRateDisksClass   ), intent(in   ), target :: globularClusterInfallRateDisks_
    double precision                             , intent(in  )          :: fraction
    !![
    <constructorAssign variables="fraction,*globularClusterInfallRateDisks_"/>
    <addMetaProperty component="disk" name="globularClusterStellarMassDisk" id="self%globularClusterStellarMassDiskID" isEvolvable="yes" isCreator="no"/>
    !!]
    return
  end function globularClusterInfallDisksConstructorInternal

  subroutine globularClusterInfallDisksDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorglobularClusterInfallDisks` node operator class.
    !!}
    implicit none
    type(nodeOperatorglobularClusterInfallDisks), intent(inout) :: self

    !![
    <objectDestructor name="self%globularClusterInfallRateDisks_"/>
    !!]
    return
  end subroutine globularClusterInfallDisksDestructor

  subroutine globularClusterInfallDisksDifferentialEvolutionScales(self,node)
    !!{RST
    Set the absolute ODE solver scale for the mass of globular clusters in the disk.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentDisk
    implicit none
    class           (nodeOperatorglobularClusterInfallDisks), intent(inout) :: self
    type            (treeNode                              ), intent(inout) :: node
    double precision                                        , parameter     :: scaleRelative=+1.0d-6
    class           (nodeComponentDisk                     ), pointer       :: disk

    disk => node%disk()

    select type (disk)
    type is (nodeComponentDisk)
    class default
        call disk%floatRank0MetaPropertyScale(self%globularClusterStellarMassDiskID,max(1.0d0,disk%massStellar()*scaleRelative))
    end select
    return
  end subroutine globularClusterInfallDisksDifferentialEvolutionScales

  subroutine globularClusterInfallDisksDifferentialEvolution(self,node,interrupt,functionInterrupt,propertyType)
    !!{RST
    Move the globular clusters which fall in to the center of the disk to the nuclear star cluster.
    !!}
    use :: Galacticus_Nodes    , only : propertyInactive, propertyTypeActive      , propertyEvaluate, nodeComponentDisk, &
            &                           nodeComponentNSC, nodeComponentNSCStandard
    use :: Abundances_Structure, only : operator(*)     , abundances              , zeroAbundances  , max
    use :: Histories           , only : operator(*)     , history
    implicit none
    class           (nodeOperatorglobularClusterInfallDisks), intent(inout), target  :: self
    type            (treeNode                              ), intent(inout), target  :: node
    logical                                                 , intent(inout)          :: interrupt
    procedure       (interruptTask                         ), intent(inout), pointer :: functionInterrupt
    integer                                                 , intent(in   )          :: propertyType
    class           (nodeComponentDisk                     )               , pointer :: disk
    class           (nodeComponentNSC                      )               , pointer :: nuclearStarCluster
    type            (abundances                            ), save                   :: stellarAbundancesRates
    !$omp threadprivate(stellarAbundancesRates)
    type            (history                               )                         :: historyTransferRate
    double precision                                                                 :: rateGlobularClusterInfall, rateNuclearStarClusterGrowth, &
         &                                                                              fractionTransferRate
    ! Check for a realistic disk, return immediately if disk is unphysical.
    disk => node%disk()
    if     (         disk%angularMomentum() <= 0.0d0 &
         &       .or.disk%radius         () <= 0.0d0 &
         &       .or.disk%massGas        () <  0.0d0 &
         &       .or.disk%massStellar    () <= 0.0d0 &
         & ) return
    ! Globular cluster mass is never marked as inactive, because the infall rate depends on it, and that rate changes active
    ! properties (stellar masses). There is therefore nothing to do during inactive property solving.
    if (propertyInactive(propertyType)) return
    ! Find the rate at which globular clusters fall in. All of them leave the cluster population, but only the fraction [fraction]
    ! of their mass reaches the nuclear star cluster (equation 21 of Antonini, Barausse & Silk 2015). The rest is stripped from the
    ! clusters on their way in, and stays in the disk as field stars. Since cluster mass is counted in the stellar mass of the
    ! disk, only the stars that reach the nuclear star cluster leave the disk.
    rateGlobularClusterInfall=self%globularClusterInfallRateDisks_%rate(node)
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
    ! Remove the infalling clusters from the part of the stellar mass of the disk that is in clusters.
    call disk%floatRank0MetaPropertyRate(self%globularClusterStellarMassDiskID,-rateGlobularClusterInfall)
    if (rateNuclearStarClusterGrowth <= 0.0d0) return
    ! Move the stars that reach the center from the disk to the nuclear star cluster.
    call               disk%massStellarRate(-rateNuclearStarClusterGrowth)
    call nuclearStarCluster%massStellarRate(+rateNuclearStarClusterGrowth)
    ! Clusters are assumed to share the stellar abundances and histories of the disk. Move the share of these carried by the stars
    ! that reach the center, i.e. the fraction of the stellar mass of the disk which reaches the nuclear star cluster per unit time.
    fractionTransferRate=+rateNuclearStarClusterGrowth &
         &               /disk%massStellar()
    stellarAbundancesRates=max(zeroAbundances,disk%abundancesStellar())*fractionTransferRate
    call               disk%abundancesStellarRate(-stellarAbundancesRates,interrupt,functionInterrupt)
    call nuclearStarCluster%abundancesStellarRate(+stellarAbundancesRates,interrupt,functionInterrupt)
    ! Stellar properties history.
    historyTransferRate=disk%stellarPropertiesHistory()
    if (historyTransferRate%exists()) then
       historyTransferRate=historyTransferRate*fractionTransferRate
       call               disk%stellarPropertiesHistoryRate(-historyTransferRate                            )
       call nuclearStarCluster%stellarPropertiesHistoryRate(+historyTransferRate,interrupt,functionInterrupt)
    end if
    call historyTransferRate%destroy()
    ! Star formation history.
    historyTransferRate=disk%starFormationHistory()
    if (historyTransferRate%exists()) then
       historyTransferRate=historyTransferRate*fractionTransferRate
       call               disk%starFormationHistoryRate(-historyTransferRate                            )
       call nuclearStarCluster%starFormationHistoryRate(+historyTransferRate,interrupt,functionInterrupt)
    end if
    call historyTransferRate%destroy()
    return
  end subroutine globularClusterInfallDisksDifferentialEvolution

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
