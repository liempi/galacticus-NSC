!! Copyright 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018,
!!           2019, 2020, 2021, 2022, 2023, 2024, 2025, 2026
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
  Implements a node operator class that moves the globular clusters of a disk to the spheroid along with the stars moved there by
  bar instabilities.
  !!}

  use :: Galactic_Dynamics_Bar_Instabilities, only : galacticDynamicsBarInstabilityClass

  !![
  <nodeOperator name="nodeOperatorGlobularClusterBarInstability" docformat="rst">
   <description>
   A node operator class that moves the globular clusters of a disk to the spheroid when the disk is bar unstable. Globular
   clusters are counted in the stellar mass of their component, so they move at the same fractional rate as the stars moved by
   the :galacticus-class:`nodeOperatorBarInstability` operator. Use the two operators together, with a single
   ``galacticDynamicsBarInstability`` shared by both (for example, defined at the top level of the parameter file), so that
   clusters and stars move together. The cluster masses that it moves are created by the ``globularClusterFormationDisks`` and
   ``globularClusterFormationSpheroids`` node operators, so both of those must also be used.
   </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorGlobularClusterBarInstability
     !!{RST
     A node operator class that moves the globular clusters of a disk to the spheroid during bar instabilities.
     !!}
     private
     class  (galacticDynamicsBarInstabilityClass), pointer :: galacticDynamicsBarInstability_      => null()
     integer                                               :: globularClusterStellarMassDiskID              , &
          &                                                   globularClusterStellarMassSpheroidID
   contains
     final     ::                          globularClusterBarInstabilityDestructor
     procedure :: differentialEvolution => globularClusterBarInstabilityDifferentialEvolution
  end type nodeOperatorGlobularClusterBarInstability

  interface nodeOperatorGlobularClusterBarInstability
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorGlobularClusterBarInstability` node operator class.
     !!}
     module procedure globularClusterBarInstabilityConstructorParameters
     module procedure globularClusterBarInstabilityConstructorInternal
  end interface nodeOperatorGlobularClusterBarInstability

contains

  function globularClusterBarInstabilityConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorGlobularClusterBarInstability` node operator class which takes a parameter
    set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type (nodeOperatorGlobularClusterBarInstability)                :: self
    type (inputParameters                          ), intent(inout) :: parameters
    class(galacticDynamicsBarInstabilityClass      ), pointer       :: galacticDynamicsBarInstability_

    !![
    <objectBuilder class="galacticDynamicsBarInstability" name="galacticDynamicsBarInstability_" source="parameters"/>
    !!]
    self=nodeOperatorGlobularClusterBarInstability(galacticDynamicsBarInstability_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="galacticDynamicsBarInstability_"/>
    !!]
    return
  end function globularClusterBarInstabilityConstructorParameters

  function globularClusterBarInstabilityConstructorInternal(galacticDynamicsBarInstability_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorGlobularClusterBarInstability` node operator class.
    !!}
    implicit none
    type (nodeOperatorGlobularClusterBarInstability)                        :: self
    class(galacticDynamicsBarInstabilityClass      ), intent(in   ), target :: galacticDynamicsBarInstability_
    !![
    <constructorAssign variables="*galacticDynamicsBarInstability_"/>
    <addMetaProperty component="disk"     name="globularClusterStellarMassDisk"     id="self%globularClusterStellarMassDiskID"     isEvolvable="yes" isCreator="no"/>
    <addMetaProperty component="spheroid" name="globularClusterStellarMassSpheroid" id="self%globularClusterStellarMassSpheroidID" isEvolvable="yes" isCreator="no"/>
    !!]
    return
  end function globularClusterBarInstabilityConstructorInternal

  subroutine globularClusterBarInstabilityDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorGlobularClusterBarInstability` node operator class.
    !!}
    implicit none
    type(nodeOperatorGlobularClusterBarInstability), intent(inout) :: self

    !![
    <objectDestructor name="self%galacticDynamicsBarInstability_"/>
    !!]
    return
  end subroutine globularClusterBarInstabilityDestructor

  subroutine globularClusterBarInstabilityDifferentialEvolution(self,node,interrupt,functionInterrupt,propertyType)
    !!{RST
    Move the globular clusters of a bar-unstable disk to the spheroid, at the fractional rate at which the bar instability moves
    the stars of the disk.
    !!}
    use :: Galacticus_Nodes, only : propertyInactive, nodeComponentDisk, nodeComponentSpheroid
    implicit none
    class           (nodeOperatorGlobularClusterBarInstability), intent(inout), target  :: self
    type            (treeNode                                 ), intent(inout), target  :: node
    logical                                                    , intent(inout)          :: interrupt
    procedure       (interruptTask                            ), intent(inout), pointer :: functionInterrupt
    integer                                                    , intent(in   )          :: propertyType
    class           (nodeComponentDisk                        ), pointer                :: disk
    class           (nodeComponentSpheroid                    ), pointer                :: spheroid
    double precision                                                                    :: barInstabilityTimescale                , &
         &                                                                                 barInstabilitySpecificTorque           , &
         &                                                                                 fractionAngularMomentumRetainedDisk    , &
         &                                                                                 fractionAngularMomentumRetainedSpheroid, &
         &                                                                                 rateTransfer
    !$GLC attributes unused :: interrupt, functionInterrupt

    ! Do nothing during inactive property solving.
    if (propertyInactive(propertyType)) return
    ! Nothing to move if the disk does not exist.
    disk => node%disk()
    select type (disk)
    type is (nodeComponentDisk)
       return
    end select
    ! Apply the same tests as the bar instability operator, so that clusters move exactly when the stars do.
    if     (     disk%angularMomentum() < 0.0d0 &
         &  .or. disk%radius         () < 0.0d0 &
         &  .or. disk%massGas        () < 0.0d0 &
         & ) return
    if (.not.node%isPhysicallyPlausible) return
    call self%galacticDynamicsBarInstability_%timescale(node,barInstabilityTimescale,barInstabilitySpecificTorque,fractionAngularMomentumRetainedDisk,fractionAngularMomentumRetainedSpheroid)
    ! A negative timescale indicates that the disk is stable.
    if (barInstabilityTimescale < 0.0d0) return
    ! The bar instability operator creates the spheroid if it does not yet exist, so move clusters once it does.
    spheroid => node%spheroid()
    select type (spheroid)
    type is (nodeComponentSpheroid)
       return
    end select
    ! Move the clusters at the same fractional rate as the stars.
    rateTransfer=max(0.0d0,disk%floatRank0MetaPropertyGet(self%globularClusterStellarMassDiskID))/barInstabilityTimescale
    call disk    %floatRank0MetaPropertyRate(self%globularClusterStellarMassDiskID    ,-rateTransfer)
    call spheroid%floatRank0MetaPropertyRate(self%globularClusterStellarMassSpheroidID,+rateTransfer)
    return
  end subroutine globularClusterBarInstabilityDifferentialEvolution
