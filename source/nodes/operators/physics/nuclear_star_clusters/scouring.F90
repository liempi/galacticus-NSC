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

  !+    Contributions to this file made by: Matías Liempi, Claude.

  !!{RST
  Implements a node operator class that removes the stars scoured by merging black hole binaries from the :term:`NSC`.
  !!}

  use :: Black_Hole_Binary_Recoil_Velocities, only : blackHoleBinaryRecoilClass
  use :: Dark_Matter_Halo_Scales            , only : darkMatterHaloScaleClass
  use :: Star_Formation_Histories           , only : starFormationHistoryClass

  !![
  <nodeOperator name="nodeOperatorNuclearStarClusterScouring" docformat="rst">
   <description>
   A node operator class that removes stars from the nuclear star cluster (:term:`NSC`) when two black holes merge, following
   section 2.2.3 of :cite:t:`antonini_coevolution_2015`. While a black hole binary shrinks it ejects stars from the nucleus by
   three-body interactions (scouring), and the recoil of the merged black hole ejects more. At each black hole merger the mass

   .. math::

      M_\mathrm{ej} = M_\mathrm{ej}^\mathrm{insp} + M_\mathrm{ej}^\mathrm{kick}

   is removed from the stars of the :term:`NSC` (from those of both nuclear star clusters, in proportion to their stellar
   masses, when the black holes come from different galaxies), at most all of them, and is moved, with its metals,
   luminosities, angular momentum and histories, to the spheroid of the same galaxy.

   The mass scoured during the inspiral is (equation 34 of :cite:t:`antonini_coevolution_2015`, integrated over the inspiral)

   .. math::

      M_\mathrm{ej}^\mathrm{insp} = S (M_1+M_2) \left[ 0.7 q^{0.2} + 0.5 \max\left(0, \ln \frac{a_\mathrm{h}}{a_\mathrm{gr}}\right) \right],

   where :math:`M_1 \ge M_2` are the masses of the black holes and :math:`q=M_2/M_1`. The binary becomes hard at a semi-major
   axis (their equation 35)

   .. math::

      a_\mathrm{h} = 0.27\,\mathrm{pc}\,(1+q)^{-1} \frac{M_2}{10^7\,\mathrm{M}_\odot} \left(\frac{\sigma}{200\,\mathrm{km\,s}^{-1}}\right)^{-2},

   and the emission of gravitational waves takes over from interactions with stars at (their equation 31)

   .. math::

      a_\mathrm{gr} = 1.65\times 10^{-2}\,\mathrm{pc} \left[ \frac{q}{(1+q)^2} \left(\frac{M_1+M_2}{10^8\,\mathrm{M}_\odot}\right)^3 \frac{\sigma}{200\,\mathrm{km\,s}^{-1}} \left(\frac{\rho_\star}{10^3\,\mathrm{M}_\odot\,\mathrm{pc}^{-3}}\right)^{-1} \right]^{1/5}.

   Here :math:`\sigma` is the characteristic velocity of the spheroid of the galaxy that hosts the merged black hole (that of
   its :term:`NSC` if it has no spheroid). The stellar density, :math:`\rho_\star`, is the larger of the density of spheroid
   stars at the radius that encloses a spheroid stellar mass of :math:`2(M_1+M_2)`, and the mean density of the :term:`NSC` of
   that galaxy within its half-mass radius, :math:`r_\mathrm{h}`, after removing twice the mass of the binary,
   :math:`[M_\mathrm{NSC}-2(M_1+M_2)]/(8\pi r_\mathrm{h}^3/3)`. If neither is positive, only the first term in the brackets is
   kept. If the gas in the nuclear star clusters (the nuclear reservoir) is more massive than the binary and
   ``[gasDrivenInspiral]``\ :math:`=`\ ``true``, the inspiral is driven by gas, and the scoured mass is reduced by the ratio of
   the delays of gas-driven and star-driven inspirals (their equations 29 and 30), :math:`S=\min(1,t_\mathrm{gas}/t_\star)`,
   with

   .. math::

      t_\mathrm{gas} = R_\mathrm{c} \frac{\mathrm{G}(M_1+M_2)}{\sigma^3}, \qquad t_\star = 5\,\mathrm{Gyr} \left(\frac{a_\mathrm{gr}}{4.5\times 10^{-2}\,\mathrm{pc}}\right)^4 \left[\frac{q}{(1+q)^2} \left(\frac{M_1+M_2}{10^8\,\mathrm{M}_\odot}\right)^3\right]^{-1},

   where :math:`R_\mathrm{c}` is ``[factorDelayGas]``. Otherwise :math:`S=1`, as in the test described in footnote 3 of
   :cite:t:`antonini_coevolution_2015`, in which the full mass deficit is scoured in every merger.

   The mass ejected by the recoil of the merged black hole is (their equation 36)

   .. math::

      M_\mathrm{ej}^\mathrm{kick} = 5 (M_1+M_2) \left[\min\left(1,\frac{V_\mathrm{kick}}{V_\mathrm{esc}}\right)\right]^{1.75},

   where :math:`V_\mathrm{kick}` is the recoil velocity given by the :galacticus-class:`blackHoleBinaryRecoilClass` object of
   this operator, and :math:`V_\mathrm{esc}` is the escape velocity from the center of the spheroid and :term:`NSC` of the
   galaxy (measured out to the virial radius), as in :cite:t:`antonini_coevolution_2015`. The ratio is capped at unity, so a
   black hole that escapes ejects no more stars than one that just reaches the escape velocity. The default recoil class gives
   no recoil, so this term is zero unless a recoil class is chosen. It should be the class chosen for the black hole component
   (in ``[componentBlackHole]``), but the recoil velocity is computed separately here, so a random recoil velocity (as given
   by :galacticus-class:`blackHoleBinaryRecoilCampanelli2007`) is not the same draw as the one applied to the black hole.

   Not included are the mass ejected by a third black hole in a triple system, and the tidal truncation of an :term:`NSC`
   that falls into a galaxy with a black hole (equation 37 of :cite:t:`antonini_coevolution_2015`). The scoured mass is
   removed when the black holes merge, rather than spread over the inspiral as in equation (34) of
   :cite:t:`antonini_coevolution_2015`: when black holes merge as soon as their galaxies do (the default), there is no
   inspiral to spread it over.
   </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorNuclearStarClusterScouring
     !!{RST
     A node operator class that removes the stars scoured by merging black hole binaries from the :term:`NSC`.
     !!}
     private
     class           (blackHoleBinaryRecoilClass), pointer :: blackHoleBinaryRecoil_ => null()
     class           (darkMatterHaloScaleClass  ), pointer :: darkMatterHaloScale_   => null()
     class           (starFormationHistoryClass ), pointer :: starFormationHistory_  => null()
     double precision                                      :: factorDelayGas
     logical                                               :: gasDrivenInspiral
   contains
     final     ::             nuclearStarClusterScouringDestructor
     procedure :: autoHook => nuclearStarClusterScouringAutoHook
  end type nodeOperatorNuclearStarClusterScouring

  interface nodeOperatorNuclearStarClusterScouring
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorNuclearStarClusterScouring` node operator class.
     !!}
     module procedure nuclearStarClusterScouringConstructorParameters
     module procedure nuclearStarClusterScouringConstructorInternal
  end interface nodeOperatorNuclearStarClusterScouring

contains

  function nuclearStarClusterScouringConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorNuclearStarClusterScouring` node operator class which takes a parameter
    set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type            (nodeOperatorNuclearStarClusterScouring)                :: self
    type            (inputParameters                       ), intent(inout) :: parameters
    class           (blackHoleBinaryRecoilClass            ), pointer       :: blackHoleBinaryRecoil_
    class           (darkMatterHaloScaleClass              ), pointer       :: darkMatterHaloScale_
    class           (starFormationHistoryClass             ), pointer       :: starFormationHistory_
    double precision                                                        :: factorDelayGas
    logical                                                                 :: gasDrivenInspiral

    !![
    <inputParameter docformat="rst">
      <name>factorDelayGas</name>
      <defaultValue>1.0d3</defaultValue>
      <description>
      The ratio, :math:`R_\mathrm{c}`, of the delay of a black hole merger in a gas-rich nucleus to the dynamical time at the
      influence radius of the binary (equation 29 of :cite:t:`antonini_coevolution_2015`).
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>gasDrivenInspiral</name>
      <defaultValue>.true.</defaultValue>
      <description>
      If true, the inspiral of a black hole binary in a nucleus whose gas is more massive than the binary is driven by the gas,
      and scours less mass from the :term:`NSC`. If false, the full mass deficit is scoured in every black hole merger.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="blackHoleBinaryRecoil" name="blackHoleBinaryRecoil_" source="parameters"/>
    <objectBuilder class="darkMatterHaloScale"   name="darkMatterHaloScale_"   source="parameters"/>
    <objectBuilder class="starFormationHistory"  name="starFormationHistory_"  source="parameters"/>
    !!]
    self=nodeOperatorNuclearStarClusterScouring(factorDelayGas,gasDrivenInspiral,blackHoleBinaryRecoil_,darkMatterHaloScale_,starFormationHistory_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="blackHoleBinaryRecoil_"/>
    <objectDestructor name="darkMatterHaloScale_"  />
    <objectDestructor name="starFormationHistory_" />
    !!]
    return
  end function nuclearStarClusterScouringConstructorParameters

  function nuclearStarClusterScouringConstructorInternal(factorDelayGas,gasDrivenInspiral,blackHoleBinaryRecoil_,darkMatterHaloScale_,starFormationHistory_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorNuclearStarClusterScouring` node operator class.
    !!}
    implicit none
    type            (nodeOperatorNuclearStarClusterScouring)                        :: self
    class           (blackHoleBinaryRecoilClass            ), intent(in   ), target :: blackHoleBinaryRecoil_
    class           (darkMatterHaloScaleClass              ), intent(in   ), target :: darkMatterHaloScale_
    class           (starFormationHistoryClass             ), intent(in   ), target :: starFormationHistory_
    double precision                                        , intent(in   )         :: factorDelayGas
    logical                                                 , intent(in   )         :: gasDrivenInspiral
    !![
    <constructorAssign variables="factorDelayGas, gasDrivenInspiral, *blackHoleBinaryRecoil_, *darkMatterHaloScale_, *starFormationHistory_"/>
    !!]

    return
  end function nuclearStarClusterScouringConstructorInternal

  subroutine nuclearStarClusterScouringAutoHook(self)
    !!{RST
    Attach to the black hole merger event.
    !!}
    use :: Events_Hooks, only : blackHoleMergerEvent, openMPThreadBindingAtLevel
    implicit none
    class(nodeOperatorNuclearStarClusterScouring), intent(inout) :: self

    call blackHoleMergerEvent%attach(self,nuclearStarClusterScouringBlackHoleMerger,openMPThreadBindingAtLevel,label='nuclearStarClusterScouring')
    return
  end subroutine nuclearStarClusterScouringAutoHook

  subroutine nuclearStarClusterScouringDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorNuclearStarClusterScouring` node operator class.
    !!}
    use :: Events_Hooks, only : blackHoleMergerEvent
    implicit none
    type(nodeOperatorNuclearStarClusterScouring), intent(inout) :: self

    !![
    <objectDestructor name="self%blackHoleBinaryRecoil_"/>
    <objectDestructor name="self%darkMatterHaloScale_"  />
    <objectDestructor name="self%starFormationHistory_" />
    !!]
    if (blackHoleMergerEvent%isAttached(self,nuclearStarClusterScouringBlackHoleMerger)) call blackHoleMergerEvent%detach(self,nuclearStarClusterScouringBlackHoleMerger)
    return
  end subroutine nuclearStarClusterScouringDestructor

  subroutine nuclearStarClusterScouringBlackHoleMerger(self,blackHole1,blackHole2,blackHoleMerged)
    !!{RST
    Remove the stars scoured by a merging black hole binary from the :term:`NSC`, and move them to the spheroid. The black holes
    have their masses from before the merger.
    !!}
    use :: Coordinates                     , only : coordinateSpherical            , assignment(=)
    use :: Error                           , only : Error_Report
    use :: Function_Classes                , only : functionClass
    use :: Galactic_Structure_Options      , only : componentTypeNuclearStarCluster, componentTypeSpheroid         , massTypeStellar
    use :: Galacticus_Nodes                , only : nodeComponentBlackHole         , nodeComponentNSC              , nodeComponentSpheroid, treeNode
    use :: ISO_Varying_String              , only : char
    use :: Mass_Distributions              , only : massDistributionClass
    use :: Numerical_Constants_Astronomical, only : MpcPerKmPerSToGyr              , gravitationalConstant_internal
    use :: Numerical_Constants_Math        , only : Pi
    use :: Numerical_Constants_Prefixes    , only : mega
    implicit none
    class           (*                     ), intent(inout) :: self
    class           (nodeComponentBlackHole), intent(inout) :: blackHole1                         , blackHole2                  , &
         &                                                     blackHoleMerged
    type            (treeNode              ), pointer       :: node1                              , node2                       , &
         &                                                     nodeHost
    class           (nodeComponentNSC      ), pointer       :: nuclearStarCluster1                , nuclearStarCluster2         , &
         &                                                     nuclearStarClusterHost
    class           (nodeComponentSpheroid ), pointer       :: spheroidHost
    class           (massDistributionClass ), pointer       :: massDistribution_
    type            (coordinateSpherical   )                :: coordinates                        , coordinatesVirial
    double precision                                        :: massBlackHolePrimary               , massBlackHoleSecondary      , &
         &                                                     massBinary                         , massRatio                   , &
         &                                                     factorMassRatio                    , massStellarNuclearStarCluster, &
         &                                                     massGasNuclearStarCluster          , velocityDispersion          , &
         &                                                     densityStellar                     , radiusInfluence             , &
         &                                                     radiusHalfMass                     , radiusHard                  , &
         &                                                     radiusGravitationalWaves           , timeDelayStars              , &
         &                                                     timeDelayGas                       , massEjectedInspiral         , &
         &                                                     massEjectedKick                    , velocityRecoil              , &
         &                                                     potentialDifference                , velocityEscape              , &
         &                                                     fractionScoured

    select type (self)
    class is (nodeOperatorNuclearStarClusterScouring)
       ! Find the masses of the black holes, ordered such that M₁ ≥ M₂, and the recoil velocity of the merged black hole.
       if (blackHole1%mass() >= blackHole2%mass()) then
          massBlackHolePrimary  =blackHole1%mass()
          massBlackHoleSecondary=blackHole2%mass()
       else
          massBlackHolePrimary  =blackHole2%mass()
          massBlackHoleSecondary=blackHole1%mass()
       end if
       if (massBlackHoleSecondary <= 0.0d0) return
       massBinary     =+massBlackHolePrimary  &
            &          +massBlackHoleSecondary
       massRatio      =+massBlackHoleSecondary &
            &          /massBlackHolePrimary
       factorMassRatio=+       massRatio       &
            &          /(1.0d0+massRatio)**2
       ! Find the galaxies of the black holes. When the black holes merge as their galaxies merge, they are in different nodes,
       ! the nuclear star clusters of which have not yet merged. The merged black hole is the central black hole of the galaxy
       ! that remains.
       node1    => blackHole1     %host()
       node2    => blackHole2     %host()
       nodeHost => blackHoleMerged%host()
       ! Find the stars that can be scoured, and the gas in the nuclear reservoir.
       nuclearStarCluster1           => node1              %NSC        ()
       massStellarNuclearStarCluster =  nuclearStarCluster1%massStellar()
       massGasNuclearStarCluster     =  nuclearStarCluster1%massGas    ()
       if (.not.associated(node2,node1)) then
          nuclearStarCluster2           =>                              node2              %NSC        ()
          massStellarNuclearStarCluster =  +massStellarNuclearStarCluster+nuclearStarCluster2%massStellar()
          massGasNuclearStarCluster     =  +massGasNuclearStarCluster    +nuclearStarCluster2%massGas    ()
       end if
       if (massStellarNuclearStarCluster <= 0.0d0) return
       ! Find the velocity dispersion: the characteristic velocity of the spheroid, or of the nuclear star cluster if there is no
       ! spheroid.
       spheroidHost           => nodeHost%spheroid()
       nuclearStarClusterHost => nodeHost%NSC     ()
       velocityDispersion     =  spheroidHost%velocity()
       if (velocityDispersion <= 0.0d0) velocityDispersion=nuclearStarClusterHost%velocity()
       if (velocityDispersion <= 0.0d0) return
       ! Find the density of stars around the binary (Antonini et al. 2015, below their equation 31): the larger of the density of
       ! spheroid stars at the radius enclosing twice the binary mass in spheroid stars, and the mean density of the nuclear star
       ! cluster within its half-mass radius after removing twice the binary mass.
       densityStellar=0.0d0
       if (spheroidHost%massStellar() > 2.0d0*massBinary) then
          massDistribution_ => nodeHost%massDistribution(componentType=componentTypeSpheroid,massType=massTypeStellar)
          if (massDistribution_%massTotal() > 2.0d0*massBinary) then
             radiusInfluence=massDistribution_%radiusEnclosingMass(mass=2.0d0*massBinary)
             coordinates    =[radiusInfluence,0.0d0,0.0d0]
             densityStellar =massDistribution_%density(coordinates)
          end if
          !![
          <objectDestructor name="massDistribution_"/>
          !!]
       end if
       radiusHalfMass=nuclearStarClusterHost%halfMassRadius()
       if (nuclearStarClusterHost%massStellar() > 2.0d0*massBinary .and. radiusHalfMass > 0.0d0)       &
            & densityStellar=max(                                                                       &
            &                    densityStellar                                                       , &
            &                    +(nuclearStarClusterHost%massStellar()-2.0d0*massBinary)               &
            &                    /(8.0d0*Pi*radiusHalfMass**3/3.0d0)                                    &
            &                   )
       ! Find the mass scoured during the inspiral (Antonini et al. 2015, equation 34), with the semi-major axis at which the
       ! binary becomes hard (their equation 35) and that at which gravitational waves take over from stars (their equation
       ! 31). Separations are in pc, and the density is converted from M☉/Mpc³ to M☉/pc³.
       radiusHard         =+0.27d0                              &
            &              /(1.0d0+massRatio)                   &
            &              *massBlackHoleSecondary/1.0d7        &
            &              /(velocityDispersion/200.0d0)**2
       massEjectedInspiral=+0.7d0*massRatio**0.2d0
       if (densityStellar > 0.0d0) then
          radiusGravitationalWaves=+1.65d-2                                       &
               &                   *(                                             &
               &                     +factorMassRatio                             &
               &                     *(massBinary/1.0d8)**3                       &
               &                     *velocityDispersion/200.0d0                  &
               &                     /(densityStellar/mega**3/1.0d3)              &
               &                    )**0.2d0
          massEjectedInspiral     =+massEjectedInspiral                           &
               &                   +0.5d0                                         &
               &                   *max(0.0d0,log(radiusHard/radiusGravitationalWaves))
          ! If the nuclear reservoir holds more gas than the binary, gas drives the inspiral, which then lasts for less time than
          ! hardening by stars would take (their equations 29 and 30), and scours less.
          if (self%gasDrivenInspiral .and. massGasNuclearStarCluster > massBinary) then
             timeDelayStars     =+5.0d0                                     &
                  &              *(radiusGravitationalWaves/4.5d-2)**4      &
                  &              /factorMassRatio                           &
                  &              /(massBinary/1.0d8)**3
             timeDelayGas       =+self%factorDelayGas                       &
                  &              *gravitationalConstant_internal            &
                  &              *massBinary                                &
                  &              /velocityDispersion**3                     &
                  &              *MpcPerKmPerSToGyr
             massEjectedInspiral=+massEjectedInspiral                       &
                  &              *min(1.0d0,timeDelayGas/timeDelayStars)
          end if
       end if
       massEjectedInspiral=+massEjectedInspiral &
            &              *massBinary
       ! Find the mass ejected by the recoil of the merged black hole (their equation 36).
       if (blackHole1%mass() >= blackHole2%mass()) then
          velocityRecoil=self%blackHoleBinaryRecoil_%velocity(blackHole1,blackHole2)
       else
          velocityRecoil=self%blackHoleBinaryRecoil_%velocity(blackHole2,blackHole1)
       end if
       massEjectedKick=0.0d0
       if (velocityRecoil > 0.0d0) then
          ! Find the escape velocity from the center of the spheroid and nuclear star cluster.
          coordinates        =[0.0d0                                              ,0.0d0,0.0d0]
          coordinatesVirial  =[self%darkMatterHaloScale_%radiusVirial(nodeHost),0.0d0,0.0d0]
          massDistribution_  => nodeHost         %massDistribution   (componentType=componentTypeSpheroid          )
          potentialDifference=  massDistribution_%potentialDifference(coordinates,coordinatesVirial                )
          !![
          <objectDestructor name="massDistribution_"/>
          !!]
          massDistribution_  => nodeHost         %massDistribution   (componentType=componentTypeNuclearStarCluster)
          potentialDifference= +potentialDifference                                                                  &
               &               +massDistribution_%potentialDifference(coordinates,coordinatesVirial                )
          !![
          <objectDestructor name="massDistribution_"/>
          !!]
          velocityEscape=sqrt(max(0.0d0,-2.0d0*potentialDifference))
          if (velocityEscape > 0.0d0)                                    &
               & massEjectedKick=+5.0d0                                  &
               &                 *massBinary                             &
               &                 *min(1.0d0,velocityRecoil/velocityEscape)**1.75d0
       end if
       ! Remove the scoured stars from the nuclear star clusters, in proportion to their stellar masses, and move them to the
       ! spheroids of the same galaxies.
       fractionScoured=min(                                     &
            &              1.0d0                              , &
            &              +(massEjectedInspiral+massEjectedKick) &
            &              /massStellarNuclearStarCluster       &
            &             )
       if (fractionScoured <= 0.0d0) return
       call nuclearStarClusterScouringMove(self,node1,fractionScoured)
       if (.not.associated(node2,node1)) call nuclearStarClusterScouringMove(self,node2,fractionScoured)
    class is (functionClass)
       call Error_Report('object is not of [nodeOperatorNuclearStarClusterScouring] class, but of ['//char(self%objectType())//'] class'//{introspection:location})
    class default
       call Error_Report('object is not of [nodeOperatorNuclearStarClusterScouring] class'//{introspection:location})
    end select
    return
  end subroutine nuclearStarClusterScouringBlackHoleMerger

  subroutine nuclearStarClusterScouringMove(self,node,fraction)
    !!{RST
    Move the given fraction of the stars of the :term:`NSC` of ``node`` to its spheroid, with their metals, luminosities, angular
    momentum and histories.
    !!}
    use :: Abundances_Structure          , only : operator(*)
    use :: Galacticus_Nodes              , only : nodeComponentNSC, nodeComponentSpheroid, treeNode
    use :: Histories                     , only : history         , operator(*)
    use :: Stellar_Luminosities_Structure, only : operator(*)
    implicit none
    class           (nodeOperatorNuclearStarClusterScouring), intent(inout) :: self
    type            (treeNode                              ), intent(inout) :: node
    double precision                                        , intent(in   ) :: fraction
    class           (nodeComponentNSC                      ), pointer       :: nuclearStarCluster
    class           (nodeComponentSpheroid                 ), pointer       :: spheroid
    type            (history                               )                :: historyNuclearStarCluster, historySpheroid, &
         &                                                                     historyMoved
    double precision                                                        :: massMoved                , massNuclearStarCluster, &
         &                                                                     angularMomentumSpecific

    nuclearStarCluster => node%NSC()
    massMoved          =  +fraction                        &
         &                *nuclearStarCluster%massStellar()
    if (massMoved <= 0.0d0) return
    spheroid => node%spheroid(autoCreate=.true.)
    ! Find the specific angular momentum of the nuclear star cluster material, before any is removed.
    massNuclearStarCluster =+nuclearStarCluster%massGas        () &
         &                  +nuclearStarCluster%massStellar    ()
    angularMomentumSpecific=+nuclearStarCluster%angularMomentum() &
         &                  /massNuclearStarCluster
    ! Move the stellar mass, metals, luminosities and angular momentum. (The angular momentum of the nuclear star cluster follows
    ! from its mass, radius and velocity, so it needs no update.)
    call spheroid          %        massStellarSet(                                                     &
         &                                         +spheroid          %        massStellar           () &
         &                                         +massMoved                                           &
         &                                        )
    call spheroid          %  abundancesStellarSet(                                                     &
         &                                         +spheroid          %  abundancesStellar           () &
         &                                         +fraction                                            &
         &                                         *nuclearStarCluster%  abundancesStellar           () &
         &                                        )
    call spheroid          %luminositiesStellarSet(                                                     &
         &                                         +spheroid          %luminositiesStellar           () &
         &                                         +fraction                                            &
         &                                         *nuclearStarCluster%luminositiesStellar           () &
         &                                        )
    call spheroid          %    angularMomentumSet(                                                     &
         &                                         +spheroid          %    angularMomentum           () &
         &                                         +massMoved                                           &
         &                                         *angularMomentumSpecific                             &
         &                                        )
    call nuclearStarCluster%        massStellarSet(                                                     &
         &                                         +(1.0d0-fraction)                                    &
         &                                         *nuclearStarCluster%        massStellar           () &
         &                                        )
    call nuclearStarCluster%  abundancesStellarSet(                                                     &
         &                                         +(1.0d0-fraction)                                    &
         &                                         *nuclearStarCluster%  abundancesStellar           () &
         &                                        )
    call nuclearStarCluster%luminositiesStellarSet(                                                     &
         &                                         +(1.0d0-fraction)                                    &
         &                                         *nuclearStarCluster%luminositiesStellar           () &
         &                                        )
    ! Move the same fraction of the stellar properties history.
    historyNuclearStarCluster=nuclearStarCluster%stellarPropertiesHistory()
    if (historyNuclearStarCluster%exists()) then
       historySpheroid=spheroid%stellarPropertiesHistory()
       historyMoved   =fraction*historyNuclearStarCluster
       call historySpheroid   %interpolatedIncrement      (                         historyMoved             )
       call spheroid          %stellarPropertiesHistorySet(                         historySpheroid          )
       call nuclearStarCluster%stellarPropertiesHistorySet((1.0d0-fraction)*historyNuclearStarCluster)
       call historySpheroid   %destroy                    (                                                  )
       call historyMoved      %destroy                    (                                                  )
    end if
    call historyNuclearStarCluster%destroy()
    ! Move the same fraction of the star formation history.
    historyNuclearStarCluster=nuclearStarCluster%starFormationHistory()
    if (historyNuclearStarCluster%exists()) then
       historySpheroid=spheroid%starFormationHistory()
       historyMoved   =fraction*historyNuclearStarCluster
       call self%starFormationHistory_%move                   (node,node,historySpheroid ,historyMoved        )
       call spheroid                  %starFormationHistorySet(          historySpheroid                      )
       call nuclearStarCluster        %starFormationHistorySet((1.0d0-fraction)*historyNuclearStarCluster     )
       call historySpheroid           %destroy                (                                               )
       call historyMoved              %destroy                (                                               )
    end if
    call historyNuclearStarCluster%destroy()
    return
  end subroutine nuclearStarClusterScouringMove
