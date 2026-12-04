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
Contains a module which provides the radius of influence of a nuclear star cluster.
!!}

module Nuclear_Star_Cluster_Radii_Influence
  !!{RST
  Provides the radius of influence of a nuclear star cluster: the radius inside which it dominates the mass of its galaxy. Globular
  clusters that fall within this radius join the nuclear star cluster, and the half-mass radius of the nuclear star cluster may not
  exceed it.
  !!}
  implicit none
  private
  public :: Nuclear_Star_Cluster_Radius_Influence, radiusInfluenceMinimum

  ! The smallest radius of influence (in Mpc). This is the smallest edge of a nuclear star cluster in the model of Antonini, Barausse &
  ! Silk (2015; https://ui.adsabs.harvard.edu/abs/2015ApJ...812...72A), five times their smallest half-mass radius of 3 pc.
  double precision, parameter :: radiusInfluenceMinimum=15.0d-6

contains

  double precision function Nuclear_Star_Cluster_Radius_Influence(node,radiusMaximum) result(radiusInfluence)
    !!{RST
    Return the radius of influence (in Mpc) of the nuclear star cluster of ``node``: the radius of the sphere within which the mass
    of the disk and spheroid (stars and gas) equals the mass of the nuclear star cluster (stars and gas). Inside it, the nuclear
    star cluster dominates the gravity of the galaxy. Dark matter and any central black hole are ignored.

    The radius is never less than 15 pc, the smallest edge of a nuclear star cluster in the model of
    :cite:t:`antonini_coevolution_2015` (five times their smallest half-mass radius of 3 pc). This minimum is also returned while
    there is no nuclear star cluster, or if ``radiusMaximum`` is below it. If the disk and spheroid have less mass than the nuclear
    star cluster within ``radiusMaximum``, then ``radiusMaximum`` is returned.
    !!}
    use :: Galactic_Structure_Options, only : componentTypeDisk    , componentTypeSpheroid   , massTypeBaryonic
    use :: Galacticus_Nodes          , only : nodeComponentNSC     , nodeComponentNSCStandard, treeNode
    use :: Mass_Distributions        , only : massDistributionClass
    use :: Root_Finder               , only : rootFinder
    implicit none
    type            (treeNode             ), intent(inout), target :: node
    double precision                       , intent(in   )         :: radiusMaximum
    class           (nodeComponentNSC     ), pointer               :: nuclearStarCluster
    class           (massDistributionClass), pointer               :: massDistributionDisk_ , massDistributionSpheroid_
    double precision                                               :: massNuclearStarCluster
    type            (rootFinder           )                        :: finder

    ! The radius of influence is never less than the minimum.
    radiusInfluence=radiusInfluenceMinimum
    if (radiusMaximum <= radiusInfluenceMinimum) return
    ! Find the mass of the nuclear star cluster. If there is none, use the minimum radius.
    nuclearStarCluster => node%NSC()
    select type (nuclearStarCluster)
    class is (nodeComponentNSCStandard)
       massNuclearStarCluster=+nuclearStarCluster%massStellar() &
            &                 +nuclearStarCluster%massGas    ()
    class default
       massNuclearStarCluster=+0.0d0
    end select
    if (massNuclearStarCluster <= 0.0d0) return
    ! Find the radius within which the mass of the disk and spheroid equals the mass of the nuclear star cluster.
    massDistributionDisk_     => node%massDistribution(componentType=componentTypeDisk    ,massType=massTypeBaryonic)
    massDistributionSpheroid_ => node%massDistribution(componentType=componentTypeSpheroid,massType=massTypeBaryonic)
    if      (massExcess(radiusInfluenceMinimum) >= 0.0d0) then
       ! The disk and spheroid outweigh the nuclear star cluster within the minimum radius.
       radiusInfluence=radiusInfluenceMinimum
    else if (massExcess(radiusMaximum         ) <= 0.0d0) then
       ! The nuclear star cluster outweighs the disk and spheroid out to the maximum radius.
       radiusInfluence=radiusMaximum
    else
       ! Use a tight tolerance, so that rates which depend on this radius are smooth functions of the masses for the ODE solver.
       finder         =rootFinder(rootFunction=massExcess,toleranceAbsolute=0.0d0,toleranceRelative=1.0d-6)
       radiusInfluence=finder%find(rootRange=[radiusInfluenceMinimum,radiusMaximum])
    end if
    !![
    <objectDestructor name="massDistributionDisk_"    />
    <objectDestructor name="massDistributionSpheroid_"/>
    !!]
    return

  contains

    double precision function massExcess(radius)
      !!{RST
      Return the mass of the disk and spheroid within a sphere of the given radius, less the mass of the nuclear star cluster.
      !!}
      implicit none
      double precision, intent(in   ) :: radius

      massExcess=+massDistributionDisk_    %massEnclosedBySphere(radius) &
           &     +massDistributionSpheroid_%massEnclosedBySphere(radius) &
           &     -massNuclearStarCluster
      return
    end function massExcess

  end function Nuclear_Star_Cluster_Radius_Influence

end module Nuclear_Star_Cluster_Radii_Influence
