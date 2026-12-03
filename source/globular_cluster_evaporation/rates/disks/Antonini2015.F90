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
  Implementation of the rate of evaporation of globular clusters in galactic disks of :cite:t:`antonini_coevolution_2015`.
  !!}

  !![
  <globularClusterEvaporationRateDisks name="globularClusterEvaporationRateDisksAntonini2015" docformat="rst">
   <description>
   A globular cluster evaporation rate in galactic disks following the model of :cite:t:`antonini_coevolution_2015`. A cluster of
   mass :math:`m` loses its stars by two-body relaxation on a timescale (their equation 14)

   .. math::

      t_\mathrm{ev}(m) = 17\,\mathrm{Gyr} \left(\frac{m}{2\times 10^5\,\mathrm{M}_\odot}\right),

   independent of its position in the galaxy. Clusters are distributed in mass as :math:`\mathrm{d}N/\mathrm{d}m \propto m^{-2}`
   between :math:`m_\mathrm{min}=`\ ``[massMinimumGlobularClusters]`` and :math:`m_\mathrm{max}=`\ ``[massMaximumGlobularClusters]``,
   and the mass in clusters, :math:`M_\mathrm{gc}`, is lost at a rate

   .. math::

      \dot{M}_\mathrm{gc} = M_\mathrm{gc} \int_{m_\mathrm{min}}^{m_\mathrm{max}} \frac{\mathrm{d}m}{m \ln(m_\mathrm{max}/m_\mathrm{min})} \frac{1}{t_\mathrm{ev}(m)} = M_\mathrm{gc} \frac{2\times 10^5\,\mathrm{M}_\odot}{17\,\mathrm{Gyr}} \frac{m_\mathrm{min}^{-1}-m_\mathrm{max}^{-1}}{\ln(m_\mathrm{max}/m_\mathrm{min})}.

   Clusters are weighted by their mass, :math:`m\,\mathrm{d}N/\mathrm{d}m`, so that this is the rate at which cluster mass is lost.
   (Equations 13 and 15 of :cite:t:`antonini_coevolution_2015` weight clusters by number instead, which counts each one as having
   the mean cluster mass.)
   </description>
  </globularClusterEvaporationRateDisks>
  !!]
  type, extends(globularClusterEvaporationRateDisksClass) :: globularClusterEvaporationRateDisksAntonini2015
     !!{RST
     Implementation of the :cite:t:`antonini_coevolution_2015` rate of evaporation of globular clusters in galactic disks.
     !!}
     private
     double precision :: massMinimumGlobularClusters     , massMaximumGlobularClusters
     integer          :: globularClusterStellarMassDiskID
   contains
     procedure :: rate => globularClusterEvaporationDisksAntonini2015Rate
  end type globularClusterEvaporationRateDisksAntonini2015

  interface globularClusterEvaporationRateDisksAntonini2015
     !!{RST
     Constructors for the :galacticus-class:`globularClusterEvaporationRateDisksAntonini2015` globular cluster evaporation rate in
     disks class.
     !!}
     module procedure globularClusterEvaprtnDisksAntonini2015ConstructorParameters
     module procedure globularClusterEvaprtnDisksAntonini2015ConstructorInternal
  end interface globularClusterEvaporationRateDisksAntonini2015

contains

  function globularClusterEvaprtnDisksAntonini2015ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`globularClusterEvaporationRateDisksAntonini2015` globular cluster evaporation rate in
    disks class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (globularClusterEvaporationRateDisksAntonini2015)                :: self
    type            (inputParameters                                ), intent(inout) :: parameters
    double precision                                                                 :: massMinimumGlobularClusters, massMaximumGlobularClusters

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
    !!]
    self=globularClusterEvaporationRateDisksAntonini2015(massMinimumGlobularClusters,massMaximumGlobularClusters)
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function globularClusterEvaprtnDisksAntonini2015ConstructorParameters

  function globularClusterEvaprtnDisksAntonini2015ConstructorInternal(massMinimumGlobularClusters,massMaximumGlobularClusters) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`globularClusterEvaporationRateDisksAntonini2015` globular cluster evaporation
    rate in disks class.
    !!}
    implicit none
    type            (globularClusterEvaporationRateDisksAntonini2015)                :: self
    double precision                                                 , intent(in   ) :: massMinimumGlobularClusters, massMaximumGlobularClusters

    !![
    <constructorAssign variables="massMinimumGlobularClusters, massMaximumGlobularClusters"/>
    <addMetaProperty component="disk" name="globularClusterStellarMassDisk" id="self%globularClusterStellarMassDiskID" isEvolvable="yes" isCreator="no"/>
    !!]
    return
  end function globularClusterEvaprtnDisksAntonini2015ConstructorInternal

  double precision function globularClusterEvaporationDisksAntonini2015Rate(self,node) result(rate)
    !!{RST
    Returns the rate (in :math:`\mathrm{M}_\odot\,\mathrm{Gyr}^{-1}`) at which the globular clusters in the disk of ``node`` lose
    mass by evaporation.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentDisk, nodeComponentDiskStandard, treeNode
    implicit none
    class           (globularClusterEvaporationRateDisksAntonini2015), intent(inout), target :: self
    type            (treeNode                                       ), intent(inout), target :: node
    class           (nodeComponentDisk                              ), pointer               :: disk
    double precision                                                 , parameter             :: timescaleEvaporationNormalization=17.0d0 ! Gyr
    double precision                                                 , parameter             :: massGlobularClusterNormalization =2.0d5  ! M☉
    double precision                                                                         :: massGlobularClusterDisk

    rate =  0.0d0
    disk => node%disk()
    select type (disk)
    class is (nodeComponentDiskStandard)
       ! Check that the disk is physical.
       if (disk%massStellar() <= 0.0d0) return
       massGlobularClusterDisk=disk%floatRank0MetaPropertyGet(self%globularClusterStellarMassDiskID) ! M☉
       if (massGlobularClusterDisk <= 0.0d0) return
       ! Average the inverse of the evaporation timescale, which is proportional to 1/m, over the cluster mass function weighted by
       ! mass, i.e. the fraction of the cluster mass per unit cluster mass, 1/[m ln(mₘₐₓ/mₘᵢₙ)]. The integral of m⁻² is analytic.
       rate=+massGlobularClusterDisk                                                     & ! M☉
            & *massGlobularClusterNormalization                                          & ! M☉
            & /timescaleEvaporationNormalization                                         & ! Gyr⁻¹
            & *(                                                                         &
            &   +1.0d0/self%massMinimumGlobularClusters                                  &
            &   -1.0d0/self%massMaximumGlobularClusters                                  &
            &  )                                                                         & ! M☉⁻¹
            & /log(self%massMaximumGlobularClusters/self%massMinimumGlobularClusters)
    end select
    return
  end function globularClusterEvaporationDisksAntonini2015Rate
