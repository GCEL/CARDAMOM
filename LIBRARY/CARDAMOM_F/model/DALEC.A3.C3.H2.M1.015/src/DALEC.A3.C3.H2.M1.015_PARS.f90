!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! CARbon DAta MOdel fraMework (CARDAMOM) and DALEC terrestrial ecosystem model suite
! CARDAMOM is a Bayesian model-data fusion software framework. CARDAMOM is used to
! assimilate observations and ecological theory to retrieve parameters for the
! DALEC suite of intermediate complexity terrestrial ecosystem models. DALEC can be
! used as a fully integrated component of CARDAMOM or independently.
! Copyright (C) 2024  University of Edinburgh,
!                     Mathew Williams (mat.williams@ed.ac.uk),
!                     T. Luke Smallman (t.l.smallman@ed.ac.uk)
! UoE = University of Edinburgh

! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.

! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.

! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <https://www.gnu.org/licenses/>.

!!!!!!!!!!!! File specific description !!!!!!!!!!
! Module contains uniform prior parameter information for the DALEC.A3.C3.H2.M1.015 model.
!
! This code is based on the original C verion of the University of Edinburgh
! CARDAMOM framework created by A. A. Bloom (now at the Jet Propulsion Laboratory).
! All code translation into Fortran, integration into the University of
! Edinburgh CARDAMOM code and subsequent modifications by:
! T. L. Smallman (t.l.smallman@ed.ac.uk, University of Edinburgh)
! See function / subroutine specific comments for exceptions and contributors
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

module MODEL_PARAMETERS

  use samplers_shared, only: PARINFO
  use cardamom_structures, only: CI, read_crop_development_parameters

  implicit none

  ! make all private
  private

  ! specify explicitly the public
  public :: pars_info

  contains
  !
  !------------------------------------------------------------------
  !
  subroutine pars_info(PI)
    

    ! Subroutine contains a list of parameter ranges for the model.
    ! These could or possibly should go into an alternate file which can be read in.
    ! This may improve the usability when it comes to reading these information
    ! in for different PFTs

    implicit none

    ! crop model will be ran and therefore needs specific parameters to be
    ! called

    !
    ! declare parameters
    !
    type(PARINFO), intent(inout):: PI

    PI%npars = 38
    if (.not. allocated(PI%parmin)) allocate(PI%parmin(PI%npars))
    if (.not. allocated(PI%parmax)) allocate(PI%parmax(PI%npars))

    ! Decomposition rate (frac/day)
    PI%parmin(1) = 0.0001141d0 ! 24   years at 0oC
    PI%parmax(1) = 0.02d0      ! 0.13 years at 0oC

    ! Fraction of GPP to autotrophic pool
    ! NOTE: this does not include Ra due to C transfers
    ! after initial fixation
    PI%parmin(2) = 0.2d0
    PI%parmax(2) = 0.6d0

    ! max development rate (day-1) DS (0->1)
    PI%parmin(3) = 0.01d0
    PI%parmax(3) = 0.05d0
    ! max development rate (day-1) DS (1->2)
    PI%parmin(4) = 0.01d0
    PI%parmax(4) = 0.05d0

    ! turnover rate foliage (frac/day)
    PI%parmin(5) = 0.002737851d0 ! 365.25 days
    PI%parmax(5) = 0.03571429d0  ! 28 days

    ! TOR stem* - 1% loss per year value (day-1)
    PI%parmin(6) = 0.002737851d0 ! 365.25 days
    PI%parmax(6) = 0.03571429d0  ! 28 days
    ! maximum rate of foliar turnover (day-1) due to self-shading
    PI%parmin(7) = 0.02380952d0  ! 42 days
    PI%parmax(7) = 0.07142857d0  ! 17 days

    ! effective vernalisation days when plants are 50 % vernalised
    PI%parmin(8) = 12d0
    PI%parmax(8) = 32d0

    ! Turnover of litter (fraction; temperature adjusted)
    PI%parmin(9) = 0.0001141d0 ! 24   years at 0oC
    PI%parmax(9) = 0.02d0      ! 0.13 years at 0oC

    ! Turnover of som to Rhet (fraction; temperature adjusted)
    PI%parmin(10) = 1.368925d-06   ! 2000 years at 0oC
    PI%parmax(10) = 9.126169d-05   !   30 years at 0oC !0.0001368926d0 !   20 years at 0oC

    ! Photosynthetic nitrogen use efficiency (gC/gN/m2/day)
    PI%parmin(11) = 1d0
    PI%parmax(11) = 40d0

    ! sow day
    PI%parmin(12) = 365.25d0 !100d0
    PI%parmax(12) = 4d0*365.25d0

    ! phenological heat units required for emergence
    PI%parmin(13) = 100d0
    PI%parmax(13) = 150d0

    ! Growing season length, i.e. harvest date is sowing + this value
    PI%parmin(14) = 90d0
    PI%parmax(14) = 365d0

    ! Intercept value for canopy N (gN/m2) dilution model
    PI%parmin(15) = 1.5d0
    PI%parmax(15) = 7.0d0 ! 5.5d0
    ! Coefficient relating canopy nitrogen dilution with crop development / growth.
    PI%parmin(16) = -0.04d0
    PI%parmax(16) = -0.005d0

    ! LMA
    PI%parmin(17) = 10d0
    PI%parmax(17) = 100d0

    !
    ! NOTE number order not consistent
    !

    ! minimum temperature for development (oC)
    PI%parmin(26) = (-1d0+273.15d0)
    PI%parmax(26) = ( 8d0+273.15d0)  ! -1,8
    ! maximum temperature for development (oC)
    PI%parmin(27) = (18d0+273.15d0)
    PI%parmax(27) = (36d0+273.15d0)   ! 18,36
    ! optimum temperature for development (oC)
    PI%parmin(28) = ( 8d0+273.15d0)
    PI%parmax(28) = (28d0+273.15d0)   ! 8,28

    ! minimum temperature for vernalisation (oC)
    PI%parmin(29) = (-5.3d0+273.15d0)
    PI%parmax(29) = (-0.3d0+273.15d0)   ! -5,0
    ! maximum temperature for vernalisation (oC)
    PI%parmin(30) = (12.0d0+273.15d0)
    PI%parmax(30) = (19.0d0+273.15d0)    ! 12,19
    ! optimum temperature for vernalisation (oC)
    PI%parmin(31) = (2.0d0+273.15d0)
    PI%parmax(31) = (7.0d0+273.15d0)   ! 2,7

    ! critical photoperiod for development (hrs)
    PI%parmin(32) = 6d0
    PI%parmax(32) = 12d0
    ! photoperiod sensitivity
    PI%parmin(33) = 0.10d0
    PI%parmax(33) = 0.35d0

    ! turnover rate of labile
    PI%parmin(34) = 1d-5
    PI%parmax(34) = 0.1d0
    ! turnover rate of autotrophic pool
    PI%parmin(35) = 0.65d0 !    1.5 days
    PI%parmax(35) = 0.99d0 !  ~ 1.0 day

    ! BUCKET - root biomass needed to reach 50 % of max depth
    PI%parmin(36) = 10d0
    PI%parmax(36) = 100d0

    ! BUCKET - maximum rooting depth
    PI%parmin(37) = 0.5d0
    PI%parmax(37) = 5d0 !20.0

!    ! Canopy NIR reflectance
!    PI%parmin(40) = 0.05d0
!    PI%parmax(40) = 0.60d0
!    ! Canopy PAR reflectance
!    PI%parmin(41) = 0.05d0
!    PI%parmax(41) = 0.60d0
!    ! Canopy NIR transmittance
!    PI%parmin(42) = 0.05d0
!    PI%parmax(42) = 0.60d0
!    ! Canopy PAR transmittance
!    PI%parmin(43) = 0.05d0
!    PI%parmax(43) = 0.60d0
!    ! Soil reflectance to near infrared radiation
!    PI%parmin(44) = 0.01d0
!    PI%parmax(44) = 0.20d0
!    ! Soil reflectance to photosynthetically active radiation
!    PI%parmin(45) = 0.01d0
!    PI%parmax(45) = 0.20d0

    !
    ! INITIAL VALUES DECLARED HERE
    !

    ! C labile (gC.m-2)
    PI%parmin(18) = 1d0
    PI%parmax(18) = 10d0
    ! C foliar (gC.m-2)
    PI%parmin(19) = 1d0
    PI%parmax(19) = 5d0
    ! C roots (gC.m-2)
    PI%parmin(20) = 1d0
    PI%parmax(20) = 5d0
    ! C_wood (gC.m-2)
    PI%parmin(21) = 1d0
    PI%parmax(21) = 5d0
    ! C litter (gC.m-2)
    PI%parmin(22) = 1d0
    PI%parmax(22) = 10d0
    ! C_som (gC.m-2)
    PI%parmin(23) = 100d0
    PI%parmax(23) = 200000d0
    ! C autotrophic pool (gC.m-2)
    PI%parmin(24) = 0.1d0
    PI%parmax(24) = 5d0
    ! C storage organ (gC.m-2)
    PI%parmin(25) = 0.1d0
    PI%parmax(25) = 1d0

    ! Initial soil water fraction
    PI%parmin(38) = 0.01d0
    PI%parmax(38) = 1.00d0

    ! Read in the crop type specific development file
    call read_crop_development_parameters(CI%stock_seed_labile,CI%DS_shoot,CI%DS_root,CI%fol_frac &
                                         ,CI%stem_frac,CI%root_frac,CI%DS_LRLV,CI%LRLV,CI%DS_LRRT,CI%LRRT)

  end subroutine pars_info
  !
  !------------------------------------------------------------------
  !
end module MODEL_PARAMETERS
