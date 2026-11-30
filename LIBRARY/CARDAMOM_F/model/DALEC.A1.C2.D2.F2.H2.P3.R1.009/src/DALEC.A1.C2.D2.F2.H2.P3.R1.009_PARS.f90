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
! Module contains uniform prior parameter information for the DALEC.A1.C2.D2.F2.H2.P3.R1.009 model.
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

  implicit none

  ! make all private
  private

  ! specify explicitly the public
  public:: pars_info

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

    !
    ! declare parameters
    type(PARINFO), intent(inout):: PI
    !

    PI%npars = 43
    if (.not. allocated(PI%parmin)) allocate(PI%parmin(PI%npars))
    if (.not. allocated(PI%parmax)) allocate(PI%parmax(PI%npars))

    ! Decomposition efficiency of litter to som (fraction)
    PI%parmin(1) = 0.25d0
    PI%parmax(1) = 0.75d0

    ! Fraction of GPP respired as Rm(fol,root,wood)
    PI%parmin(2) = 0.1d0
    PI%parmax(2) = 0.7d0

    ! Initial canopy GSI value 
    PI%parmin(3) = 0d0
    PI%parmax(3) = 1d0

    ! Fraction of (1-fgpp) to roots*/
    PI%parmin(4) = 0.1d0
    PI%parmax(4) = 0.80d0

    ! Potential leaf turnover rate
    PI%parmin(5) = 0.002737851d0 ! 1 year
    PI%parmax(5) = 0.016666667d0 ! 60 days

    ! Turnover fraction of wood
    PI%parmin(6) = 0.000009d0 ! 304  years
    PI%parmax(6) = 0.001d0    ! 2.74 years

    ! Turnover fraction of roots
    ! Gill and Jackson (2000), New Phytol., 147, 13–31
    ! Fig. 6 turnover by diameter class
    PI%parmin(7) = 0.001368925d0 ! 2    years !0.0006844627d0 ! 4 years
    PI%parmax(7) = 0.01d0        ! 0.27 years

    ! Turnover of litter (fraction; temperature adjusted)
    PI%parmin(8) = 0.0001141d0 ! 24   years at 0oC
    PI%parmax(8) = 0.02d0      ! 0.13 years at 0oC

    ! Turnover of som to Rhet (fraction; temperature adjusted)
    PI%parmin(9) = 1.368925d-06   ! 2000 years at 0oC
    PI%parmax(9) = 9.126169d-05   !   30 years at 0oC !0.0001368926d0 !   20 years at 0oC

    ! Exponential coefficient for Rhet temperature response
    ! Temp factor* = Q10 = 1.2-2.2
    PI%parmin(10) = 0.019d0
    PI%parmax(10) = 0.08d0

    ! Canopy Efficiency
    ! NUE and avN combination give a Vcmax equivalent, the canopy efficiency.
    ! Kattge et al (2011) offers a potential prior range of 3.4 - 30.7 gC/m2leaf/day.
    ! Here, to be cautious we will expand accepted range
    ! Thus CUE = NUE * avN -> 1.64 / 42.0
    ! TLS: 27/10/2021 restricted again based now on 95 %CI (12.61 / 29.68) from TRY
    PI%parmin(11) = 10d0 !5d0
    PI%parmax(11) = 100d0 !42d0 !50d0

    ! Potential labile turnover fraction to foliage
    PI%parmin(12) = 0.002737851d0 !  1 years
    PI%parmax(12) = 0.025d0       ! 40 days

    ! Fraction of GPP to Clab*/
    PI%parmin(13) = 0.05d0
    PI%parmax(13) = 0.5d0

    ! Canopy GSI phenology gradient threshold
    PI%parmin(14) = -1d-2
    PI%parmax(14) =  1d-2
    ! GPP return on new Cfol investment (gCperGPP per gCnewfol)
    PI%parmin(15) = 0.001d0
    PI%parmax(15) = 0.1d0

    ! Turnover rate for CWD
    PI%parmin(16) = 1.368925d-05 ! 200.00 years at 0oC
    PI%parmax(16) = 0.001d0      !   2.74 years at 0oC

    ! LMA
    ! Kattge et al. 2011,
    PI%parmin(17) = 20d0
    PI%parmax(17) = 180d0

    ! fraction of Cwood which is coarse root
    PI%parmin(25) = 0.15d0
    PI%parmax(25) = 0.50d0 ! increased based on evidence of savannah system 50 % below !0.30d0

    ! BUCKET - coarse root biomass (i.e. gbio/m2 not gC/m2) needed to reach 50 %
    ! of max depth
    PI%parmin(26) = 100d0
    PI%parmax(26) = 2500d0 !500d0
    ! BUCKET - maximum rooting depth
    PI%parmin(27) = 0.35d0
    PI%parmax(27) = 20d0

    ! Resilience factor for burned but not combusted C stocks
    PI%parmin(28) = 0.01d0
    PI%parmax(28) = 0.99d0
    ! Combustion completeness factor for foliage
    PI%parmin(29) = 0.01d0
    PI%parmax(29) = 0.99d0
    ! Combustion completeness factor for fine root and wood
    PI%parmin(30) = 0.01d0
    PI%parmax(30) = 0.99d0
    ! Combustion completeness factor for soil
    PI%parmin(31) = 0.01d0
    PI%parmax(31) = 0.1d0
    ! Combustion completeness factor for foliage + fine root litter
    PI%parmin(32) = 0.01d0
    PI%parmax(32) = 0.99d0
    ! Combustion completeness factor for wood litter
    PI%parmin(33) = 0.01d0
    PI%parmax(33) = 0.99d0

    ! GSI min temperature threshold (K)
    PI%parmin(34) = 235d0
    PI%parmax(34) = 330d0
    ! GSI max temperature threshold (K)
    PI%parmin(35) = 273.15d0 !243d0 !235d0
    PI%parmax(35) = 330d0

    ! GSI min photoperiod threshold (sec)
    PI%parmin(36) = 1d0 !3600d0*3d0  !  3 hours
    PI%parmax(36) = 3600d0*21d0 ! 21 hours
    ! GSI max photoperiod threshold (sec)
    PI%parmin(37) = 3600d0*3d0   !  3 hours
    PI%parmax(37) = 3600d0*21d0  ! 21 hours

    ! GSI min VPD threshold (Pa)
    PI%parmin(38) = 10d0 !100d0
    PI%parmax(38) = 5500d0
    ! GSI max VPD threshold (Pa)
    PI%parmin(39) = 10d0 !1000d0
    PI%parmax(39) = 5500d0

    ! Decomposition efficiency of wood litter to som (fraction)
    PI%parmin(41) = 0.25d0
    PI%parmax(41) = 0.75d0

    ! The scaled supply per unit leaf area (x) value at which the allocation function (y) first reaches 0.99. 
    PI%parmin(42) = 0.5d0
    PI%parmax(42) = 1.0d0

    ! Target Water supply per leaf area (mmolH2O/m2/s per m2/m2)
    PI%parmin(43) = 0.5d0
    PI%parmax(43) = 1.5d0

    !
    ! INITIAL VALUES DECLARED HERE
    !

    ! C labile
    PI%parmin(18) = 1d0
    PI%parmax(18) = 1000d0

    ! C foliar
    PI%parmin(19) = 1d0
    PI%parmax(19) = 1000d0

    ! C roots
    PI%parmin(20) = 1d0
    PI%parmax(20) = 1000d0

    ! C_wood
    PI%parmin(21) = 1d0
    PI%parmax(21) = 50000d0

    ! C litter
    PI%parmin(22) = 1d0
    PI%parmax(22) = 1000d0

    ! C_som
    PI%parmin(23) = 200d0
    PI%parmax(23) = 250000d0 !90000d0

    ! C CWD
    PI%parmin(24) = 1d0
    PI%parmax(24) = 20000d0

    ! Initial soil water fraction
    PI%parmin(40) = 0.05d0
    PI%parmax(40) = 1.00d0

  end subroutine pars_info
  !
  !------------------------------------------------------------------
  !
end module MODEL_PARAMETERS
