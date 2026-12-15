      subroutine wallo_withdraw (ipod, ipou, ipou_seq)
      
      use water_allocation_module
      use hydrograph_module
      use constituent_mass_module
      use aquifer_module
      use reservoir_module
      use time_module
      use recall_module
      
      implicit none 

      integer, intent (in) :: ipod        !point of diversion number
      integer, intent (in) :: ipou        !place of use number
      integer, intent (in) :: ipou_seq    !sequential place of use number
      integer :: pod_num                  !point of diversion number for each place of use number (ipou)
      integer :: pou_num                  !place of use number for each point of diversion number (ipou)
      integer :: j = 0              !none       |source (delivery) object number
      real :: res_min = 0.          !m3         |min reservoir volume for withdrawal
      real :: can_min = 0.          !m3         |min canal volume for withdrawal
      real :: cha_min = 0.          !m3         |minimum allowable flow in channel for withdrawal
      real :: wtow_min = 0.         !m3         |minimum allowable storage in water tower for withdrawal
      real :: rto = 0.              !none       |ratio of water withdrawn to available water in the PODl
      real :: wdraw_max = 0.        !m3         |maximum water that can be withdrawn
      real :: res_vol               !m3         |maximum reservoir volume that can be withdrawn
      real :: cha_div               !m3         |maximum amount of flow that can be diverted
      real :: avail                 !m3         |water available to withdraw from an aquifer
        
      !! POD (source) object number from POD object
      j = pod(ipod)%typ_num
      !! POD number from delivery object, pou number from loop in wallo_control
      pod_num = pod(ipod)%pou(ipou_seq)%pod_num
      
      
      !! set the duty or compensation for the POD - if compensation, then duty is umet duty for the POU
      if (wallo_comp == "y") then
        wdraw_max = pou(ipou)%pod(pod_num)%duty - poud_met(ipou)%pod(pod_num)%deliv
      else
        wdraw_max = pou(ipou)%pod(pod_num)%duty
      end if
      
      !! zero out the withdrawal for the POD
      outflo_om = hz
      
      !! check minimum storage/flow limits and withdraw water from each POD
      select case (pod(ipod)%typ)
      
      !! unlimited source - unlimited water, no constituents, no minimum storage/flow limits
      case ("unl")
        outflo_om = hz
        outflo_om%flo = pou(ipou)%pod(pod_num)%frac * wdraw_max
        
      !! outside the basin source
      case ("osrc")
        !! check if withdrawal takes storage below the minimum
        if (osrc_om(j)%flo > 0.) then
          outflo_om = osrc_om(j)
          outflo_om%flo = pou(ipou)%pod(pod_num)%frac * osrc_om(j)%flo * 86400.  !m3/s to m3/d
          outflo_om%flo = Min(outflo_om%flo, wdraw_max)
          !! convert concentration to mass
          call hyd_convert_conc_to_mass (outflo_om)
          osrc(j)%wdraw = osrc(j)%wdraw + osrc_om(j)%flo
        end if
      
      case ("wtow")
        wtow_min = pou(ipou)%pod(pod_num)%const_min * wtow_om_stor(j)%flo
        !! check if withdrawal takes storage below the minimum
        if (wtow_om_stor(j)%flo > wtow_min) then
          rto = wdraw_max / wtow_om_stor(j)%flo
          rto = Min(1., rto)
          rto = Max(0., rto)
          outflo_om = rto * wtow_om_stor(j)
          wtow_om_stor(j) = (1. - rto) * wtow_om_stor(j)
        end if
         
      !! divert flowing water from channel source
      case ("cha")
        !! can't compensate for channel flow
        if (wallo_comp == "n") then
          cha_min = pou(ipou)%pod(pod_num)%const_min * 86400.  !m3 = m3/s * 86400s/d
          !! amount that can be diverted without falling below low flow limit
          cha_div = ht2%flo - cha_min
          if (cha_div > 0.) then
            if (wdraw_max < cha_div) then
              rto = wdraw_max / ht2%flo
            else
              rto = cha_div / ht2%flo
            end if
            rto = Min(1., rto)
            rto = Max(0., rto)
            outflo_om = rto * ht2
            ht2 = (1. - rto) * ht2
          end if
        end if
          
      !! canal source
      case ("can")
        can_min = pou(ipou)%pod(pod_num)%const_min * canal_om_stor(j)%flo
        !! check if withdrawal takes storage below the minimum
        if (canal_om_stor(j)%flo >= can_min) then
          rto = wdraw_max / canal_om_stor(j)%flo
          rto = Min(1., rto)
          rto = Max(0., rto)
          outflo_om = rto * canal_om_stor(j)
          canal_om_stor(j) = (1. - rto) * canal_om_stor(j)
        end if
         
      !! reservoir source
      case ("res")
        res_min = pou(ipou)%pod(pod_num)%const_min * res_ob(j)%pvol
        res_vol = res(j)%flo - res_min
        if (res_vol > 0.) then
          !! check if withdrawal takes storage below the minimum
          if (wdraw_max < res_vol) then
            rto = wdraw_max / res(j)%flo
          else
            rto = res_vol / res(j)%flo
          end if
          rto = Min(1., rto)
          rto = Max(0., rto)
          outflo_om = rto * res(j)
          res(j) = (1. - rto) * res(j)
        end if
         
      !! aquifer source
      case ("aqu") 
        avail = (pou(ipou)%pod(pod_num)%const_min - aqu_d(j)%dep_wt) * aqu_dat(j)%spyld
        avail = avail * 10000. * aqu_prm(j)%area_ha     !m3 = 10,000*ha*m 
        if (avail > 0.) then
          if (wdraw_max < avail) then
            !! only have flow, no3, and minp(solp) for aquifer
            rto = (wdraw_max / (10. * aqu_prm(j)%area_ha)) / aqu_d(j)%stor     !mm = m3/(10.*ha)
          else
            rto = (avail / (10. * aqu_prm(j)%area_ha)) / aqu_d(j)%stor     !mm = m3/(10.*ha)
          end if
          rto = Min(1., rto)
          rto = Max(0., rto)
          aqu_d(j)%stor = (1. - rto) * aqu_d(j)%stor
          aqu_d(j)%no3_st = (1. - rto) * aqu_d(j)%no3_st
          aqu_d(j)%minp = (1. - rto) * aqu_d(j)%minp
          outflo_om%flo = rto * aqu_d(j)%stor * 10. * aqu_prm(j)%area_ha
          outflo_om%no3 = rto * aqu_d(j)%no3_st * aqu_prm(j)%area_ha
          outflo_om%solp = rto * aqu_d(j)%minp * aqu_prm(j)%area_ha
        end if
        
      !! gwflow source
      case ("gwf") 
        
      end select
      
      !! add to total flow delivered and om withdrawal for the POD
      poud_om(ipou)%pod(pod_num) = poud_om(ipou)%pod(pod_num) + outflo_om
      
      !! reset annual maximum withdrawals if decision table isn't used
      pou(ipou)%pod(pod_num)%wdraw_cur = pou(ipou)%pod(pod_num)%wdraw_cur + outflo_om%flo
            
      !! POD is finished - sum total withdrawal for the POU
      poud_om(ipou)%pods = poud_om(ipou)%pods + outflo_om
      pou(ipou)%pod(pod_num)%fin = "y"
      
      !! add to total flow delivered and om withdrawal for the POU
      poud_met(ipou)%pod(pod_num)%deliv = poud_met(ipou)%pod(pod_num)%deliv + outflo_om%flo
      poud_met(ipou)%duty_tot%deliv = poud_met(ipou)%duty_tot%deliv + outflo_om%flo
      poud_om(ipou)%pors = poud_om(ipou)%pors + outflo_om
      
      !! add constituents withdrawn to total withdrawal for the POU
      
      return
      end subroutine wallo_withdraw
