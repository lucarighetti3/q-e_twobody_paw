!
! Copyright (C) 2001-2021 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!

MODULE one_body_int
  !! One-body matrix elements in the Wannier basis.
  !! Computes the KS Hamiltonian rotated to Wannier functions,
  !! the Hartree + XC potential matrix elements, and their difference
  !! (kinetic + local pseudopotential).

  USE kinds, ONLY : DP

  IMPLICIT NONE

  COMPLEX(DP), ALLOCATABLE :: h_one_body(:,:)
  !! One-body Hamiltonian: H_0 = H_KS - V_Hxc  (kinetic + local psp)

  COMPLEX(DP), ALLOCATABLE :: v_hxc(:,:)
  !! Hartree + XC potential matrix elements in Wannier basis

  COMPLEX(DP), ALLOCATABLE :: u_total(:,:,:)
  !! Total rotation matrix: U_total = U_opt * U_wann

CONTAINS

  ! ===========================================================================
  !  Main driver: compute one-body Hamiltonian in the Wannier basis
  ! ===========================================================================

  SUBROUTINE compute_one_body_matrix(num_bands)
    !! Computes the one-body matrix elements in the Wannier basis:
    !!   H_0 = H_KS - V_Hxc
    !! where H_KS is built from KS eigenvalues and V_Hxc from the
    !! self-consistent potential.

    USE wvfct,       ONLY : npw, nbnd, et
    USE klist,       ONLY : nkstot, nks
    USE lsda_mod,    ONLY : isk, current_spin, lsda
    USE control_kcw, ONLY : num_wann, unimatrx, unimatrx_opt, has_disentangle, &
                            nkstot_eff, spin_component, read_unitary_matrix
    USE mp,          ONLY : mp_sum
    USE mp_pools,    ONLY : inter_pool_comm
    USE cell_base,   ONLY : omega
    USE scf,         ONLY : v_of_0
    USE io_global,   ONLY : stdout
    USE two_body_int, ONLY : nbnd_eff, iband_start
    


    IMPLICIT NONE

    INTEGER, INTENT(IN) :: num_bands

    REAL(DP) :: weight_q
    INTEGER  :: i, j, ik, dim_ks, ik_eff, global_ik
    COMPLEX(DP), ALLOCATABLE :: u_tmp(:,:)
    INTEGER, EXTERNAL :: global_kpoint_index

    num_wann = num_bands
    weight_q = 1.0_DP / nkstot_eff

    IF (ALLOCATED(h_one_body)) DEALLOCATE(h_one_body)
    IF (ALLOCATED(v_hxc))      DEALLOCATE(v_hxc)
    ALLOCATE(h_one_body(num_wann, num_wann))
    ALLOCATE(v_hxc(num_wann, num_wann))
    h_one_body = (0.D0, 0.D0)
    v_hxc      = (0.D0, 0.D0)

    ALLOCATE(u_tmp(nbnd_eff, num_wann))
    IF (ALLOCATED(u_total)) DEALLOCATE(u_total)
    ALLOCATE(u_total(nbnd_eff, num_wann, nkstot_eff))
    u_total = (0.0_DP, 0.0_DP)

    dim_ks = nbnd_eff
    IF (.NOT. has_disentangle) dim_ks = num_wann

    current_spin = 1

    ! -----------------------------------------------------------------------
    ! Build H_KS in the Wannier basis from KS eigenvalues
    ! -----------------------------------------------------------------------
    DO ik = 1, nks
      IF (lsda) current_spin = isk(ik)
      IF (lsda .AND. current_spin /= spin_component) CYCLE

      global_ik = global_kpoint_index(nkstot, ik)
      ik_eff    = global_ik - (spin_component - 1) * nkstot_eff

      ! Compute total rotation matrix: U_total = U_opt * U_wann
      IF (read_unitary_matrix) THEN
        IF (ALLOCATED(unimatrx_opt) .AND. ALLOCATED(unimatrx)) THEN
          CALL ZGEMM('N', 'N', dim_ks, num_wann, num_wann, (1.0_DP, 0.0_DP), &
                      unimatrx_opt(:,:, ik_eff), dim_ks,                        &
                      unimatrx(:,:, ik_eff), num_wann,                          &
                      (0.0_DP, 0.0_DP), u_total(:,:, ik_eff), dim_ks)
        ELSE
          CALL errore('compute_one_body_matrix', 'No unitary matrix allocated', 1)
        END IF
      ELSE
        u_total(:,:, ik_eff) = (0.0_DP, 0.0_DP)
        DO i = 1, dim_ks
          u_total(i, i, ik_eff) = (1.0_DP, 0.0_DP)
        END DO
      END IF
      

      ! Scale rotation matrix by KS eigenvalues: u_tmp(n,j) = E(n) * U(n,j)
      DO j = 1, num_wann
        u_tmp(:, j) = CMPLX(et(iband_start:, ik), 0.0_DP, kind=DP) * u_total(:, j, ik_eff)
      END DO

      ! Accumulate: H_KS += (1/Nk) * U^dag * diag(E) * U
      h_one_body = h_one_body &
          + MATMUL(CONJG(TRANSPOSE(u_total(:,:, ik_eff))), u_tmp) * weight_q
    END DO

    CALL mp_sum(h_one_body, inter_pool_comm)
    DEALLOCATE(u_tmp)

    ! -----------------------------------------------------------------------
    ! Compute V_Hxc in the Wannier basis and subtract from H_KS
    ! -----------------------------------------------------------------------
    CALL v_H_xc_wann()

    ! WRITE(stdout, *) 'Computed KS matrix in wannier basis', h_one_body

    h_one_body = h_one_body - v_hxc

    DEALLOCATE(u_total)

  END SUBROUTINE compute_one_body_matrix


  ! ===========================================================================
  !  Hartree + XC potential in the Wannier basis
  ! ===========================================================================

  SUBROUTINE v_H_xc_wann()
    !! Computes the Hartree + exchange-correlation potential matrix elements
    !! in the Wannier basis, including US/PAW non-local contributions.

    USE io_global,        ONLY : stdout, ionode
    USE constants,        ONLY : rytoev
    USE fft_base,         ONLY : dffts, dfftp
    USE fft_interfaces,   ONLY : fft_interpolate
    USE dfunct,           ONLY : newq
    USE klist,            ONLY : nkstot, ngk, igk_k, xk, nks
    USE gvect,            ONLY : ngm
    USE paw_variables,    ONLY : okpaw
    USE paw_onecenter,    ONLY : PAW_potential
    USE uspp,             ONLY : okvan, nkb, ijtoh, ofsbeta
    USE ions_base,        ONLY : nat, ityp, ntyp => nsp
    USE wvfct,            ONLY : nbnd, npwx, current_k
    USE scf,              ONLY : rho, rho_core, rhog_core, v, vrs, vltot, kedtau, &
                                  scf_type,create_scf_type,destroy_scf_type
    USE uspp_param,       ONLY : nh, nhm, upf
    USE lsda_mod,         ONLY : nspin, lsda, isk, current_spin
    USE control_kcw,      ONLY : nkstot_eff, spin_component, num_wann
    USE io_files,         ONLY : nwordwfc
    USE units_lr,         ONLY : iuwfc
    USE noncollin_module, ONLY : npol
    USE gvecs,            ONLY : doublegrid
    USE buffers,          ONLY : get_buffer
    USE two_body_int,     ONLY : becphi, compute_becpsi
    USE mp,               ONLY : mp_sum
    USE mp_pools,         ONLY : inter_pool_comm
    USE mp_bands,         ONLY : intra_bgrp_comm
    USE mp_images,        ONLY : intra_image_comm
    USE cell_base,        ONLY : omega
    USE ener,             ONLY : etxc, vtxc
    USE ldaU,             ONLY : eth
    USE extfield,         ONLY : etotefield
    USE two_body_int,     ONLY : nbnd_eff, iband_start
   
    IMPLICIT NONE

    INTEGER  :: is, npw, ik, ibnd, global_ik, ik_eff
    REAL(DP) :: weight_q, us_norm, paw_norm
    INTEGER, EXTERNAL :: global_kpoint_index

    REAL(DP) :: charge, ehartree, en_exc, vt_exc
    REAL(DP) :: ehart_l, etxc_l, vtxc_l, eth_l, charge_l, efield_l
    !! Throwaway energy outputs of the core-free v_of_rho call
    REAL(DP), ALLOCATABLE :: v_smooth(:,:)
    !! Core-free Hxc potential v_H[rho] + v_xc[rho|core=0] on the smooth grid
    REAL(DP), ALLOCATABLE :: zero_rc(:)
    COMPLEX(DP), ALLOCATABLE :: zero_rgc(:)
    !! Zero core charge (real / reciprocal space) for the core-free v_of_rho
    REAL(DP), ALLOCATABLE :: save_atc(:,:), save_ae(:,:)
    !! Saved AE/PS core charges, temporarily zeroed for the no-core PAW_potential
    REAL(DP), ALLOCATABLE :: d_paw(:,:,:)
    !! D^1_{ij} - \tilde{D}^1_{ij} (Hxc part, core-free -> frozen-core baseline kept in H_0)
    REAL(DP), ALLOCATABLE :: d_us(:,:,:,:)
    !! Integral of V_eff and Q_{nm}
    INTEGER :: nt, mmax
    ! --- diagnostics only ---
    REAL(DP), ALLOCATABLE :: d_diag(:,:,:)
    !! Discarded D from the full-core PAW_potential call (diagnostic only)
    REAL(DP), ALLOCATABLE :: e_cmp_full(:,:,:), e_cmp_nocore(:,:,:)
    !! Energy breakdown (nat, H/XC, AE/PS) with and without the frozen core
    REAL(DP), ALLOCATABLE :: vxc_full(:,:), vxc_nocore(:,:)
    !! Smooth XC potentials with and without the frozen core (dense grid)
    REAL(DP), ALLOCATABLE :: delta_vxc(:,:), delta_vxc_s(:,:)
    !! Delta v_xc = v_xc[rho+rho_core] - v_xc[rho] on dense / smooth grids
    REAL(DP), ALLOCATABLE :: d_q_delta(:,:,:,:), d_us_zero(:,:,:,:)
    !! Q contribution from delta_vxc and a zero US matrix for diagnostics
    REAL(DP), ALLOCATABLE :: d_paw_zero(:,:,:)
    !! Zero packed PAW matrix used to isolate the Q contribution
    REAL(DP) :: e_dum, etxc_full, etxc_nocore, vt_dummy
    REAL(DP) :: exc_ae_full, exc_ps_full, exc_ae_nc, exc_ps_nc
    COMPLEX(DP) :: psi(npwx * npol, nbnd)
    COMPLEX(DP) :: v_hxc_psi(npwx * npol, nbnd)
    COMPLEX(DP) :: d_ks(nbnd, nbnd)
    !! Matrix elements in KS basis (pseudo + US/PAW contributions)
    COMPLEX(DP) :: d_smooth_ks(nbnd, nbnd)
    COMPLEX(DP) :: d_q_ks(nbnd, nbnd)
    COMPLEX(DP) :: d_aeps_ks(nbnd, nbnd)
    !! KS-basis diagnostic matrices for the frozen-core XC correction
    COMPLEX(DP), ALLOCATABLE :: delta_smooth_diag(:,:), delta_q_diag(:,:)
    COMPLEX(DP), ALLOCATABLE :: delta_aeps_diag(:,:)
    !! Diagonal elements indexed by (KS band, global effective k point)
    COMPLEX(DP), ALLOCATABLE :: tmp_rot(:,:), tmp_res(:,:)
    COMPLEX(DP), ALLOCATABLE :: d_aux(:,:), d_tot(:,:)
    TYPE(scf_type) :: v_fake

    ! -----------------------------------------------------------------------
    ! Allocate workspace
    ! -----------------------------------------------------------------------
    ALLOCATE(d_us(nhm, nhm, nat, nspin))
    ALLOCATE(d_paw(nhm * (nhm + 1) / 2, nat, nspin))
    ALLOCATE(d_q_delta(nhm, nhm, nat, nspin))
    ALLOCATE(d_us_zero(nhm, nhm, nat, nspin))
    ALLOCATE(d_paw_zero(nhm * (nhm + 1) / 2, nat, nspin))
    ALLOCATE(d_diag(nhm * (nhm + 1) / 2, nat, nspin))
    ALLOCATE(tmp_rot(nbnd_eff, num_wann))
    ALLOCATE(tmp_res(num_wann, num_wann))
    ALLOCATE(d_aux(nhm, nbnd))
    ALLOCATE(d_tot(nhm, nhm))
    ALLOCATE(v_smooth(dffts%nnr, nspin))
    ALLOCATE(delta_vxc(dfftp%nnr, nspin))
    ALLOCATE(delta_vxc_s(dffts%nnr, nspin))
    ALLOCATE(delta_smooth_diag(nbnd, nkstot_eff))
    ALLOCATE(delta_q_diag(nbnd, nkstot_eff))
    ALLOCATE(delta_aeps_diag(nbnd, nkstot_eff))

    d_us              = 0.0_DP
    d_paw             = 0.0_DP
    d_q_delta         = 0.0_DP
    d_us_zero         = 0.0_DP
    d_paw_zero        = 0.0_DP
    d_diag            = 0.0_DP
    delta_smooth_diag = (0.0_DP, 0.0_DP)
    delta_q_diag      = (0.0_DP, 0.0_DP)
    delta_aeps_diag   = (0.0_DP, 0.0_DP)
    weight_q = 1.0_DP / nkstot_eff

    IF (.NOT. ALLOCATED(v%of_r))   CALL errore('v_H_xc_wann', 'potential v not allocated', 1)
    IF (.NOT. ALLOCATED(rho%of_r)) CALL errore('v_H_xc_wann', 'density rho not allocated', 1)
    IF (okpaw .AND. .NOT. ALLOCATED(rho%bec)) &
        CALL errore('v_H_xc_wann', 'PAW enabled but rho%bec is not allocated', 1)
    IF (okpaw .AND. .NOT. okvan) &
        CALL errore('v_H_xc_wann', 'okpaw=.true. but okvan=.false.: missing US Q_ij contribution', 1)

    ! -----------------------------------------------------------------------
    ! Core-free Hxc potential (Eq. 27 of the PAW paper): V_Hxc is built from
    !   v_H[rho] + v_xc[rho | rho_core = 0]
    ! -----------------------------------------------------------------------
    CALL create_scf_type(v_fake)
    ALLOCATE(zero_rc(dfftp%nnr), zero_rgc(ngm))
    zero_rc = 0.0_DP ; zero_rgc = (0.0_DP, 0.0_DP) ; efield_l = 0.0_DP

    CALL v_of_rho(rho, zero_rc, zero_rgc, ehart_l, etxc_l, vtxc_l, eth_l, &
                  efield_l, charge_l, v_fake)

    ! --- Diagnostic: construct delta v_xc explicitly on the dense grid.
    !     This is the part retained in the one-body Hamiltonian:
    !       delta v_xc = v_xc[rho+rho_core] - v_xc[rho].
    ALLOCATE(vxc_full(dfftp%nnr, nspin), vxc_nocore(dfftp%nnr, nspin))
    vxc_full = 0.0_DP ; vxc_nocore = 0.0_DP
    CALL v_xc(rho, rho_core, rhog_core, etxc_full, vt_dummy, vxc_full)
    CALL v_xc(rho, zero_rc, zero_rgc, etxc_nocore, vt_dummy, vxc_nocore)
    delta_vxc = vxc_full - vxc_nocore
    DEALLOCATE(vxc_full, vxc_nocore)
    DEALLOCATE(zero_rc, zero_rgc)

    WRITE(stdout, '(5X,A)') '--- XC energy diagnostics (Ry) ---'
    WRITE(stdout, '(5X,A,3ES18.9)') 'smooth: E_xc[n+n_c], E_xc[n], diff = ', &
        etxc_full, etxc_nocore, etxc_full - etxc_nocore

    ! Smooth grid (for vloc_psi)
    IF (doublegrid) THEN
      DO is = 1, nspin
        CALL fft_interpolate(dfftp, v_fake%of_r(:, is), dffts, v_smooth(:, is))
        CALL fft_interpolate(dfftp, delta_vxc(:, is), dffts, delta_vxc_s(:, is))
      END DO
    ELSE
      v_smooth(:,:) = v_fake%of_r(:,:)
      delta_vxc_s(:,:) = delta_vxc(:,:)
    END IF

    ! -----------------------------------------------------------------------
    ! Non-local US/PAW contributions
    ! -----------------------------------------------------------------------
    ! Augmentation (Q) term uses the same core-free potential on the dense grid.
    IF (okvan) CALL newq(v_fake%of_r, d_us, .TRUE.)
    ! Diagnostic Q contribution from the frozen-core XC correction.
    IF (okvan) CALL newq(delta_vxc, d_q_delta, .TRUE.)
    IF (okpaw) THEN
      ! One-center part: evaluate PAW_potential with the frozen core removed (v_xc[n1] instead of v_xc[n1+nc]) 
      ! Temporarily zero the AE/PS core charges, call PAW_potential, RESTORE them.
      ! --- Diagnostic: full-core one-center D, kept only for its XC energies.
      !     NB: e_cmp requires 'energy' to be present too (PAW_potential reads
      !     the local energy under the e_cmp guard), so pass both.
      ALLOCATE(e_cmp_full(nat,2,2), e_cmp_nocore(nat,2,2))
      e_cmp_full = 0.0_DP ; e_cmp_nocore = 0.0_DP
      CALL PAW_potential(rho%bec, d_diag, e_dum, e_cmp_full)

      mmax = MAXVAL(upf(1:ntyp)%mesh)
      ALLOCATE(save_atc(mmax, ntyp), save_ae(mmax, ntyp))
      save_atc = 0.0_DP ; save_ae = 0.0_DP
      DO nt = 1, ntyp
        IF (ALLOCATED(upf(nt)%rho_atc)) THEN
          save_atc(1:upf(nt)%mesh, nt) = upf(nt)%rho_atc(:)
          upf(nt)%rho_atc(:) = 0.0_DP
        END IF
        IF (ALLOCATED(upf(nt)%paw%ae_rho_atc)) THEN
          save_ae(1:upf(nt)%mesh, nt) = upf(nt)%paw%ae_rho_atc(:)
          upf(nt)%paw%ae_rho_atc(:) = 0.0_DP
        END IF
      END DO

      CALL PAW_potential(rho%bec, d_paw, e_dum, e_cmp_nocore)

      ! Restore the core charges
      DO nt = 1, ntyp
        IF (ALLOCATED(upf(nt)%rho_atc)) &
            upf(nt)%rho_atc(:) = save_atc(1:upf(nt)%mesh, nt)
        IF (ALLOCATED(upf(nt)%paw%ae_rho_atc)) &
            upf(nt)%paw%ae_rho_atc(:) = save_ae(1:upf(nt)%mesh, nt)
      END DO
      DEALLOCATE(save_atc, save_ae)

      ! --- Diagnostic: one-center XC energies (Ry), AE and PS separately.
      !     e_cmp(ia, XC=2, AE=1/PS=2) already carries the AE(+)/PS(-) sign, and
      !     is NOT reduced over atoms inside PAW_potential, so sum here.
      exc_ae_full =   SUM(e_cmp_full(:,2,1))
      exc_ps_full = - SUM(e_cmp_full(:,2,2))
      exc_ae_nc   =   SUM(e_cmp_nocore(:,2,1))
      exc_ps_nc   = - SUM(e_cmp_nocore(:,2,2))
      CALL mp_sum(exc_ae_full, intra_image_comm)
      CALL mp_sum(exc_ps_full, intra_image_comm)
      CALL mp_sum(exc_ae_nc,   intra_image_comm)
      CALL mp_sum(exc_ps_nc,   intra_image_comm)
      WRITE(stdout, '(5X,A,3ES18.9)') 'AE    : E_xc[n1+n_c], E_xc[n1], diff = ', &
          exc_ae_full, exc_ae_nc, exc_ae_full - exc_ae_nc
      WRITE(stdout, '(5X,A,3ES18.9)') 'PS    : E_xc[n1~+n_c~], E_xc[n1~], diff = ', &
          exc_ps_full, exc_ps_nc, exc_ps_full - exc_ps_nc
      WRITE(stdout, '(5X,A,ES18.9)')  'one-center (AE-PS) frozen-core XC     = ', &
          (exc_ae_full - exc_ae_nc) - (exc_ps_full - exc_ps_nc)
      DEALLOCATE(e_cmp_full, e_cmp_nocore)

      ! Full-core minus no-core: the Hartree pieces cancel, leaving the
      ! combined one-center AE-PS contribution to delta v_xc.
      d_diag = d_diag - d_paw
    END IF


    ! -----------------------------------------------------------------------
    ! Loop over k-points: build V_Hxc matrix and rotate to Wannier basis
    ! -----------------------------------------------------------------------
    v_hxc_psi = (0.0D0, 0.0D0)

    DO ik = 1, nks
      npw       = ngk(ik)
      current_k = ik
      current_spin = 1
      IF (lsda) current_spin = isk(ik)
      IF (lsda .AND. current_spin /= spin_component) CYCLE

      global_ik = global_kpoint_index(nkstot, ik)
      ik_eff    = global_ik - (spin_component - 1) * nkstot_eff

      CALL get_buffer(psi, nwordwfc, iuwfc, ik)

      ! ---------------------------------------------------------------
      ! Diagnostic smooth contribution:
      !   <psi_nk | v_xc[rho+rho_core] - v_xc[rho] | psi_nk>
      ! ---------------------------------------------------------------
      v_hxc_psi = (0.0D0, 0.0D0)
      CALL vloc_psi_k_acc(npwx * npol, npw, nbnd, psi, &
                          delta_vxc_s(:, current_spin), v_hxc_psi)
      CALL ZGEMM('C', 'N', nbnd, nbnd, npw * npol,   &
                  (1.0D0, 0.0D0), psi, npwx * npol,   &
                  v_hxc_psi, npwx * npol,              &
                  (0.0D0, 0.0D0), d_smooth_ks, nbnd)
      CALL mp_sum(d_smooth_ks, intra_bgrp_comm)
        
      ! Local (pseudo) contribution: V_Hxc |psi>
      v_hxc_psi = (0.0D0, 0.0D0)
      CALL vloc_psi_k_acc(npwx * npol, npw, nbnd, psi, v_smooth(:, current_spin), v_hxc_psi)

      ! KS-basis matrix elements: d_ks = <psi | V_Hxc | psi>
      CALL ZGEMM('C', 'N', nbnd, nbnd, npw * npol,   &
                  (1.0D0, 0.0D0), psi, npwx * npol,   &
                  v_hxc_psi, npwx * npol,              &
                  (0.0D0, 0.0D0), d_ks, nbnd)

      CALL mp_sum(d_ks, intra_bgrp_comm)

      ! WRITE(stdout, *) 'Computed local V_Hxc matrix elements in KS basis for k-point', &
      !    ik_eff, d_ks(1, 1), d_ks(2, 2)

      ! Add US / PAW non-local contributions
      IF (okvan .OR. okpaw) THEN
        CALL compute_becpsi(npw, igk_k(:, ik), xk(:, ik), psi, becphi)

        ! Q-only contribution to delta v_xc.
        d_q_ks = (0.0D0, 0.0D0)
        IF (okvan) &
          CALL add_paw(d_q_delta, d_paw_zero, becphi%k, d_q_ks, d_aux, d_tot)

        ! Combined one-center AE-PS contribution. d_diag is the difference
        ! between the full-core and no-core PAW_potential calls.
        d_aeps_ks = (0.0D0, 0.0D0)
        IF (okpaw) &
          CALL add_paw(d_us_zero, d_diag, becphi%k, d_aeps_ks, d_aux, d_tot)

        CALL add_paw(d_us, d_paw, becphi%k, d_ks, d_aux, d_tot)
      ELSE
        d_q_ks    = (0.0D0, 0.0D0)
        d_aeps_ks = (0.0D0, 0.0D0)
      END IF

      DO ibnd = 1, nbnd
        delta_smooth_diag(ibnd, ik_eff) = d_smooth_ks(ibnd, ibnd)
        delta_q_diag(ibnd, ik_eff)      = d_q_ks(ibnd, ibnd)
        delta_aeps_diag(ibnd, ik_eff)   = d_aeps_ks(ibnd, ibnd)
      END DO

      ! WRITE(stdout, *) 'Computed local V_Hxc in KS basis + PAW', d_ks(1, 1), d_ks(2, 2), d_ks(1, 2)

      ! Rotate to Wannier basis: V_wann = U^dag * V_ks * U
      CALL ZGEMM('N', 'N', nbnd_eff, num_wann, nbnd_eff, (1.0D0, 0.0D0), &
                  d_ks(iband_start, iband_start), nbnd,                                       &
                  u_total(:,:, ik_eff), nbnd_eff,                       &
                  (0.0D0, 0.0D0), tmp_rot, nbnd_eff)

      CALL ZGEMM('C', 'N', num_wann, num_wann, nbnd_eff, (1.0D0, 0.0D0), &
                  u_total(:,:, ik_eff), nbnd_eff,                           &
                  tmp_rot, nbnd_eff,                                        &
                  (0.0D0, 0.0D0), tmp_res, num_wann)

      ! WRITE(stdout, *) 'Computed local V_Hxc WF basis for k-point', &
      !     ik_eff, tmp_res(1, 1), tmp_res(2, 2), tmp_res(1, 2)

      v_hxc = v_hxc + weight_q * tmp_res
    END DO

    CALL mp_sum(v_hxc, inter_pool_comm)
    CALL mp_sum(delta_smooth_diag, inter_pool_comm)
    CALL mp_sum(delta_q_diag,      inter_pool_comm)
    CALL mp_sum(delta_aeps_diag,   inter_pool_comm)

    IF (ionode) THEN
      WRITE(stdout, '(/,5X,A)') '--- Delta v_xc diagonal matrix elements in the KS basis ---'
      WRITE(stdout, '(5X,A)') &
          '# ik_eff  band       smooth (Ry)          Q (Ry)           AE-PS (Ry)' // &
          '          total (Ry)          total (eV)'
      DO ik_eff = 1, nkstot_eff
        DO ibnd = 1, nbnd
          WRITE(stdout, '(5X,2I8,5ES20.10)') ik_eff, ibnd, &
              REAL(delta_smooth_diag(ibnd,ik_eff), DP), &
              REAL(delta_q_diag(ibnd,ik_eff), DP), &
              REAL(delta_aeps_diag(ibnd,ik_eff), DP), &
              REAL(delta_smooth_diag(ibnd,ik_eff) + delta_q_diag(ibnd,ik_eff) + &
                   delta_aeps_diag(ibnd,ik_eff), DP), &
              REAL(delta_smooth_diag(ibnd,ik_eff) + delta_q_diag(ibnd,ik_eff) + &
                   delta_aeps_diag(ibnd,ik_eff), DP) * rytoev
        END DO
      END DO
    END IF

    ! -----------------------------------------------------------------------
    ! Clean up
    ! -----------------------------------------------------------------------
    DEALLOCATE(d_us, d_paw, d_q_delta, d_us_zero, d_paw_zero, d_diag)
    DEALLOCATE(v_smooth, delta_vxc, delta_vxc_s)
    DEALLOCATE(delta_smooth_diag, delta_q_diag, delta_aeps_diag)
    DEALLOCATE(tmp_rot, tmp_res, d_aux, d_tot)
    CALL destroy_scf_type(v_fake)

  END SUBROUTINE v_H_xc_wann


  ! ===========================================================================
  !  US / PAW non-local D-matrix contribution
  ! ===========================================================================

  SUBROUTINE add_paw(d_us, d_paw, becphi, d_ks, d_aux, d_tot)
    !! Adds US/PAW non-local contributions (D_ij terms) to the KS-basis matrix.
    !! See Eq. 47 of Kresse et al., PRB 59, 1758 (1999).

    USE uspp_param,    ONLY : nh, nhm, upf
    USE uspp,          ONLY : okvan, nkb, ijtoh, ofsbeta
    USE ions_base,     ONLY : nat, ityp
    USE wvfct,         ONLY : nbnd
    USE lsda_mod,      ONLY : nspin, current_spin
    USE paw_variables, ONLY : okpaw

    IMPLICIT NONE

    REAL(DP),    INTENT(IN)    :: d_us(:,:,:,:)
    !! Integral of V_eff and Q_{nm}
    REAL(DP),    INTENT(IN)    :: d_paw(:,:,:)
    !! D^1_{ij} - \tilde{D}^1_{ij} (Hxc part only)
    COMPLEX(DP), INTENT(IN)    :: becphi(:,:)
    COMPLEX(DP), INTENT(INOUT) :: d_ks(nbnd, nbnd)
    !! Result matrix in KS basis
    COMPLEX(DP), INTENT(INOUT) :: d_aux(nhm, nbnd)
    !! Workspace for partial multiplication
    COMPLEX(DP), INTENT(INOUT) :: d_tot(nhm, nhm)
    !! Workspace for total D matrix

    INTEGER :: nt, ia, dim_ks, ijh, ih, jh

    dim_ks = nbnd

    DO ia = 1, nat
      nt = ityp(ia)
      IF (.NOT. upf(nt)%tvanp) CYCLE

      ! Build D_tot = D_us + D_paw (symmetric in ih, jh)
      ijh = 0
      DO ih = 1, nh(nt)
        DO jh = ih, nh(nt)
          ijh = ijh + 1
          IF (okpaw) THEN
            d_tot(ih, jh) = d_us(ih, jh, ia, current_spin) + d_paw(ijh, ia, current_spin)
          ELSE
            d_tot(ih, jh) = d_us(ih, jh, ia, current_spin)
          END IF
          d_tot(jh, ih) = d_tot(ih, jh)
        END DO
      END DO

      ! d_ks += <psi|beta> D_tot <beta|psi>
      ! Step 1: d_aux = D_tot * becphi_block
      CALL ZGEMM('N', 'N', nh(nt), dim_ks, nh(nt), (1.0D0, 0.0D0), &
                  d_tot, nhm,                                          &
                  becphi(ofsbeta(ia) + 1, 1), nkb,                     &
                  (0.0D0, 0.0D0), d_aux, nhm)

      ! Step 2: d_ks += becphi_block^H * d_aux
      CALL ZGEMM('C', 'N', dim_ks, dim_ks, nh(nt), (1.0D0, 0.0D0), &
                  becphi(ofsbeta(ia) + 1, 1), nkb,                    &
                  d_aux, nhm,                                          &
                  (1.0D0, 0.0D0), d_ks, dim_ks)
    END DO

  END SUBROUTINE add_paw


  ! ===========================================================================
  !  Output: one-body matrix element file
  ! ===========================================================================

  SUBROUTINE write_one_body(num_bands)
    !! Writes the one-body Hamiltonian and V_Hxc matrix elements to H_one_body.txt.

    USE io_global, ONLY : ionode
    USE scf,       ONLY : vrs, v
    USE fft_base,  ONLY : dfftp

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: num_bands

    INTEGER             :: iun_onebody, i_bnd, j_bnd, ir
    CHARACTER(LEN=1024) :: filename

    IF (.NOT. ionode) RETURN

    filename    = 'H_one_body.txt'
    iun_onebody = 239
    OPEN(iun_onebody, FILE=filename)

    ! --- h_one_body ---
    WRITE(iun_onebody, '(A, I5)') &
        '# One-body matrix elements h_ij, num_bands = ', num_bands
    WRITE(iun_onebody, '(A)') &
        '# i_bnd  j_bnd       Re(h_ij)              Im(h_ij)'

    DO j_bnd = 1, num_bands
      DO i_bnd = 1, num_bands
        WRITE(iun_onebody, '(2I5, 3X, 2ES24.16)') i_bnd, j_bnd, &
            REAL(h_one_body(i_bnd, j_bnd)), AIMAG(h_one_body(i_bnd, j_bnd))
      END DO
    END DO

    ! --- v_hxc ---
    WRITE(iun_onebody, '(A, I5)') &
        '# Hartree + XC potential matrix elements v_hxc_ij, num_bands = ', num_bands
    WRITE(iun_onebody, '(A)') &
        '# i_bnd  j_bnd       Re(v_hxc_ij)          Im(v_hxc_ij)'

    DO j_bnd = 1, num_bands
      DO i_bnd = 1, num_bands
        WRITE(iun_onebody, '(2I5, 3X, 2ES24.16)') i_bnd, j_bnd, &
            REAL(v_hxc(i_bnd, j_bnd)), AIMAG(v_hxc(i_bnd, j_bnd))
      END DO
    END DO
    
    CLOSE(iun_onebody)

  END SUBROUTINE write_one_body

  SUBROUTINE v_h( rhog, ehart, charge, v )
    !----------------------------------------------------------------------------
    !! Hartree potential VH(r) from n(G)
    !
    USE constants,         ONLY : fpi, e2
    USE kinds,             ONLY : DP
    USE fft_base,          ONLY : dfftp
    USE fft_rho,           ONLY : rho_g2r
    USE gvect,             ONLY : ngm, gg, gstart
    USE lsda_mod,          ONLY : nspin
    USE cell_base,         ONLY : omega, tpiba2
    USE control_flags,     ONLY : gamma_only
    USE mp_bands,          ONLY : intra_bgrp_comm
    USE mp,                ONLY : mp_sum
    USE martyna_tuckerman, ONLY : wg_corr_h, do_comp_mt
    USE esm,               ONLY : do_comp_esm, esm_hartree, esm_bc
    USE Coul_cut_2D,       ONLY : do_cutoff_2D, cutoff_2D, cutoff_hartree  
    !
    IMPLICIT NONE
    !
    COMPLEX(DP), INTENT(IN) :: rhog(ngm)
    !! the charge density in reciprocal space
    REAL(DP), INTENT(INOUT) :: v(dfftp%nnr,nspin)
    !! Hartree potential
    REAL(DP), INTENT(OUT) :: ehart
    !! Hartree energy
    REAL(DP), INTENT(OUT) :: charge
    !
    !  ... local variables
    !
    REAL(DP)              :: fac
    REAL(DP), ALLOCATABLE :: aux1(:,:), vh(:)
    REAL(DP)              :: rgtot_re, rgtot_im, eh_corr
    INTEGER               :: is, ig
    COMPLEX(DP), ALLOCATABLE :: aux(:), rgtot(:), vaux(:)
    INTEGER               :: nt
    !
    CALL start_clock( 'v_h' )
    !
    ALLOCATE( aux(dfftp%nnr), aux1(2,ngm), vh(dfftp%nnr) )
    charge = 0.D0
    !
    IF ( gstart == 2 ) THEN
       !
       charge = omega*REAL( rhog(1) )
       !
    ENDIF
    !
    CALL mp_sum( charge, intra_bgrp_comm )
    !
    ! ... calculate hartree potential in G-space (NB: V(G=0)=0 )
    !
    IF ( do_comp_esm .AND. ( esm_bc .NE. 'pbc' ) ) THEN
       !
       ! ... calculate modified Hartree potential for ESM
       !
       CALL esm_hartree( rhog, ehart, aux )
       !
    ELSE
       !
       ehart     = 0.D0
       aux1(:,:) = 0.D0
       !
       IF (do_cutoff_2D) THEN  !TS
          CALL cutoff_hartree(rhog(:), aux1, ehart)
       ELSE
  !$omp parallel do private( fac, rgtot_re, rgtot_im ), reduction(+:ehart)
          DO ig = gstart, ngm
             !
             fac = 1.D0 / gg(ig) 
             !
             rgtot_re = REAL(  rhog(ig) )
             rgtot_im = AIMAG( rhog(ig) )
             !
             ehart = ehart + ( rgtot_re**2 + rgtot_im**2 ) * fac
             !
             aux1(1,ig) = rgtot_re * fac
             aux1(2,ig) = rgtot_im * fac
             !
          ENDDO
  !$omp end parallel do
       ENDIF
       !
       fac = e2 * fpi / tpiba2
       !
       ehart = ehart * fac
       !
       aux1 = aux1 * fac
       !
       IF ( gamma_only ) THEN
          !
          ehart = ehart * omega
          !
       ELSE
          !
          ehart = ehart * 0.5D0 * omega
          !
       ENDIF
       !
       IF (do_comp_mt) THEN
          ALLOCATE( vaux(ngm), rgtot(ngm) )
          rgtot(:) = rhog(:)
          CALL wg_corr_h( omega, ngm, rgtot, vaux, eh_corr )
          aux1(1,1:ngm) = aux1(1,1:ngm) + REAL( vaux(1:ngm))
          aux1(2,1:ngm) = aux1(2,1:ngm) + AIMAG(vaux(1:ngm))
          ehart = ehart + eh_corr
          DEALLOCATE( rgtot, vaux )
       ENDIF
       !
       CALL mp_sum( ehart, intra_bgrp_comm )
       !
       aux(1:ngm) = CMPLX( aux1(1,1:ngm), aux1(2,1:ngm), KIND=DP )
       !
    ENDIF
    !
    ! ... transform Hartree potential to real space
    !
    CALL rho_g2r( dfftp, aux, vh )
    !
    ! ... add Hartree potential to the xc potential
    !
    IF ( nspin == 4 ) THEN
       !
       v(:,1) = v(:,1) + vh(:)
       !
    ELSE
       !
       DO is = 1, nspin
          !
          v(:,is) = v(:,is) + vh(:)
          !
       ENDDO
       !
    ENDIF
    !
    DEALLOCATE( aux, aux1, vh )
    !
    CALL stop_clock( 'v_h' )
    !
    RETURN
    !
  END SUBROUTINE v_h

  SUBROUTINE v_xc( rho, rho_core, rhog_core, etxc, vtxc, v )
    !----------------------------------------------------------------------------
    !! Exchange-Correlation potential from charge density.
    !
    USE kinds,            ONLY : DP
    USE constants,        ONLY : e2, eps8
    USE io_global,        ONLY : stdout
    USE fft_base,         ONLY : dfftp
    USE gvect,            ONLY : ngm
    USE lsda_mod,         ONLY : nspin
    USE cell_base,        ONLY : omega
    USE noncollin_module, ONLY : domag
    USE funct,            ONLY : nlc, dft_is_nonlocc
    USE scf,              ONLY : scf_type
    USE xc_lib,           ONLY : xc
    USE mp_bands,         ONLY : intra_bgrp_comm
    USE mp,               ONLY : mp_sum
    !
    IMPLICIT NONE
    !
    TYPE (scf_type), INTENT(INOUT) :: rho
    !! the valence charge
    REAL(DP), INTENT(IN) :: rho_core(dfftp%nnr)
    !! the core charge
    COMPLEX(DP), INTENT(IN) :: rhog_core(ngm)
    !! the core charge in reciprocal space
    REAL(DP), INTENT(OUT) :: v(dfftp%nnr,nspin)
    !! \(V_{xc}\) potential
    REAL(DP), INTENT(OUT) :: vtxc
    !! integral \(V_{xc}\cdot\text{rho}\)
    REAL(DP), INTENT(OUT) :: etxc
    !! \(E_{xc}\) energy
    !
    ! ... local variables
    !
    REAL(DP) :: rhoneg(2), vs
    REAL(DP) :: rhoup2, rhodw2, rhoneg1, rhoneg2
    REAL(DP) :: arho, amag, vtxc24
    REAL(DP), ALLOCATABLE :: ex(:), ec(:)
    REAL(DP), ALLOCATABLE :: vx(:,:), vc(:,:)
    ! In order:
      ! the absolute value of the total charge
      ! the absolute value of the magnetization
      ! zeta = amag / arhox
      ! local exchange energy
      ! local correlation energy
      ! local exchange potential
      ! local correlation potential
    INTEGER :: ir, ipol, dfftp_nnr
      ! counter on mesh points
      ! counter on polarization components
      ! number of mesh points (=dfftp%nnr)
    REAL(DP), PARAMETER :: vanishing_charge = 1.D-10, &
                           vanishing_mag    = 1.D-20
    !
    CALL start_clock( 'v_xc' )
    !
    dfftp_nnr = dfftp%nnr !to avoid unnecessary copies in acc loop
    !
    etxc = 0.D0 ;  rhoneg1 = 0.D0
    vtxc = 0.D0 ;  rhoneg2 = 0.D0
    !
    !$acc data copyin( rho_core, rhog_core, rho ) copyout( v )
    !$acc data copyin( rho%of_r, rho%of_g )
    !
    ALLOCATE( ex(dfftp%nnr), vx(dfftp%nnr,nspin) )
    ALLOCATE( ec(dfftp%nnr), vc(dfftp%nnr,nspin) )
    !$acc data create( ex, ec, vx, vc )
    !
    !$acc parallel loop
    DO ir = 1, dfftp_nnr
      rho%of_r(ir,1) = rho%of_r(ir,1) + rho_core(ir)
    ENDDO
    !
    IF ( nspin == 1 .OR. ( nspin == 4 .AND. .NOT. domag ) ) THEN
       ! ... spin-unpolarized case
       !
       CALL xc( dfftp_nnr, 1, 1, rho%of_r, ex, ec, vx, vc, gpu_args_=.TRUE. )
       !
       !$acc parallel loop reduction(+:etxc,vtxc,rhoneg1) present(rho)
       DO ir = 1, dfftp_nnr
          v(ir,1) = e2*( vx(ir,1) + vc(ir,1) )
          etxc = etxc + e2*( ex(ir) + ec(ir) )*rho%of_r(ir,1)
          rho%of_r(ir,1) = rho%of_r(ir,1) - rho_core(ir)
          vtxc = vtxc + v(ir,1)*rho%of_r(ir,1)
          IF (rho%of_r(ir,1) < 0.D0) rhoneg1 = rhoneg1-rho%of_r(ir,1)
       ENDDO
       !
       !
    ELSEIF ( nspin == 2 ) THEN
       ! ... spin-polarized case
       !
       CALL xc( dfftp_nnr, 2, 2, rho%of_r, ex, ec, vx, vc, gpu_args_=.TRUE. )
       !
       !$acc parallel loop reduction(+:etxc,vtxc,rhoneg1,rhoneg2) &
       !$acc&              present(rho)
       DO ir = 1, dfftp_nnr
          v(ir,1) = e2*( vx(ir,1) + vc(ir,1) )
          v(ir,2) = e2*( vx(ir,2) + vc(ir,2) )
          etxc = etxc + e2*( (ex(ir) + ec(ir))*rho%of_r(ir,1) )
          rho%of_r(ir,1) = rho%of_r(ir,1) - rho_core(ir)
          vtxc = vtxc + ( ( v(ir,1) + v(ir,2) )*rho%of_r(ir,1) + &
                          ( v(ir,1) - v(ir,2) )*rho%of_r(ir,2) )*0.5d0
          !
          rhoup2 = rho%of_r(ir,1)+rho%of_r(ir,2)
          rhodw2 = rho%of_r(ir,1)-rho%of_r(ir,2)
          IF (rhoup2 < 0.d0) rhoneg1 = rhoneg1 - rhoup2*0.5d0
          IF (rhodw2 < 0.d0) rhoneg2 = rhoneg2 - rhodw2*0.5d0
       ENDDO
       !
     ELSEIF ( nspin == 4 ) THEN
        ! ... noncollinear case
        !
        CALL xc( dfftp_nnr, 4, 2, rho%of_r, ex, ec, vx, vc, gpu_args_=.TRUE. )
        !
        !$acc parallel loop reduction(+:etxc,vtxc,rhoneg1,rhoneg2) present(rho)
        DO ir = 1, dfftp_nnr
           arho = ABS( rho%of_r(ir,1) )
           IF ( arho < vanishing_charge ) THEN
             v(ir,1) = 0.d0 ;  v(ir,2) = 0.d0
             v(ir,3) = 0.d0 ;  v(ir,4) = 0.d0
             CYCLE
           ENDIF
           vs = 0.5D0*( vx(ir,1) + vc(ir,1) - vx(ir,2) - vc(ir,2) )
           v(ir,1) = e2*( 0.5D0*( vx(ir,1) + vc(ir,1) + vx(ir,2) + vc(ir,2) ) )
           !
           amag = SQRT( rho%of_r(ir,2)**2 + rho%of_r(ir,3)**2 + rho%of_r(ir,4)**2 )
           IF ( amag > vanishing_mag ) THEN
              v(ir,2) = e2 * vs * rho%of_r(ir,2) / amag
              v(ir,3) = e2 * vs * rho%of_r(ir,3) / amag
              v(ir,4) = e2 * vs * rho%of_r(ir,4) / amag
              vtxc24 = v(ir,2) * rho%of_r(ir,2) + v(ir,3) * rho%of_r(ir,3) + &
                       v(ir,4) * rho%of_r(ir,4)
           ELSE
              v(ir,2) = 0.d0 ;  v(ir,3) = 0.d0 ;  v(ir,4) = 0.d0
              vtxc24 = 0.d0
           ENDIF
           etxc = etxc + e2*( ex(ir) + ec(ir) ) * arho
           !
           rho%of_r(ir,1) = rho%of_r(ir,1) - rho_core(ir)
           IF ( rho%of_r(ir,1) < 0.D0 )  rhoneg1 = rhoneg1 - rho%of_r(ir,1)
           IF (   amag / arho  > 1.D0 )  rhoneg2 = rhoneg2 + 1.D0/omega
           vtxc = vtxc + vtxc24 + v(ir,1) * rho%of_r(ir,1)
        ENDDO
        !
    ENDIF
    !
    !$acc end data
    DEALLOCATE( ex, vx )
    DEALLOCATE( ec, vc )
    !
    CALL mp_sum(  rhoneg1 , intra_bgrp_comm )
    CALL mp_sum(  rhoneg2 , intra_bgrp_comm )
    !
    rhoneg1 = rhoneg1 * omega / ( dfftp%nr1*dfftp%nr2*dfftp%nr3 )
    rhoneg2 = rhoneg2 * omega / ( dfftp%nr1*dfftp%nr2*dfftp%nr3 )
    !
    IF ( rhoneg1 > eps8 .OR. rhoneg2 > eps8 ) &
       WRITE( stdout,'(/,5X,"negative rho (up, down): ",2ES10.3)') rhoneg1, rhoneg2
    !
    ! ... energy terms, local-density contribution
    !
    vtxc = omega * vtxc / ( dfftp%nr1*dfftp%nr2*dfftp%nr3 )
    etxc = omega * etxc / ( dfftp%nr1*dfftp%nr2*dfftp%nr3 )
    !
    ! ... add gradient corrections (if any)
    !
    CALL gradcorr( rho%of_r, rho%of_g, rho_core, rhog_core, etxc, vtxc, v )
    !
    !$acc end data
    !$acc end data
    !
    ! ... to avoid NaN in some rare cases (see summations in subroutine delta_e)
    IF ( nspin==4 .AND. .NOT.domag ) v(:,2:nspin) = 0.D0
    !
    ! ... add non local corrections (if any)
    !
    IF ( dft_is_nonlocc() ) CALL nlc( rho%of_r, rho_core, nspin, etxc, vtxc, v )
    !
    CALL mp_sum(  vtxc , intra_bgrp_comm )
    CALL mp_sum(  etxc , intra_bgrp_comm )
    !
    CALL stop_clock( 'v_xc' )
    !
    RETURN
    !
  END SUBROUTINE v_xc
  !

END MODULE one_body_int
