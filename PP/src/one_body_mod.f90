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

  ! ---------------------------------------------------------------------------
  ! Three competing descriptions of the same core-valence physics, all in the
  ! Wannier basis and all kept OUT of h_one_body so they can be compared.
  !
  !   h_one_body = H_KS - v_H[n_v] - v_xc[n_v]
  !
  ! so h_one_body still carries +Delta_vxc as a DFT stand-in for core-valence
  ! exchange.  The CASCI Hamiltonian of the technical note instead wants
  !
  !   h_CAS = h_one_body - Delta_vxc - K_c
  !
  ! v_xc[n_c] is not a term in h at all: it is the linear-core estimate of the
  ! same physics, reported alongside for reference.
  ! ---------------------------------------------------------------------------

  COMPLEX(DP), ALLOCATABLE :: k_core(:,:)
  !! Frozen-core exchange K_c (Ry).  Enters h_CAS with a MINUS sign.

  COMPLEX(DP), ALLOCATABLE :: delta_vxc_w(:,:)
  !! Delta v_xc = v_xc[n_v+n_c] - v_xc[n_v] (Ry), total of smooth + Q + AE-PS.
  !! Enters h_CAS with a MINUS sign.

  COMPLEX(DP), ALLOCATABLE :: v_xc_core_w(:,:)
  !! v_xc[n_c]: XC potential evaluated on the core density alone, zero valence
  !! density (Ry), total of smooth + Q + AE-PS.  Diagnostic only.

  LOGICAL :: have_core_exchange = .FALSE.
  !! .TRUE. if K_c could actually be evaluated (PAW + GIPAW core orbitals)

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

  
    ! Frozen-core exchange K_c in the Wannier basis.
    IF (ALLOCATED(k_core)) DEALLOCATE(k_core)
    ALLOCATE(k_core(num_wann, num_wann))
    k_core = (0.0_DP, 0.0_DP)
    CALL core_exchange_wann(k_core)

    ! v_xc[n_c]: linear-core estimate of the same physics, own k-loop.
    IF (ALLOCATED(v_xc_core_w)) DEALLOCATE(v_xc_core_w)
    ALLOCATE(v_xc_core_w(num_wann, num_wann))
    v_xc_core_w = (0.0_DP, 0.0_DP)
    CALL v_xc_core(v_xc_core_w)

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

    INTEGER  :: is, npw, ik, ibnd, iw, global_ik, ik_eff
    REAL(DP) :: weight_q, us_norm, paw_norm
    INTEGER, EXTERNAL :: global_kpoint_index

    REAL(DP) :: charge, ehartree, en_exc, vt_exc
    REAL(DP) :: ehart_l, etxc_l, vtxc_l, eth_l, charge_l, efield_l
    !! Throwaway energy outputs of the core-free v_of_rho call
    REAL(DP), ALLOCATABLE :: v_smooth(:,:)
    !! Core-free Hxc potential v_H[rho] + v_xc[rho|core=0] on the smooth grid
    REAL(DP), ALLOCATABLE :: zero_rc(:)
    !! Zero core charge (real)
    COMPLEX(DP), ALLOCATABLE :: zero_rgc(:)
    !! Zero core charge (reciprocal space) for the core-free v_of_rho
    REAL(DP), ALLOCATABLE :: save_atc(:,:), save_ae(:,:)
    !! Saved AE/PS core charges, temporarily zeroed for the no-core PAW_potential
    REAL(DP), ALLOCATABLE :: d_paw(:,:,:)
    !! D^1_{ij} - \tilde{D}^1_{ij} (Hxc part, core-free -> frozen-core baseline kept in H_0)
    REAL(DP), ALLOCATABLE :: d_us(:,:,:,:)
    !! Integral of V_eff and Q_{nm}
    INTEGER :: nt, mmax
    
    ! --- Only for DEBUG ---
    REAL(DP), ALLOCATABLE :: d_diag(:,:,:)
    !! Discarded D from the full-core PAW_potential (diagnostic only)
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
    COMPLEX(DP), ALLOCATABLE :: delta_smooth_w(:,:), delta_q_w(:,:)
    COMPLEX(DP), ALLOCATABLE :: delta_aeps_w(:,:)
    !! Delta v_xc contributions rotated to the Wannier basis (k-averaged)
    COMPLEX(DP), ALLOCATABLE :: tmp_rot(:,:), tmp_res(:,:)
    COMPLEX(DP), ALLOCATABLE :: d_aux(:,:), d_tot(:,:)
    TYPE(scf_type) :: v_Hxc_val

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
    ALLOCATE(delta_smooth_w(num_wann, num_wann))
    ALLOCATE(delta_q_w(num_wann, num_wann))
    ALLOCATE(delta_aeps_w(num_wann, num_wann))

    d_us              = 0.0_DP
    d_paw             = 0.0_DP
    d_q_delta         = 0.0_DP
    d_us_zero         = 0.0_DP
    d_paw_zero        = 0.0_DP
    d_diag            = 0.0_DP
    delta_smooth_w = (0.0_DP, 0.0_DP)
    delta_q_w      = (0.0_DP, 0.0_DP)
    delta_aeps_w   = (0.0_DP, 0.0_DP)
    weight_q = 1.0_DP / nkstot_eff

    IF (.NOT. ALLOCATED(v%of_r))   CALL errore('v_H_xc_wann', 'potential v not allocated', 1)
    IF (.NOT. ALLOCATED(rho%of_r)) CALL errore('v_H_xc_wann', 'density rho not allocated', 1)
    IF (okpaw .AND. .NOT. ALLOCATED(rho%bec)) &
        CALL errore('v_H_xc_wann', 'PAW enabled but rho%bec is not allocated', 1)
    IF (okpaw .AND. .NOT. okvan) &
        CALL errore('v_H_xc_wann', 'okpaw=.true. but okvan=.false.: missing US Q_ij contribution', 1)

    
    ! Core-free Hxc potential: v_H[rho] + v_xc[rho | rho_core = 0]
    CALL create_scf_type(v_Hxc_val)
    ALLOCATE(zero_rc(dfftp%nnr), zero_rgc(ngm))
    zero_rc = 0.0_DP ; zero_rgc = (0.0_DP, 0.0_DP) ; efield_l = 0.0_DP

    CALL v_of_rho(rho, zero_rc, zero_rgc, ehart_l, etxc_l, vtxc_l, eth_l, &
                  efield_l, charge_l, v_Hxc_val)

    ! TO DEBUG ONLY : frozen core approx error in v_xc
    !!  delta v_xc = v_xc[rho+rho_core] - v_xc[rho].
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
    !END DEBUG


    ! Smooth grid (for vloc_psi)
    IF (doublegrid) THEN
      DO is = 1, nspin
        CALL fft_interpolate(dfftp, v_Hxc_val%of_r(:, is), dffts, v_smooth(:, is))
        ! DEBUG: delta v_xc on the smooth grid
        CALL fft_interpolate(dfftp, delta_vxc(:, is), dffts, delta_vxc_s(:, is))
      END DO
    ELSE
      v_smooth(:,:) = v_Hxc_val%of_r(:,:)
      delta_vxc_s(:,:) = delta_vxc(:,:)
    END IF

    ! US/PAW contributions
    ! Augmentation (Q) term uses the same core-free potential 
    IF (okvan) CALL newq(v_Hxc_val%of_r, d_us, .TRUE.)
    ! DEBUG: Q contribution from the frozen-core XC correction.
    IF (okvan) CALL newq(delta_vxc, d_q_delta, .TRUE.)
    
    IF (okpaw) THEN
      ! One-center part: evaluate PAW_potential with the frozen core removed (v_xc[n1] instead of v_xc[n1+nc]) 
      
      ! -- DEBUG: full-core one-center D, kept only for its XC energies.
      !     NB: e_cmp requires 'energy' to be present too 
      ALLOCATE(e_cmp_full(nat,2,2), e_cmp_nocore(nat,2,2))
      e_cmp_full = 0.0_DP ; e_cmp_nocore = 0.0_DP
      CALL PAW_potential(rho%bec, d_diag, e_dum, e_cmp_full, core=.TRUE.)

      ! Temporarily zero the AE/PS core charges, in order to not modify the PAW_potential 
      ! mmax = MAXVAL(upf(1:ntyp)%mesh)
      ! ALLOCATE(save_atc(mmax, ntyp), save_ae(mmax, ntyp))
      ! save_atc = 0.0_DP ; save_ae = 0.0_DP
      ! DO nt = 1, ntyp
      !   IF (ALLOCATED(upf(nt)%rho_atc)) THEN
      !     save_atc(1:upf(nt)%mesh, nt) = upf(nt)%rho_atc(:)
      !     upf(nt)%rho_atc(:) = 0.0_DP
      !   END IF
      !   IF (ALLOCATED(upf(nt)%paw%ae_rho_atc)) THEN
      !     save_ae(1:upf(nt)%mesh, nt) = upf(nt)%paw%ae_rho_atc(:)
      !     upf(nt)%paw%ae_rho_atc(:) = 0.0_DP
      !   END IF
      ! END DO
      ! ! CALL PAW with zero core
      CALL PAW_potential(rho%bec, d_paw, e_dum, e_cmp_nocore, core=.FALSE.)

      ! Restore the core charges (not needed: the core is now switched off
      ! inside PAW_potential via the 'core' argument, upf is left untouched)
      ! DO nt = 1, ntyp
      !   IF (ALLOCATED(upf(nt)%rho_atc)) &
      !       upf(nt)%rho_atc(:) = save_atc(1:upf(nt)%mesh, nt)
      !   IF (ALLOCATED(upf(nt)%paw%ae_rho_atc)) &
      !       upf(nt)%paw%ae_rho_atc(:) = save_ae(1:upf(nt)%mesh, nt)
      ! END DO
      ! DEALLOCATE(save_atc, save_ae)

      ! --- DEBUG: one-center XC energies (Ry), AE and PS separately.
      !     e_cmp(ia, XC=2, AE=1/PS=2) already carries the AE(+)/PS(-) sign
      !     here we sum over atoms ia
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

      ! paw terms: v_Hxc [n_v + n_c] - v_Hxc[n_v]. the Hartree pieces cancel
      d_diag = d_diag - d_paw
    END IF

    ! Loop over k-points: build V_Hxc matrix and rotate to Wannier basis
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

      ! DEBUG smooth contribution:
      !   <psi_nk | v_xc[rho+rho_core] - v_xc[rho] | psi_nk>
      v_hxc_psi = (0.0D0, 0.0D0)
      CALL vloc_psi_k_acc(npwx * npol, npw, nbnd, psi, &
                          delta_vxc_s(:, current_spin), v_hxc_psi)
      CALL ZGEMM('C', 'N', nbnd, nbnd, npw * npol,   &
                  (1.0D0, 0.0D0), psi, npwx * npol,   &
                  v_hxc_psi, npwx * npol,              &
                  (0.0D0, 0.0D0), d_smooth_ks, nbnd)
      CALL mp_sum(d_smooth_ks, intra_bgrp_comm)
      !END DEBUG
        
      ! Local (pseudo) contribution: V_Hxc [n_v] |psi>
      v_hxc_psi = (0.0D0, 0.0D0)
      CALL vloc_psi_k_acc(npwx * npol, npw, nbnd, psi, v_smooth(:, current_spin), v_hxc_psi)

      ! KS-basis matrix elements: d_ks = <psi | V_Hxc | psi>
      CALL ZGEMM('C', 'N', nbnd, nbnd, npw * npol,   &
                  (1.0D0, 0.0D0), psi, npwx * npol,   &
                  v_hxc_psi, npwx * npol,              &
                  (0.0D0, 0.0D0), d_ks, nbnd)

      CALL mp_sum(d_ks, intra_bgrp_comm)
      
      d_q_ks    = (0.0D0, 0.0D0)
      d_aeps_ks = (0.0D0, 0.0D0)
      ! Add US / PAW non-local contributions
      IF (okvan .OR. okpaw) THEN
        CALL compute_becpsi(npw, igk_k(:, ik), xk(:, ik), psi, becphi)

        ! DEBUG: 
        ! \int Q v_eff contribution to delta v_xc, d_paw = 0 
        CALL add_paw(d_q_delta, d_paw_zero, becphi%k, d_q_ks, d_aux, d_tot)
        ! PAW one-center AE-PS contribution, d_us = 0 
        IF (okpaw) &
          CALL add_paw(d_us_zero, d_diag, becphi%k, d_aeps_ks, d_aux, d_tot)
        !END DEBUG

        CALL add_paw(d_us, d_paw, becphi%k, d_ks, d_aux, d_tot)
      END IF

      ! DEBUG: rotate each Delta v_xc piece to the Wannier basis and accumulate
      ! over k-points, exactly as done below for the full V_Hxc (d_ks).
      CALL rotate_to_wann(d_smooth_ks, u_total(:,:, ik_eff), tmp_rot, tmp_res)
      delta_smooth_w = delta_smooth_w + weight_q * tmp_res

      CALL rotate_to_wann(d_q_ks, u_total(:,:, ik_eff), tmp_rot, tmp_res)
      delta_q_w = delta_q_w + weight_q * tmp_res

      CALL rotate_to_wann(d_aeps_ks, u_total(:,:, ik_eff), tmp_rot, tmp_res)
      delta_aeps_w = delta_aeps_w + weight_q * tmp_res
      !END DEBUG

      ! Rotate to Wannier basis: V_wann = U^dag * V_ks * U
      CALL ZGEMM('N', 'N', nbnd_eff, num_wann, nbnd_eff, (1.0D0, 0.0D0), &
                  d_ks(iband_start, iband_start), nbnd,                                       &
                  u_total(:,:, ik_eff), nbnd_eff,                       &
                  (0.0D0, 0.0D0), tmp_rot, nbnd_eff)

      CALL ZGEMM('C', 'N', num_wann, num_wann, nbnd_eff, (1.0D0, 0.0D0), &
                  u_total(:,:, ik_eff), nbnd_eff,                           &
                  tmp_rot, nbnd_eff,                                        &
                  (0.0D0, 0.0D0), tmp_res, num_wann)

      v_hxc = v_hxc + weight_q * tmp_res
    END DO

    CALL mp_sum(v_hxc, inter_pool_comm)
    CALL mp_sum(delta_smooth_w, inter_pool_comm)
    CALL mp_sum(delta_q_w,      inter_pool_comm)
    CALL mp_sum(delta_aeps_w,   inter_pool_comm)

    ! Keep the total: it is one of the three terms compared on output, and it
    ! is needed as a full matrix (K_c is not diagonal in the Wannier basis, so
    ! a diagonal-only comparison would hide differences in orbital mixing).
    IF (ALLOCATED(delta_vxc_w)) DEALLOCATE(delta_vxc_w)
    ALLOCATE(delta_vxc_w(num_wann, num_wann))
    delta_vxc_w = delta_smooth_w + delta_q_w + delta_aeps_w

    IF (ionode) THEN
      WRITE(stdout, '(/,5X,A)') &
          'DEBUG: Delta v_xc = v_xc[n+n_c] - v_xc[n], diagonal in the Wannier basis'
      WRITE(stdout, '(5X,A)') &
          '# iwann       smooth (Ry)          Q (Ry)           AE-PS (Ry)' // &
          '          total (Ry)          total (eV)'
      DO iw = 1, num_wann
        WRITE(stdout, '(5X,I8,5ES20.10)') iw, &
            REAL(delta_smooth_w(iw,iw), DP), &
            REAL(delta_q_w(iw,iw), DP), &
            REAL(delta_aeps_w(iw,iw), DP), &
            REAL(delta_smooth_w(iw,iw) + delta_q_w(iw,iw) + delta_aeps_w(iw,iw), DP), &
            REAL(delta_smooth_w(iw,iw) + delta_q_w(iw,iw) + delta_aeps_w(iw,iw), DP) * rytoev
      END DO
    END IF

    ! -----------------------------------------------------------------------
    ! Clean up
    ! -----------------------------------------------------------------------
    DEALLOCATE(d_us, d_paw, d_q_delta, d_us_zero, d_paw_zero, d_diag)
    DEALLOCATE(v_smooth, delta_vxc, delta_vxc_s)
    DEALLOCATE(delta_smooth_w, delta_q_w, delta_aeps_w)
    DEALLOCATE(tmp_rot, tmp_res, d_aux, d_tot)
    CALL destroy_scf_type(v_Hxc_val)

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



  SUBROUTINE rotate_to_wann(d_ks_in, u_k, tmp_rot, d_wann)
    !! Rotates a KS-basis matrix to the Wannier basis: W = U^dag * V * U,
    !! restricted to the effective band window starting at iband_start.

    USE wvfct,        ONLY : nbnd
    USE control_kcw,  ONLY : num_wann
    USE two_body_int, ONLY : nbnd_eff, iband_start

    IMPLICIT NONE

    COMPLEX(DP), INTENT(IN)    :: d_ks_in(nbnd, nbnd)
    !! Matrix in the KS basis
    COMPLEX(DP), INTENT(IN)    :: u_k(nbnd_eff, num_wann)
    !! Total rotation matrix at this k-point
    COMPLEX(DP), INTENT(INOUT) :: tmp_rot(nbnd_eff, num_wann)
    !! Workspace
    COMPLEX(DP), INTENT(OUT)   :: d_wann(num_wann, num_wann)
    !! Result in the Wannier basis

    CALL ZGEMM('N', 'N', nbnd_eff, num_wann, nbnd_eff, (1.0D0, 0.0D0), &
                d_ks_in(iband_start, iband_start), nbnd,               &
                u_k, nbnd_eff,                                         &
                (0.0D0, 0.0D0), tmp_rot, nbnd_eff)

    CALL ZGEMM('C', 'N', num_wann, num_wann, nbnd_eff, (1.0D0, 0.0D0), &
                u_k, nbnd_eff,                                         &
                tmp_rot, nbnd_eff,                                     &
                (0.0D0, 0.0D0), d_wann, num_wann)

  END SUBROUTINE rotate_to_wann


  ! ===========================================================================
  !  v_xc[n_c] : XC potential of the core density alone, in the Wannier basis
  ! ===========================================================================

  SUBROUTINE v_xc_core(v_core_w)
    !! Computes the matrix elements of \(v_{xc}[n_c]\) -- the exchange-correlation
    !! potential evaluated on the frozen core density with the valence density
    !! set to zero -- in the Wannier basis.
    !!
    !! This is the *linear-core* estimate of the core contribution to XC, to be
    !! compared with the exact nonlinear core correction
    !! \(\Delta v_{xc} = v_{xc}[n_v+n_c] - v_{xc}[n_v]\) and with the exact
    !! core-valence exchange \(K_c\).  It is a diagnostic: it is not a term of
    !! h_CAS and is never added to h_one_body.
    !!
    !! Assembled from the same three pieces as Delta v_xc:
    !!   smooth : v_xc(0, rho_core) on the dense grid, interpolated to smooth
    !!   Q      : \int Q_{ij} v_xc[n_c]        (newq)
    !!   AE-PS  : PAW_potential with becsum = 0 and core = .TRUE., so rho_lm
    !!            vanishes, the one-center Hartree term is identically zero and
    !!            PAW_xc_potential is evaluated at rho_core alone (AE core for
    !!            the AE part, pseudised core for the PS part).
    !!
    !! Note: for a GGA this evaluates the functional on a bare core density,
    !! where n_c -> 0 in the interstitial and the reduced gradient diverges.
    !! QE's gradcorr guards this, but the smooth piece may carry some numerical
    !! noise there; it should be negligible next to the AE-PS piece.

    USE io_global,        ONLY : stdout, ionode
    USE constants,        ONLY : rytoev
    USE fft_base,         ONLY : dffts, dfftp
    USE fft_interfaces,   ONLY : fft_interpolate
    USE dfunct,           ONLY : newq
    USE klist,            ONLY : nkstot, ngk, igk_k, xk, nks
    USE gvect,            ONLY : ngm
    USE paw_variables,    ONLY : okpaw
    USE paw_onecenter,    ONLY : PAW_potential
    USE uspp,             ONLY : okvan, nkb
    USE uspp_param,       ONLY : nh, nhm, upf
    USE ions_base,        ONLY : nat, ityp
    USE wvfct,            ONLY : nbnd, npwx, current_k
    USE scf,              ONLY : rho_core, rhog_core, scf_type, &
                                 create_scf_type, destroy_scf_type
    USE lsda_mod,         ONLY : nspin, lsda, isk, current_spin
    USE control_kcw,      ONLY : nkstot_eff, spin_component, num_wann
    USE io_files,         ONLY : nwordwfc
    USE units_lr,         ONLY : iuwfc
    USE noncollin_module, ONLY : npol
    USE gvecs,            ONLY : doublegrid
    USE buffers,          ONLY : get_buffer
    USE two_body_int,     ONLY : becphi, compute_becpsi, nbnd_eff
    USE mp,               ONLY : mp_sum
    USE mp_pools,         ONLY : inter_pool_comm
    USE mp_bands,         ONLY : intra_bgrp_comm

    IMPLICIT NONE

    COMPLEX(DP), INTENT(OUT) :: v_core_w(num_wann, num_wann)
    !! v_xc[n_c] in the Wannier basis (Ry), total of the three pieces

    INTEGER  :: is, ik, iw, npw, global_ik, ik_eff
    REAL(DP) :: weight_q, etxc_c, vtxc_c
    INTEGER, EXTERNAL :: global_kpoint_index

    REAL(DP),    ALLOCATABLE :: v_core_r(:,:), v_core_s(:,:)
    REAL(DP),    ALLOCATABLE :: d_q_core(:,:,:,:), d_us_zero(:,:,:,:)
    REAL(DP),    ALLOCATABLE :: d_paw_core(:,:,:), d_paw_zero(:,:,:)
    REAL(DP),    ALLOCATABLE :: bec_zero(:,:,:), e_cmp_core(:,:,:)
    COMPLEX(DP), ALLOCATABLE :: psi(:,:), v_psi(:,:)
    COMPLEX(DP), ALLOCATABLE :: d_smooth_ks(:,:), d_q_ks(:,:), d_aeps_ks(:,:)
    COMPLEX(DP), ALLOCATABLE :: w_smooth(:,:), w_q(:,:), w_aeps(:,:)
    COMPLEX(DP), ALLOCATABLE :: d_aux(:,:), d_tot(:,:)
    COMPLEX(DP), ALLOCATABLE :: tmp_rot(:,:), tmp_res(:,:)
    TYPE(scf_type) :: rho_zero
    REAL(DP) :: e_dum

    v_core_w = (0.0_DP, 0.0_DP)

    CALL start_clock('v_xc_core')

    weight_q = 1.0_DP / nkstot_eff

    ALLOCATE(v_core_r(dfftp%nnr, nspin), v_core_s(dffts%nnr, nspin))
    ALLOCATE(d_q_core(nhm, nhm, nat, nspin), d_us_zero(nhm, nhm, nat, nspin))
    ALLOCATE(d_paw_core(nhm*(nhm+1)/2, nat, nspin))
    ALLOCATE(d_paw_zero(nhm*(nhm+1)/2, nat, nspin))
    ALLOCATE(bec_zero(nhm*(nhm+1)/2, nat, nspin))
    v_core_r = 0.0_DP ; v_core_s = 0.0_DP
    d_q_core = 0.0_DP ; d_us_zero = 0.0_DP
    d_paw_core = 0.0_DP ; d_paw_zero = 0.0_DP ; bec_zero = 0.0_DP

    ! --- smooth: v_xc evaluated at (rho = 0) + rho_core ---
    CALL create_scf_type(rho_zero)
    rho_zero%of_r = 0.0_DP
    rho_zero%of_g = (0.0_DP, 0.0_DP)
    CALL v_xc(rho_zero, rho_core, rhog_core, etxc_c, vtxc_c, v_core_r)
    CALL destroy_scf_type(rho_zero)

    IF (doublegrid) THEN
      DO is = 1, nspin
        CALL fft_interpolate(dfftp, v_core_r(:, is), dffts, v_core_s(:, is))
      END DO
    ELSE
      v_core_s(:,:) = v_core_r(:,:)
    END IF

    ! --- Q term ---
    IF (okvan) CALL newq(v_core_r, d_q_core, .TRUE.)

    ! --- one-center AE-PS: zero becsum => no valence density, no Hartree ---
    IF (okpaw) THEN
      ALLOCATE(e_cmp_core(nat, 2, 2))
      e_cmp_core = 0.0_DP
      CALL PAW_potential(bec_zero, d_paw_core, e_dum, e_cmp_core, core=.TRUE.)
      DEALLOCATE(e_cmp_core)
    END IF

    IF (ionode) WRITE(stdout, '(/,5X,A,ES18.9)') &
        'v_xc[n_c]: smooth E_xc[n_c] (Ry) = ', etxc_c

    ! --- rotate to the Wannier basis ---
    ALLOCATE(psi(npwx*npol, nbnd), v_psi(npwx*npol, nbnd))
    ALLOCATE(d_smooth_ks(nbnd, nbnd), d_q_ks(nbnd, nbnd), d_aeps_ks(nbnd, nbnd))
    ALLOCATE(d_aux(nhm, nbnd), d_tot(nhm, nhm))
    ALLOCATE(tmp_rot(nbnd_eff, num_wann), tmp_res(num_wann, num_wann))
    ALLOCATE(w_smooth(num_wann, num_wann), w_q(num_wann, num_wann))
    ALLOCATE(w_aeps(num_wann, num_wann))
    w_smooth = (0.0_DP, 0.0_DP) ; w_q = (0.0_DP, 0.0_DP)
    w_aeps   = (0.0_DP, 0.0_DP)

    DO ik = 1, nks
      npw       = ngk(ik)
      current_k = ik
      current_spin = 1
      IF (lsda) current_spin = isk(ik)
      IF (lsda .AND. current_spin /= spin_component) CYCLE

      global_ik = global_kpoint_index(nkstot, ik)
      ik_eff    = global_ik - (spin_component - 1) * nkstot_eff

      CALL get_buffer(psi, nwordwfc, iuwfc, ik)

      ! smooth
      v_psi = (0.0_DP, 0.0_DP)
      CALL vloc_psi_k_acc(npwx*npol, npw, nbnd, psi, v_core_s(:, current_spin), v_psi)
      CALL ZGEMM('C', 'N', nbnd, nbnd, npw*npol, (1.0D0, 0.0D0), &
                  psi, npwx*npol, v_psi, npwx*npol, (0.0D0, 0.0D0), d_smooth_ks, nbnd)
      CALL mp_sum(d_smooth_ks, intra_bgrp_comm)

      ! Q and AE-PS
      d_q_ks    = (0.0_DP, 0.0_DP)
      d_aeps_ks = (0.0_DP, 0.0_DP)
      IF (okvan .OR. okpaw) THEN
        CALL compute_becpsi(npw, igk_k(:, ik), xk(:, ik), psi, becphi)
        CALL add_paw(d_q_core, d_paw_zero, becphi%k, d_q_ks, d_aux, d_tot)
        IF (okpaw) &
          CALL add_paw(d_us_zero, d_paw_core, becphi%k, d_aeps_ks, d_aux, d_tot)
      END IF

      CALL rotate_to_wann(d_smooth_ks, u_total(:,:, ik_eff), tmp_rot, tmp_res)
      w_smooth = w_smooth + weight_q * tmp_res

      CALL rotate_to_wann(d_q_ks, u_total(:,:, ik_eff), tmp_rot, tmp_res)
      w_q = w_q + weight_q * tmp_res

      CALL rotate_to_wann(d_aeps_ks, u_total(:,:, ik_eff), tmp_rot, tmp_res)
      w_aeps = w_aeps + weight_q * tmp_res
    END DO

    CALL mp_sum(w_smooth, inter_pool_comm)
    CALL mp_sum(w_q,      inter_pool_comm)
    CALL mp_sum(w_aeps,   inter_pool_comm)

    v_core_w = w_smooth + w_q + w_aeps

    IF (ionode) THEN
      WRITE(stdout, '(/,5X,A)') &
          'v_xc[n_c] = v_xc evaluated on the core density alone, Wannier basis'
      WRITE(stdout, '(5X,A)') &
          '# iwann       smooth (Ry)          Q (Ry)           AE-PS (Ry)' // &
          '          total (Ry)          total (eV)'
      DO iw = 1, num_wann
        WRITE(stdout, '(5X,I8,5ES20.10)') iw, &
            REAL(w_smooth(iw,iw), DP), &
            REAL(w_q(iw,iw), DP), &
            REAL(w_aeps(iw,iw), DP), &
            REAL(v_core_w(iw,iw), DP), &
            REAL(v_core_w(iw,iw), DP) * rytoev
      END DO
    END IF

    DEALLOCATE(psi, v_psi, d_smooth_ks, d_q_ks, d_aeps_ks)
    DEALLOCATE(d_aux, d_tot, tmp_rot, tmp_res)
    DEALLOCATE(w_smooth, w_q, w_aeps)
    DEALLOCATE(v_core_r, v_core_s, d_q_core, d_us_zero)
    DEALLOCATE(d_paw_core, d_paw_zero, bec_zero)

    CALL stop_clock('v_xc_core')

  END SUBROUTINE v_xc_core


  ! ===========================================================================
  !  Frozen-core exchange K_c : atomic (one-center) kernel
  ! ===========================================================================

  SUBROUTINE core_exchange_dij(nt, xij)
    !! Atomic core-valence exchange kernel for pseudopotential type \(nt\):
    !!
    !!   X^a_{ij} = sum_c sum_{m_c} sum_{LM} 4pi/(2L+1)
    !!              ap(LM,lm_i,lm_c) ap(LM,lm_j,lm_c) R^L(n_i c; c n_j)
    !!
    !!   R^L(ic;cj) = e2 \int\int dr dr' [phi_i u_c](r) r_<^L/r_>^{L+1}
    !!                                   [phi_j u_c](r')
    !!
    !! Contracted with \(\langle\tilde\Psi_p|\beta_i\rangle\) this gives
    !! \((K_c)_{pq} = \sum_c (pc|cq)\), Eq. (8)-(9) of the CASCI note.
    !!
    !! Since QE PAW datasets carry no pseudo core orbital, \(\tilde\psi_c\equiv 0\)
    !! and Appendix B of Xu & Holzwarth applies exactly: the smooth term and the
    !! one-center pseudo term both reduce to the compensation-charge interaction
    !! M^{aL}_{ic;cj} and cancel identically (their Eq. B4), leaving the pure
    !! all-electron one-center integral of their Eq. B5.  So "AE only" here is
    !! the exact PAW result, not an approximation -- provided the core orbitals
    !! are contained in the augmentation sphere (checked by
    !! \(\texttt{core_orbital_diagnostics}\)).
    !!
    !! Angular algebra is done through the \(\texttt{ap}\) Gauss coefficients
    !! rather than 3j symbols, so it is by construction consistent with
    !! \(\texttt{PAW_rho_lm_ij}\); the m_c sum then reproduces the analytic
    !! \((2l_c+1)(l_i L l_c;000)^2\) factor and forces \(\delta_{lm_i,lm_j}\).
    !!
    !! Units: Ry.  A single factor e2 is applied here, in the radial integral.

    USE constants,  ONLY : e2, fpi
    USE atom,       ONLY : rgrid, msh
    USE radial_grids, ONLY : hartree
    USE uspp_param, ONLY : nh, upf, lmaxkb
    USE uspp,       ONLY : indv, nhtolm, ap, lpx, lpl, nlx
    USE io_global,  ONLY : stdout

    IMPLICIT NONE

    INTEGER,  INTENT(IN)  :: nt
    !! pseudopotential type
    REAL(DP), INTENT(OUT) :: xij(nh(nt), nh(nt))
    !! atomic core-valence exchange matrix (Ry)

    INTEGER  :: mesh, ncore, nbeta, lmaxl
    INTEGER  :: ic, lc, mc, lm_c, nb_i, nb_j, lj, ll
    INTEGER  :: ih, jh, lm_i, lm_j, lp, lm, k
    REAL(DP) :: e, s
    REAL(DP), ALLOCATABLE :: rl(:,:,:,:)   ! Slater integrals R^L(nb_i,nb_j,ic,L)
    REAL(DP), ALLOCATABLE :: f(:), vh(:), aux(:)

    xij = 0.0_DP

    IF (.NOT. upf(nt)%tpawp)              RETURN
    IF (.NOT. upf(nt)%has_gipaw)          RETURN
    IF (upf(nt)%gipaw_ncore_orbitals <= 0) RETURN
    IF (.NOT. ALLOCATED(upf(nt)%aewfc)) &
        CALL errore('core_exchange_dij', 'AE partial waves missing in UPF', nt)

    mesh  = rgrid(nt)%mesh
    ncore = upf(nt)%gipaw_ncore_orbitals
    nbeta = upf(nt)%nbeta

    IF (upf(nt)%mesh /= mesh) &
        CALL errore('core_exchange_dij', 'upf mesh /= rgrid mesh', nt)

    ! Largest multipole needed: L <= l_valence + l_core
    lmaxl = upf(nt)%lmax
    DO ic = 1, ncore
      lmaxl = MAX(lmaxl, upf(nt)%lmax + NINT(upf(nt)%gipaw_core_orbital_l(ic)))
    END DO

    ! aainit() is called as aainit(lmaxkb+1), so ap/lpx/lpl are only tabulated
    ! for lm indices up to (lmaxkb+1)**2.  A core l beyond the projector l range
    ! would silently produce zero angular factors instead of an error, so refuse
    ! rather than return a quietly wrong K_c.  (Deep cores are s/p, and any
    ! dataset with d projectors has lmaxkb >= 2, so this should never fire.)
    DO ic = 1, ncore
      lc = NINT(upf(nt)%gipaw_core_orbital_l(ic))
      IF (lc > lmaxkb .OR. (lc + 1)**2 > nlx) &
          CALL errore('core_exchange_dij', 'core l exceeds tabulated ap range', nt)
    END DO

    ALLOCATE(rl(nbeta, nbeta, ncore, 0:lmaxl))
    ALLOCATE(f(mesh), vh(mesh), aux(mesh))
    rl = 0.0_DP

    ! -----------------------------------------------------------------------
    ! Radial Slater integrals.  hartree() returns
    !     vh(r) = \int dr' f(r') r_<^L / r_>^{L+1}
    ! so no 4pi/(2L+1) is applied here -- that factor belongs to the angular
    ! assembly below.  hartree() insists on the full grid, so f is built on
    ! 1:mesh but zeroed beyond msh(nt) (r > 10 bohr) to keep the possibly
    ! divergent tail of an unbound AE partial wave out of the integral; u_c is
    ! numerically zero well before that anyway.
    ! -----------------------------------------------------------------------
    DO ic = 1, ncore
      lc = NINT(upf(nt)%gipaw_core_orbital_l(ic))

      DO nb_j = 1, nbeta
        lj = upf(nt)%lll(nb_j)

        f = 0.0_DP
        DO k = 1, msh(nt)
          f(k) = upf(nt)%aewfc(k, nb_j) * upf(nt)%gipaw_core_orbital(k, ic)
        END DO

        DO ll = 0, lj + lc
          ! f ~ r^(l_j+l_c+2) at small r; hartree needs nst-L-1 > 0, always true
          CALL hartree(ll, lj + lc + 2, mesh, rgrid(nt), f, vh)

          DO nb_i = 1, nbeta
            aux = 0.0_DP
            DO k = 1, msh(nt)
              aux(k) = upf(nt)%aewfc(k, nb_i) * upf(nt)%gipaw_core_orbital(k, ic) * vh(k)
            END DO
            CALL simpson(msh(nt), aux, rgrid(nt)%rab, e)
            rl(nb_i, nb_j, ic, ll) = e2 * e
          END DO
        END DO
      END DO
    END DO

    ! -----------------------------------------------------------------------
    ! Angular assembly.  Summing m_c over the closed core shell makes the
    ! result diagonal in lm and independent of m -- a useful internal check.
    ! -----------------------------------------------------------------------
    DO ih = 1, nh(nt)
      lm_i = nhtolm(ih, nt)
      nb_i = indv(ih, nt)

      DO jh = 1, nh(nt)
        lm_j = nhtolm(jh, nt)
        nb_j = indv(jh, nt)

        s = 0.0_DP
        DO ic = 1, ncore
          lc = NINT(upf(nt)%gipaw_core_orbital_l(ic))

          DO mc = 1, 2*lc + 1
            lm_c = lc*lc + mc

            DO lp = 1, lpx(lm_i, lm_c)
              lm = lpl(lm_i, lm_c, lp)
              ll = INT(SQRT(DBLE(lm - 1)))     ! lm = L**2 + M, L from zero
              IF (ll > lmaxl) CYCLE
              s = s + fpi / DBLE(2*ll + 1)                &
                        * ap(lm, lm_i, lm_c) * ap(lm, lm_j, lm_c) &
                        * rl(nb_i, nb_j, ic, ll)
            END DO
          END DO
        END DO

        xij(ih, jh) = s
      END DO
    END DO

    DEALLOCATE(rl, f, vh, aux)

  END SUBROUTINE core_exchange_dij


  SUBROUTINE core_orbital_diagnostics(nt)
    !! Reports, per core orbital, the norm of u_c and the charge leaking outside
    !! the augmentation radius.  The AE-only form of K_c assumes the core is
    !! contained in the sphere (\(\tilde\psi_c\equiv 0\)); a large leak means
    !! that assumption is breaking down.

    USE atom,       ONLY : rgrid, msh
    USE uspp_param, ONLY : upf
    USE io_global,  ONLY : stdout, ionode

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nt

    INTEGER  :: ic, lc, k, irc
    REAL(DP) :: rc, qtot, qin, qout
    REAL(DP), ALLOCATABLE :: aux(:)

    IF (.NOT. ionode) RETURN
    IF (.NOT. upf(nt)%tpawp) RETURN

    IF (.NOT. upf(nt)%has_gipaw .OR. upf(nt)%gipaw_ncore_orbitals <= 0) THEN
      WRITE(stdout, '(5X,A,I3,A)') 'K_c: type ', nt, ' ('//TRIM(upf(nt)%psd)// &
          ') has no GIPAW core orbitals -> no core-valence exchange for this type'
      RETURN
    END IF

    ! Augmentation radius: prefer the PAW raug index, fall back on kkbeta
    irc = upf(nt)%paw%iraug
    IF (irc <= 0 .OR. irc > msh(nt)) irc = upf(nt)%kkbeta
    IF (irc <= 0 .OR. irc > msh(nt)) irc = msh(nt)
    rc = rgrid(nt)%r(irc)

    ALLOCATE(aux(rgrid(nt)%mesh))

    WRITE(stdout, '(/,5X,A,I3,A,F8.4,A)') &
        'K_c core-orbital diagnostics, type ', nt, ' ('//TRIM(upf(nt)%psd)// &
        '), r_aug = ', rc, ' bohr'
    WRITE(stdout, '(5X,A)') &
        '  orbital   l      int u_c^2 dr      charge outside r_aug'

    DO ic = 1, upf(nt)%gipaw_ncore_orbitals
      lc = NINT(upf(nt)%gipaw_core_orbital_l(ic))

      aux = 0.0_DP
      DO k = 1, msh(nt)
        aux(k) = upf(nt)%gipaw_core_orbital(k, ic)**2
      END DO
      CALL simpson(msh(nt), aux, rgrid(nt)%rab, qtot)

      ! simpson needs an odd number of points
      k = irc
      IF (MOD(k, 2) == 0) k = k - 1
      CALL simpson(k, aux, rgrid(nt)%rab, qin)
      qout = qtot - qin

      WRITE(stdout, '(5X,A10,I4,2ES22.10)') &
          TRIM(upf(nt)%gipaw_core_orbital_el(ic)), lc, qtot, qout
    END DO

    DEALLOCATE(aux)

  END SUBROUTINE core_orbital_diagnostics


  ! ===========================================================================
  !  Frozen-core exchange K_c : KS basis, then Wannier basis
  ! ===========================================================================

  SUBROUTINE core_exchange_wann(k_core_w)
    !! Builds the atomic K_c kernel for every PAW type, contracts it with
    !! \(\langle\beta|\psi\rangle\) to get the KS-basis matrix, rotates to the
    !! Wannier basis and averages over k-points.
    !!
    !! Returns \(+K_c\); the caller decides the sign.  In the CASCI note the
    !! Hamiltonian carries \(-K_c\) (their Eq. 9: no factor of two, one
    !! same-spin exchange term per closed-shell spatial core orbital), so the
    !! closed-shell core makes this spin-independent.

    USE io_global,        ONLY : stdout, ionode
    USE constants,        ONLY : rytoev
    USE klist,            ONLY : nkstot, ngk, igk_k, xk, nks
    USE paw_variables,    ONLY : okpaw
    USE uspp,             ONLY : nkb
    USE uspp_param,       ONLY : nh, nhm, upf
    USE ions_base,        ONLY : nat, ityp, ntyp => nsp
    USE wvfct,            ONLY : nbnd, npwx, current_k
    USE lsda_mod,         ONLY : nspin, lsda, isk, current_spin
    USE control_kcw,      ONLY : nkstot_eff, spin_component, num_wann, kcw_iverbosity
    USE io_files,         ONLY : nwordwfc
    USE units_lr,         ONLY : iuwfc
    USE noncollin_module, ONLY : npol
    USE buffers,          ONLY : get_buffer
    USE two_body_int,     ONLY : becphi, compute_becpsi, nbnd_eff
    USE uspp,             ONLY : indv, nhtolm
    USE mp,               ONLY : mp_sum
    USE mp_pools,         ONLY : inter_pool_comm

    IMPLICIT NONE

    COMPLEX(DP), INTENT(OUT) :: k_core_w(num_wann, num_wann)
    !! K_c in the Wannier basis (Ry)

    INTEGER  :: nt, ia, ih, jh, ijh, ik, iw, npw, global_ik, ik_eff
    REAL(DP) :: weight_q, asym
    LOGICAL  :: any_core
    INTEGER, EXTERNAL :: global_kpoint_index

    REAL(DP),    ALLOCATABLE :: xij(:,:)
    REAL(DP),    ALLOCATABLE :: d_core(:,:,:), d_us_zero(:,:,:,:)
    COMPLEX(DP), ALLOCATABLE :: psi(:,:), d_ks(:,:)
    COMPLEX(DP), ALLOCATABLE :: d_aux(:,:), d_tot(:,:)
    COMPLEX(DP), ALLOCATABLE :: tmp_rot(:,:), tmp_res(:,:)

    k_core_w           = (0.0_DP, 0.0_DP)
    have_core_exchange = .FALSE.

    IF (.NOT. okpaw) THEN
      IF (ionode) WRITE(stdout, '(/,5X,A)') &
          'K_c: not a PAW calculation, frozen-core exchange skipped'
      RETURN
    END IF

    CALL start_clock('core_exch')

    weight_q = 1.0_DP / nkstot_eff

    ALLOCATE(d_core(nhm*(nhm + 1)/2, nat, nspin))
    ALLOCATE(d_us_zero(nhm, nhm, nat, nspin))
    d_core    = 0.0_DP
    d_us_zero = 0.0_DP

    ! -----------------------------------------------------------------------
    ! Atomic kernel, once per type, packed into the triangular add_paw layout.
    ! Closed-shell core => identical for both spin channels.
    ! -----------------------------------------------------------------------
    any_core = .FALSE.

    DO nt = 1, ntyp
      CALL core_orbital_diagnostics(nt)
    END DO

    DO ia = 1, nat
      nt = ityp(ia)
      IF (.NOT. upf(nt)%tpawp) CYCLE
      IF (.NOT. upf(nt)%has_gipaw) CYCLE
      IF (upf(nt)%gipaw_ncore_orbitals <= 0) CYCLE

      ALLOCATE(xij(nh(nt), nh(nt)))
      CALL core_exchange_dij(nt, xij)

      ! Sanity: the m_c sum must leave a symmetric matrix
      asym = 0.0_DP
      DO ih = 1, nh(nt)
        DO jh = 1, nh(nt)
          asym = MAX(asym, ABS(xij(ih, jh) - xij(jh, ih)))
        END DO
      END DO
      IF (asym > 1.0E-8_DP) &
          CALL errore('core_exchange_wann', 'K_c atomic kernel not symmetric', ia)

      ! Atomic kernel dump: this is the quantity to diff against an independent
      ! (e.g. Condon-Shortley 3j) evaluation of the Slater integrals, so it is
      ! printed with the projector/channel labels needed to match them up.
      IF (ionode .AND. kcw_iverbosity > 1) THEN
        WRITE(stdout, '(/,5X,A,I4,A,I3,A)') &
            'K_c atomic kernel X_ij (Ry), atom ', ia, ' type ', nt, &
            '  [row: ih, indv(ih), nhtolm(ih)]'
        DO ih = 1, nh(nt)
          WRITE(stdout, '(5X,3I5,3X,20ES16.8)') &
              ih, indv(ih, nt), nhtolm(ih, nt), (xij(ih, jh), jh = 1, nh(nt))
        END DO
      END IF

      ijh = 0
      DO ih = 1, nh(nt)
        DO jh = ih, nh(nt)
          ijh = ijh + 1
          d_core(ijh, ia, 1:nspin) = xij(ih, jh)
        END DO
      END DO

      any_core = .TRUE.
      DEALLOCATE(xij)
    END DO

    IF (.NOT. any_core) THEN
      IF (ionode) WRITE(stdout, '(/,5X,A)') &
          'K_c: no core orbitals available in any PAW dataset, skipped'
      DEALLOCATE(d_core, d_us_zero)
      CALL stop_clock('core_exch')
      RETURN
    END IF

    have_core_exchange = .TRUE.

    ! -----------------------------------------------------------------------
    ! Contract with <beta|psi> at each k, rotate to the Wannier basis
    ! -----------------------------------------------------------------------
    ALLOCATE(psi(npwx*npol, nbnd), d_ks(nbnd, nbnd))
    ALLOCATE(d_aux(nhm, nbnd), d_tot(nhm, nhm))
    ALLOCATE(tmp_rot(nbnd_eff, num_wann), tmp_res(num_wann, num_wann))

    DO ik = 1, nks
      npw       = ngk(ik)
      current_k = ik
      current_spin = 1
      IF (lsda) current_spin = isk(ik)
      IF (lsda .AND. current_spin /= spin_component) CYCLE

      global_ik = global_kpoint_index(nkstot, ik)
      ik_eff    = global_ik - (spin_component - 1) * nkstot_eff

      CALL get_buffer(psi, nwordwfc, iuwfc, ik)
      CALL compute_becpsi(npw, igk_k(:, ik), xk(:, ik), psi, becphi)

      d_ks = (0.0_DP, 0.0_DP)
      CALL add_paw(d_us_zero, d_core, becphi%k, d_ks, d_aux, d_tot)

      CALL rotate_to_wann(d_ks, u_total(:,:, ik_eff), tmp_rot, tmp_res)
      k_core_w = k_core_w + weight_q * tmp_res
    END DO

    CALL mp_sum(k_core_w, inter_pool_comm)

    IF (ionode) THEN
      WRITE(stdout, '(/,5X,A)') &
          'K_c: frozen-core exchange, diagonal in the Wannier basis'
      WRITE(stdout, '(5X,A)') &
          '# iwann          K_c (Ry)            K_c (eV)'
      DO iw = 1, num_wann
        WRITE(stdout, '(5X,I8,2ES20.10)') iw, &
            REAL(k_core_w(iw, iw), DP), REAL(k_core_w(iw, iw), DP) * rytoev
      END DO
      WRITE(stdout, '(5X,A)') &
          'NB: K_c enters the CASCI Hamiltonian with a MINUS sign and is NOT'
      WRITE(stdout, '(5X,A)') &
          '    added to h_one_body here; compare with the Delta v_xc table above.'
    END IF

    DEALLOCATE(psi, d_ks, d_aux, d_tot, tmp_rot, tmp_res)
    DEALLOCATE(d_core, d_us_zero)

    CALL stop_clock('core_exch')

  END SUBROUTINE core_exchange_wann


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

    ! -----------------------------------------------------------------------
    ! The three core-valence terms, none of them included in h_ij above.
    ! Sign convention, stated again in each block header:
    !     h_CAS = h_ij - Delta_vxc_ij - K_c_ij
    ! All matrices are written with their bare, as-computed sign.
    ! -----------------------------------------------------------------------

    ! --- Delta v_xc = v_xc[n_v+n_c] - v_xc[n_v] ---
    IF (ALLOCATED(delta_vxc_w)) THEN
      WRITE(iun_onebody, '(A, I5)') &
          '# Delta_vxc_ij = v_xc[n_v+n_c] - v_xc[n_v] (Ry), num_bands = ', num_bands
      WRITE(iun_onebody, '(A)') &
          '# total of smooth + Q + AE-PS. NOT included in h_ij.'
      WRITE(iun_onebody, '(A)') &
          '# SIGN: h_CAS = h_ij - Delta_vxc_ij - K_c_ij'
      WRITE(iun_onebody, '(A)') &
          '# i_bnd  j_bnd       Re(Delta_vxc_ij)'

      DO j_bnd = 1, num_bands
        DO i_bnd = 1, num_bands
          WRITE(iun_onebody, '(2I5, 3X, ES24.16)') i_bnd, j_bnd, &
              REAL(delta_vxc_w(i_bnd, j_bnd))
        END DO
      END DO
    END IF

    ! --- v_xc[n_c]: XC of the core density alone (diagnostic) ---
    IF (ALLOCATED(v_xc_core_w)) THEN
      WRITE(iun_onebody, '(A, I5)') &
          '# v_xc_core_ij = v_xc[n_c] (Ry), num_bands = ', num_bands
      WRITE(iun_onebody, '(A)') &
          '# XC potential of the core density alone (zero valence density);'
      WRITE(iun_onebody, '(A)') &
          '# total of smooth + Q + AE-PS. DIAGNOSTIC ONLY: not a term of h_CAS.'
      WRITE(iun_onebody, '(A)') &
          '# i_bnd  j_bnd       Re(v_xc_core_ij)'

      DO j_bnd = 1, num_bands
        DO i_bnd = 1, num_bands
          WRITE(iun_onebody, '(2I5, 3X, ES24.16)') i_bnd, j_bnd, &
              REAL(v_xc_core_w(i_bnd, j_bnd))
        END DO
      END DO
    END IF

    ! --- K_c: exact frozen-core exchange ---
    IF (have_core_exchange .AND. ALLOCATED(k_core)) THEN
      WRITE(iun_onebody, '(A, I5)') &
          '# K_c_ij = sum_c (i c|c j) (Ry), num_bands = ', num_bands
      WRITE(iun_onebody, '(A)') &
          '# frozen-core exchange, AE one-center (PAW, psi_c_tilde = 0). NOT included in h_ij.'
      WRITE(iun_onebody, '(A)') &
          '# SIGN: h_CAS = h_ij - Delta_vxc_ij - K_c_ij'
      WRITE(iun_onebody, '(A)') &
          '# i_bnd  j_bnd       Re(K_c_ij)'

      DO j_bnd = 1, num_bands
        DO i_bnd = 1, num_bands
          WRITE(iun_onebody, '(2I5, 3X, ES24.16)') i_bnd, j_bnd, &
              REAL(k_core(i_bnd, j_bnd))
        END DO
      END DO
    END IF

    CLOSE(iun_onebody)

  END SUBROUTINE write_one_body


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
