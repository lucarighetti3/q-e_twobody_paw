!
! Copyright (C) 2001-2021 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!

MODULE two_body_int
  !! Core routines for two-body Coulomb integral evaluation in a
  !! Wannier-function basis, including:
  !!   - PAW one-center integrals
  !!   - Plane-wave (reciprocal-space) integrals
  !!   - Wannier density construction and KS-to-Wannier rotation
  !!   - Augmentation-charge handling (US/PAW)

  USE kinds,             ONLY : DP
  USE noncollin_module,  ONLY : npol
  USE becmod,            ONLY : bec_type

  IMPLICIT NONE

  COMPLEX(KIND=DP), PARAMETER :: ZERO = (0.D0, 0.D0)

  ! ---------------------------------------------------------------------------
  ! Module-level arrays: Wannier densities and projector overlaps
  ! ---------------------------------------------------------------------------

  COMPLEX(DP), ALLOCATABLE :: rhowann(:,:,:,:)
  !! Periodic part of the Wannier orbital density rho_q(r)

  COMPLEX(DP), ALLOCATABLE :: rho_bec(:,:,:,:)
  !! <w_i,k|beta_jkb><beta_ikb|w_j,k+q> in Wannier gauge, summed over k

  TYPE(bec_type) :: becpsi, becphi
  !! Projector overlaps at k+q and k, respectively

  INTEGER :: iband_start
  !! Index of the first band in case exlude_bands in Wannier90 is used
  INTEGER :: nbnd_eff
  !! Number of bands in case exlude_bands in Wannier90 is used

  ! ---------------------------------------------------------------------------
  ! PW integration buffers (allocated once, reused across calls)
  ! ---------------------------------------------------------------------------

  COMPLEX(DP), ALLOCATABLE :: rhog_ia_wann(:,:)
  COMPLEX(DP), ALLOCATABLE :: rhog_bj_wann(:,:)
  COMPLEX(DP), ALLOCATABLE :: delta_vg(:,:), delta_vg_(:,:)
  COMPLEX(DP), ALLOCATABLE :: vh_rhog(:)
  COMPLEX(DP), ALLOCATABLE :: delta_vr(:,:), delta_vr_(:,:)
  COMPLEX(DP), ALLOCATABLE :: rhor(:,:)
  COMPLEX(DP), ALLOCATABLE :: aux(:)

  ! ---------------------------------------------------------------------------
  ! Wannier-gauge basis: wfc and projector overlaps are rotated to the Wannier
  ! gauge once per k (build_wann_basis), then read from buffers in the q-loop.
  ! ---------------------------------------------------------------------------

  INTEGER :: iubec_wann_allk = 211
  !! Unit for the all-k rotated projector overlaps <beta|w_i,k>

  INTEGER, ALLOCATABLE :: igk_k_all_w(:,:)
  !! G-index map for all k-points (gathered once, q-independent)
  INTEGER, ALLOCATABLE :: ngk_all_w(:)
  !! Number of plane waves for all k-points (gathered once)

CONTAINS

  ! ===========================================================================
  !  PAW one-center integral
  ! ===========================================================================

  SUBROUTINE one_center_int(iq, i_wann, j_wann, a_wann, b_wann, &
                            num_bands, one_center_integral)
    !! Computes the PAW one-center correction to the two-body integral:
    !!   V^1_ijab - \tilde{V}^1_ijab   (Eq. 32 and 42, Ref. 1)

    USE ions_base,        ONLY : nat, ityp, ntyp => nsp
    USE uspp_param,       ONLY : nh, upf
    USE uspp,             ONLY : nkb, ofsbeta
    USE io_global,        ONLY : stdout, ionode, ionode_id
    USE paw_variables,    ONLY : okpaw
    USE paw_exx,          ONLY : PAW_init_fock_kernel, ke, PAW_rho_lm_ij
    USE noncollin_module, ONLY : nspin_mag
    USE control_kcw,      ONLY : nqstot, read_unitary_matrix

    IMPLICIT NONE

    INTEGER, INTENT(IN)      :: iq
    INTEGER, INTENT(IN)      :: i_wann, j_wann, a_wann, b_wann
    INTEGER, INTENT(IN)      :: num_bands
    COMPLEX(DP), INTENT(OUT) :: one_center_integral(:)

    INTEGER  :: num_wann, nt, ia, is
    INTEGER  :: lh, mh, ch, dh
    INTEGER  :: l_kb, m_kb, c_kb, d_kb, lmcd0
    REAL(DP) :: weight_q, prefactor

    num_wann            = num_bands
    one_center_integral = ZERO
    weight_q            = 1.D0 / nqstot
    prefactor           = 0.5_DP * weight_q

    DO ia = 1, nat
      nt = ityp(ia)
      IF (.NOT. upf(nt)%tpawp) CYCLE

      lmcd0 = ofsbeta(ia)

      DO dh = 1, nh(nt)
        d_kb = lmcd0 + dh
        DO ch = 1, nh(nt)
          c_kb = lmcd0 + ch
          DO mh = 1, nh(nt)
            m_kb = lmcd0 + mh
            DO lh = 1, nh(nt)
              l_kb = lmcd0 + lh
              ! K_lmcd kernel contracted with density matrices (Eq. 32, Ref. 1)
              DO is = 1, nspin_mag
                IF (read_unitary_matrix) THEN
                  one_center_integral(is) = one_center_integral(is)         &
                      + prefactor * ke(nt)%k(lh, mh, ch, dh)               &
                      * rho_bec(i_wann, a_wann, l_kb, m_kb)                &
                      * rho_bec(j_wann, b_wann, c_kb, d_kb)
                ELSE
                  one_center_integral(is) = one_center_integral(is)         &
                      + prefactor * ke(nt)%k(lh, mh, ch, dh)               &
                      * CONJG(becphi%k(l_kb, i_wann)) * becpsi%k(m_kb, a_wann) &
                      * CONJG(becphi%k(c_kb, j_wann)) * becpsi%k(d_kb, b_wann)
                END IF
              END DO  ! is
            END DO  ! lh
          END DO  ! mh
        END DO  ! ch
      END DO  ! dh
    END DO  ! ia

  END SUBROUTINE one_center_int


  ! ===========================================================================
  !  PW integration buffer management
  ! ===========================================================================

  SUBROUTINE allocate_pw_vars()
    !! Allocate and zero all module-level plane-wave integration buffers.

    USE fft_base,         ONLY : dfftp
    USE gvect,            ONLY : ngm
    USE control_kcw,      ONLY : nrho
    USE noncollin_module, ONLY : nspin_mag

    IMPLICIT NONE

    IF (.NOT. ALLOCATED(rhog_ia_wann)) ALLOCATE(rhog_ia_wann(ngm, nrho))
    IF (.NOT. ALLOCATED(rhog_bj_wann)) ALLOCATE(rhog_bj_wann(ngm, nrho))
    IF (.NOT. ALLOCATED(delta_vg))     ALLOCATE(delta_vg(ngm, nspin_mag))
    IF (.NOT. ALLOCATED(delta_vg_))    ALLOCATE(delta_vg_(ngm, nspin_mag))
    IF (.NOT. ALLOCATED(vh_rhog))      ALLOCATE(vh_rhog(ngm))
    IF (.NOT. ALLOCATED(delta_vr))     ALLOCATE(delta_vr(dfftp%nnr, nspin_mag))
    IF (.NOT. ALLOCATED(delta_vr_))    ALLOCATE(delta_vr_(dfftp%nnr, nspin_mag))
    IF (.NOT. ALLOCATED(rhor))         ALLOCATE(rhor(dfftp%nnr, nrho))
    IF (.NOT. ALLOCATED(aux))          ALLOCATE(aux(dfftp%nnr))

    rhog_ia_wann = ZERO
    rhog_bj_wann = ZERO
    delta_vg     = ZERO
    delta_vg_    = ZERO
    vh_rhog      = ZERO
    delta_vr     = ZERO
    delta_vr_    = ZERO
    rhor         = ZERO
    aux          = ZERO

  END SUBROUTINE allocate_pw_vars


  ! ===========================================================================
  !  PW integral: split into potential, density-FFT, and dot-product steps
  ! ===========================================================================

  SUBROUTINE calc_potential_jb(iq, j_wann, b_wann)
    !! Compute the bare potential in reciprocal space for the density pair (j,b).
    !! Stores result in module-level delta_vg / delta_vr.

    USE control_kcw,      ONLY : nrho
    USE fft_base,         ONLY : dfftp
    USE noncollin_module, ONLY : nspin_mag

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: iq, j_wann, b_wann
    INTEGER :: ip

    rhog_bj_wann = ZERO
    delta_vg     = ZERO
    delta_vg_    = ZERO
    vh_rhog      = ZERO
    delta_vr     = ZERO
    delta_vr_    = ZERO
    rhor         = ZERO

    ip = 1  ! nrho = 1
    rhor(:, ip) = rhowann(:, b_wann, j_wann, ip)
    CALL bare_pot(rhor, rhog_bj_wann, vh_rhog, delta_vr, delta_vg, iq, delta_vr_, delta_vg_)

  END SUBROUTINE calc_potential_jb


  SUBROUTINE calc_rhog_ia(i_wann, a_wann)
    !! FFT the Wannier density for pair (i,a) to reciprocal space.
    !! Stores result in module-level rhog_ia_wann.

    USE fft_base,       ONLY : dfftp
    USE fft_interfaces, ONLY : fwfft
    USE control_kcw,    ONLY : nrho

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: i_wann, a_wann
    INTEGER :: ip

    rhog_ia_wann = ZERO
    aux          = ZERO

    ip = 1
    rhor(:, ip) = rhowann(:, i_wann, a_wann, ip)
    aux(:)      = rhor(:, ip)
    CALL fwfft('Rho', aux, dfftp)
    rhog_ia_wann(:, ip) = aux(dfftp%nl(:))

  END SUBROUTINE calc_rhog_ia


  SUBROUTINE integrate_pw(num_bands, pw_integral)
    !! Dot-product of precomputed potential (delta_vg) with density (rhog_ia_wann)
    !! to obtain the plane-wave two-body integral.

    USE cell_base,        ONLY : omega
    USE noncollin_module, ONLY : nspin_mag
    USE control_kcw,      ONLY : nqstot, num_wann
    USE mp_bands,         ONLY : intra_bgrp_comm
    USE mp,               ONLY : mp_sum

    IMPLICIT NONE

    INTEGER,     INTENT(IN)  :: num_bands
    COMPLEX(DP), INTENT(OUT) :: pw_integral(:)

    INTEGER  :: is
    REAL(DP) :: weight_q

    weight_q = 1.D0 / nqstot
    num_wann = num_bands

    DO is = 1, nspin_mag
      pw_integral(spin_index(is)) = weight_q * omega &
          * DOT_PRODUCT(delta_vg(:, is), rhog_ia_wann(:, 1))
    END DO

    CALL mp_sum(pw_integral, intra_bgrp_comm)

  END SUBROUTINE integrate_pw


  SUBROUTINE pw_int(iq, i_wann, j_wann, a_wann, b_wann, num_bands, pw_integral)
    !! Convenience wrapper: computes density, potential, and integral in one call.

    USE control_kcw,      ONLY : nrho
    USE noncollin_module, ONLY : nspin_mag
    USE control_flags,    ONLY : io_level
    USE io_global,        ONLY : stdout

    IMPLICIT NONE

    INTEGER,     INTENT(IN)  :: iq
    INTEGER,     INTENT(IN)  :: i_wann, j_wann, a_wann, b_wann
    INTEGER,     INTENT(IN)  :: num_bands
    COMPLEX(DP), INTENT(OUT) :: pw_integral(:)

    CALL calc_rhog_ia(i_wann, a_wann)
    CALL calc_potential_jb(iq, j_wann, b_wann)
    CALL integrate_pw(num_bands, pw_integral)

  END SUBROUTINE pw_int


  ! ===========================================================================
  !  Wannier-gauge basis construction (rotate wfc + <beta|psi> once per k)
  ! ===========================================================================

  SUBROUTINE build_wann_basis(num_bands)
    !! One-time construction of the Wannier-gauge basis (adapted from KCW's
    !! rotate_ks / apply_u_matrix / bcast_wfc). For each k it:
    !!   - rotates the KS wfc to the Wannier gauge:  w_i = sum_l psi_l (Uo.U)_li
    !!   - rotates the projector overlaps:           <beta|w_i> = calbec(w_i)
    !! Rotated wfc are stored per-pool in iuwfc_wann and gathered to
    !! iuwfc_wann_allk; rotated overlaps are gathered to iubec_wann_allk.
    !! Performed once, before the q-loop, so the q-loop never rotates again.

    USE units_lr,         ONLY : iuwfc
    USE control_kcw,      ONLY : evc0, iuwfc_wann, iuwfc_wann_allk, num_wann,  &
                                  nkstot_eff, spin_component, unimatrx,         &
                                  unimatrx_opt, read_unitary_matrix, has_disentangle
    USE buffers,          ONLY : get_buffer, save_buffer
    USE klist,            ONLY : nkstot, xk, igk_k, ngk, nks
    USE wvfct,            ONLY : npwx, nbnd
    USE noncollin_module, ONLY : npol
    USE uspp,             ONLY : okvan, nkb, vkb
    USE uspp_init,        ONLY : init_us_2
    USE becmod,           ONLY : calbec
    USE paw_variables,    ONLY : okpaw
    USE io_files,         ONLY : nwordwfc
    USE io_global,        ONLY : stdout
    USE mp,               ONLY : mp_sum
    USE mp_pools,         ONLY : inter_pool_comm
    USE lsda_mod,         ONLY : lsda, current_spin, isk

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: num_bands

    INTEGER :: ik, global_ik, ik_eff, npw_k, dim_ks, lrwfc, lrbec
    LOGICAL :: have_bec
    COMPLEX(DP) :: evc_wann(npwx*npol, num_bands)
    COMPLEX(DP), ALLOCATABLE :: Ctot(:,:), evc0_aux(:,:,:), bec_aux(:,:,:)
    COMPLEX(DP), PARAMETER :: ONE = (1.0_DP, 0.0_DP)

    INTEGER, EXTERNAL :: global_kpoint_index

    num_wann = num_bands
    have_bec = (okvan .OR. okpaw) .AND. nkb > 0
    dim_ks   = nbnd_eff
    IF (.NOT. has_disentangle) dim_ks = num_wann

    lrwfc = num_wann * npwx * npol
    lrbec = nkb * num_wann

    ALLOCATE(Ctot(dim_ks, num_wann))
    ALLOCATE(evc0_aux(npwx*npol, num_wann, nkstot_eff))
    evc0_aux = ZERO
    IF (have_bec) THEN
      ALLOCATE(bec_aux(nkb, num_wann, nkstot_eff))
      bec_aux = ZERO
    END IF
    IF (.NOT. ALLOCATED(igk_k_all_w)) ALLOCATE(igk_k_all_w(npwx, nkstot))
    IF (.NOT. ALLOCATED(ngk_all_w))   ALLOCATE(ngk_all_w(nkstot))
    igk_k_all_w = 0
    ngk_all_w   = 0

    DO ik = 1, nks
      IF (lsda) current_spin = isk(ik)
      IF (lsda .AND. current_spin /= spin_component) CYCLE

      global_ik = global_kpoint_index(nkstot, ik)
      ik_eff    = global_ik - (spin_component - 1) * nkstot_eff
      npw_k     = ngk(ik)

      ! KS wavefunctions at this k
      CALL get_buffer(evc0, nwordwfc, iuwfc, ik)

      ! Rotate to the Wannier gauge: w_i = sum_l psi_(l+iband_start-1) (Uo.U)_li
      IF (read_unitary_matrix) THEN
        Ctot = MATMUL(unimatrx_opt(1:dim_ks, 1:num_wann, ik_eff), &
                      unimatrx(1:num_wann, 1:num_wann, ik_eff))
        evc_wann = ZERO
        CALL ZGEMM('N', 'N', npwx*npol, num_wann, dim_ks, ONE, &
                   evc0(1, iband_start), npwx*npol, Ctot, dim_ks, ZERO, &
                   evc_wann, npwx*npol)
      ELSE
        evc_wann(:, 1:num_wann) = evc0(:, 1:num_wann)   ! KS gauge (identity)
      END IF

      ! Store rotated wfc (per pool) and accumulate for the all-k gather
      CALL save_buffer(evc_wann, lrwfc, iuwfc_wann, ik)
      evc0_aux(:, :, ik_eff) = evc_wann(:, 1:num_wann)
      igk_k_all_w(:, ik_eff) = igk_k(:, ik)
      ngk_all_w(ik_eff)      = npw_k

      ! Rotate the projector overlaps by recomputing <beta|w_i> on rotated wfc
      IF (have_bec) THEN
        CALL init_us_2(npw_k, igk_k(:, ik), xk(:, ik), vkb)
        CALL calbec(npw_k, vkb, evc_wann, becphi, num_wann)
        bec_aux(:, :, ik_eff) = becphi%k(:, 1:num_wann)
      END IF
    END DO

    ! Gather across pools (mp_sum trick: each k is filled by exactly one pool)
    CALL mp_sum(evc0_aux,    inter_pool_comm)
    CALL mp_sum(igk_k_all_w, inter_pool_comm)
    CALL mp_sum(ngk_all_w,   inter_pool_comm)
    IF (have_bec) CALL mp_sum(bec_aux, inter_pool_comm)

    DO ik_eff = 1, nkstot_eff
      CALL save_buffer(evc0_aux(:, :, ik_eff), lrwfc, iuwfc_wann_allk, ik_eff)
      IF (have_bec) CALL save_buffer(bec_aux(:, :, ik_eff), lrbec, iubec_wann_allk, ik_eff)
    END DO

    DEALLOCATE(Ctot, evc0_aux)
    IF (ALLOCATED(bec_aux)) DEALLOCATE(bec_aux)

    WRITE(stdout, '(/, 5X, "INFO: Wannier-gauge wfc and <beta|w> buffers BUILT")')

  END SUBROUTINE build_wann_basis


  ! ===========================================================================
  !  Wannier density construction (Wannier gauge, from pre-rotated wfc/overlaps)
  ! ===========================================================================

  SUBROUTINE rho_of_q(iq, num_bands)
    !! Builds the periodic part of the Wannier density for a given q, directly in
    !! the Wannier gauge from the pre-rotated wfc and projector overlaps:
    !!   rho_ij^q(r) = sum_k conj(w_i,k(r)) w_j,k+q(r) exp(-iG.r) / omega
    !! k+q is mapped to k' + G with k' in the 1BZ (w_{k+q} = w_{k'} exp(-iG.r)).
    !! For US/PAW it also assembles, summed over k,
    !!   rho_bec(i,j,jkb,ikb) = sum_k conj(<beta_jkb|w_i,k>) <beta_ikb|w_j,k+q>.
    !! Merge of the former build_rhowann + rho_of_q_2ind; the density-level
    !! rotation (rotate_rho_ks / rotate_rho_bec) is no longer needed because the
    !! basis is rotated once per k in build_wann_basis.

    USE coulomb,          ONLY : setup_coulomb
    USE fft_base,         ONLY : dffts, dfftp
    USE fft_wave,         ONLY : invfft_wave
    USE fft_interfaces,   ONLY : fft_interpolate
    USE klist,            ONLY : nkstot, xk, igk_k, ngk, nks
    USE mp,               ONLY : mp_sum
    USE mp_pools,         ONLY : inter_pool_comm
    USE control_kcw,      ONLY : evc0, nkstot_eff, iuwfc_wann, iuwfc_wann_allk,  &
                                  spin_component, num_wann, kcw_iverbosity,       &
                                  map_ikq, shift_1bz
    USE buffers,          ONLY : get_buffer
    USE wvfct,            ONLY : npwx
    USE noncollin_module, ONLY : npol
    USE cell_base,        ONLY : omega
    USE paw_variables,    ONLY : okpaw
    USE uspp,             ONLY : okvan, nkb, ofsbeta
    USE uspp_param,       ONLY : nh, upf
    USE ions_base,        ONLY : nat, ityp
    USE lsda_mod,         ONLY : lsda, current_spin, isk
    USE io_global,        ONLY : stdout
    USE gvecs,            ONLY : doublegrid

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: iq, num_bands

    INTEGER  :: ik, ikq, npw_k, npw_kq, global_ik, ik_eff
    INTEGER  :: i, j, ip, lrwfc, lrbec
    INTEGER  :: ia, nt, ih, jh, ikb, jkb
    LOGICAL  :: have_bec
    REAL(DP) :: xq(3), g_vect(3)

    COMPLEX(DP) :: evc0_kq(npwx*npol, num_bands)
    COMPLEX(DP) :: evc_g(npwx*npol), phase(dffts%nnr)
    COMPLEX(DP) :: evc_kq_r(dffts%nnr, npol), rho_s(dffts%nnr), rho_d(dfftp%nnr)
    COMPLEX(DP), ALLOCATABLE :: evc_k_r(:,:,:), becphi_w(:,:), becpsi_w(:,:)

    INTEGER, EXTERNAL :: global_kpoint_index

    CALL start_clock('rho_of_q')

    num_wann = num_bands
    have_bec = (okvan .OR. okpaw) .AND. nkb > 0
    lrwfc    = num_wann * npwx * npol
    lrbec    = nkb * num_wann

    CALL setup_coulomb()

    xq(:) = xk(:, iq)
    WRITE(stdout, '(/, 8X, 78("="))')
    WRITE(stdout, '(   8X, "iq = ", I5)') iq
    WRITE(stdout, '(   8X, "The Wannier density at  q = ", 3F12.7, "  [Cart ]")') xq(:)
    WRITE(stdout, '(   8X, 78("="), /)')

    IF (.NOT. ALLOCATED(rhowann)) THEN
      print *, "rhowann is not allocated!"
      RETURN
    END IF

    ! Build the map k+q -> k' (result stored in map_ikq, shift_1bz)
    CALL compute_map_ikq_single(iq)

    IF (kcw_iverbosity > 1) &
        WRITE(stdout, '(/, 5X, "INFO: Computing density (2 indexes, Wannier gauge)")')

    rhowann = ZERO
    IF (ALLOCATED(rho_bec)) rho_bec = ZERO

    ALLOCATE(evc_k_r(dffts%nnr, npol, num_wann))
    IF (have_bec) ALLOCATE(becphi_w(nkb, num_wann), becpsi_w(nkb, num_wann))

    DO ik = 1, nks
      IF (lsda) current_spin = isk(ik)
      IF (lsda .AND. current_spin /= spin_component) CYCLE

      global_ik = global_kpoint_index(nkstot, ik)
      ik_eff    = global_ik - (spin_component - 1) * nkstot_eff

      ! Rotated Wannier wfc at k (per-pool buffer)
      CALL get_buffer(evc0, lrwfc, iuwfc_wann, ik)
      npw_k = ngk(ik)

      ikq       = map_ikq(ik_eff)
      g_vect(:) = shift_1bz(:, ik_eff)
      phase(:)  = ZERO
      CALL calculate_phase(g_vect, phase)

      ! Rotated Wannier wfc at k+q (all-k buffer)
      CALL get_buffer(evc0_kq, lrwfc, iuwfc_wann_allk, ikq)
      npw_kq = ngk_all_w(ikq)

      ! Rotated projector overlaps: becphi_w at k, becpsi_w at k+q
      IF (have_bec) THEN
        CALL get_buffer(becphi_w, lrbec, iubec_wann_allk, ik_eff)
        CALL get_buffer(becpsi_w, lrbec, iubec_wann_allk, ikq)
        ! Expose last-k overlaps for the non-rotation one_center_int path
        becphi%k(:, 1:num_wann) = becphi_w(:, :)
        becpsi%k(:, 1:num_wann) = becpsi_w(:, :)
      END IF

      ! u_i,k(r) for every Wannier i (depends only on i)
      DO i = 1, num_wann
        evc_g(:)       = evc0(:, i)
        evc_k_r(:,:,i) = ZERO
        CALL invfft_wave(npwx, npw_k, igk_k(:, ik), evc_g, evc_k_r(:,:,i))
      END DO

      DO j = 1, num_wann
        evc_g(:)      = evc0_kq(:, j)
        evc_kq_r(:,:) = ZERO
        CALL invfft_wave(npwx, npw_kq, igk_k_all_w(:, ikq), evc_g, evc_kq_r)

        DO i = 1, num_wann
          ! rho_ij(r) = conj(w_i,k) w_j,k+q phase / omega
          rho_s(:) = ZERO
          DO ip = 1, npol
            rho_s(:) = CONJG(evc_k_r(:, ip, i)) * evc_kq_r(:, ip) * phase(:) / omega
          END DO

          IF (doublegrid) THEN
            CALL fft_interpolate(dffts, rho_s, dfftp, rho_d)
          ELSE
            rho_d(:) = rho_s(:)
          END IF

          IF (have_bec) CALL addus_r(rho_d, becphi_w(:, i), becpsi_w(:, j))

          rhowann(:, i, j, 1) = rhowann(:, i, j, 1) + rho_d(:) / nkstot_eff
        END DO  ! i
      END DO  ! j

      ! PAW projector-overlap product in the Wannier gauge (summed over k)
      IF (have_bec .AND. okpaw .AND. ALLOCATED(rho_bec)) THEN
        DO ia = 1, nat
          nt = ityp(ia)
          IF (.NOT. upf(nt)%tpawp) CYCLE
          DO ih = 1, nh(nt)
            ikb = ofsbeta(ia) + ih
            DO jh = 1, nh(nt)
              jkb = ofsbeta(ia) + jh
              DO j = 1, num_wann
                DO i = 1, num_wann
                  rho_bec(i, j, jkb, ikb) = rho_bec(i, j, jkb, ikb) &
                      + CONJG(becphi_w(jkb, i)) * becpsi_w(ikb, j)
                END DO
              END DO
            END DO
          END DO
        END DO
      END IF
      CALL stop_clock('rho_of_q_rotation')

      CALL print_clock('rho_of_q_rotation')
      CALL print_clock('rho_of_q_2ind_FFTs')
      CALL print_clock('rho_of_q_FFTs')

    END DO  ! ik

    DEALLOCATE(evc_k_r)
    IF (ALLOCATED(becphi_w)) DEALLOCATE(becphi_w, becpsi_w)

    ! Sum over pools
    CALL mp_sum(rhowann, inter_pool_comm)
    IF (ALLOCATED(rho_bec)) CALL mp_sum(rho_bec, inter_pool_comm)

    CALL stop_clock('rho_of_q')

  END SUBROUTINE rho_of_q


  ! ===========================================================================
  !  US-PP augmentation charge in real space
  ! ===========================================================================

  SUBROUTINE addus_r(rho, becphi_m, becpsi_n)
    !! Adds the US augmentation contribution to the charge density in real space.
    !! Adapted from addusdens_r in realus.f90.

    USE ions_base,        ONLY : nat, ityp
    USE io_global,        ONLY : stdout
    USE uspp,             ONLY : okvan, nkb, ijtoh, ofsbeta
    USE uspp_param,       ONLY : upf, nh
    USE paw_variables,    ONLY : okpaw
    USE noncollin_module, ONLY : nspin_mag
    USE fft_rho,          ONLY : rho_r2g
    USE fft_base,         ONLY : dfftp
    USE realus,           ONLY : tabp
    USE control_kcw,      ONLY : nkstot_eff

    IMPLICIT NONE

    COMPLEX(DP), INTENT(INOUT) :: rho(:)
    COMPLEX(DP), INTENT(IN)    :: becphi_m(:), becpsi_n(:)

    INTEGER :: ia, nt, ir, irb, ih, jh, mbia, ikb, jkb

    CALL start_clock('addusdens')

    DO ia = 1, nat
      mbia = tabp(ia)%maxbox
      IF (mbia == 0) CYCLE
      nt = ityp(ia)
      IF (.NOT. upf(nt)%tvanp) CYCLE

      DO ih = 1, nh(nt)
        ikb = ofsbeta(ia) + ih
        DO jh = ih, nh(nt)
          jkb = ofsbeta(ia) + jh
          DO ir = 1, mbia
            irb = tabp(ia)%box(ir)
            IF (jh == ih) THEN
              rho(irb) = rho(irb) + tabp(ia)%qr(ir, ijtoh(ih, jh, nt)) &
                  * CONJG(becphi_m(ikb)) * becpsi_n(jkb)
            ELSE
              ! Q_{lm} is symmetric w.r.t. ih <-> jh
              rho(irb) = rho(irb) + tabp(ia)%qr(ir, ijtoh(ih, jh, nt)) &
                  * CONJG(becphi_m(ikb)) * becpsi_n(jkb)
              rho(irb) = rho(irb) + tabp(ia)%qr(ir, ijtoh(ih, jh, nt)) &
                  * CONJG(becphi_m(jkb)) * becpsi_n(ikb)
            END IF
          END DO
        END DO
      END DO
    END DO

    CALL stop_clock('addusdens')

  END SUBROUTINE addus_r


  ! ===========================================================================
  !  Projector overlap computation
  ! ===========================================================================

  SUBROUTINE compute_becpsi(npw, igk, xq, psi, bec_psi)
    !! Computes <beta_I | psi_j> for all projectors and bands at a single k-point.

    USE becmod,    ONLY : bec_type, allocate_bec_type, calbec
    USE uspp,      ONLY : okvan, nkb, vkb
    USE uspp_init, ONLY : init_us_2
    USE wvfct,     ONLY : nbnd, npwx, wg, current_k
    USE klist,     ONLY : ngk, nks, xk, igk_k

    IMPLICIT NONE

    INTEGER,        INTENT(IN)    :: npw, igk(:)
    REAL(DP),       INTENT(IN)    :: xq(:)
    COMPLEX(DP),    INTENT(IN)    :: psi(:,:)
    TYPE(bec_type), INTENT(INOUT) :: bec_psi

    CALL init_us_2(npw, igk, xq, vkb)
    CALL calbec(npw, vkb, psi, bec_psi, nbnd)

  END SUBROUTINE compute_becpsi


  SUBROUTINE becpsi_init()
    !! Pre-computes <beta|psi> for all k-points and rotates them to the
    !! de-symmetrised k+q grid.

    USE klist,            ONLY : nkstot, igk_k, nks, ngk, xk
    USE units_lr,         ONLY : iuwfc
    USE us_exx,           ONLY : becxx, store_becxx0, rotate_becxx
    USE uspp,             ONLY : nkb
    USE uspp_init,        ONLY : init_us_2
    USE wvfct,            ONLY : nbnd, npwx, wg, current_k
    USE becmod,           ONLY : allocate_bec_type
    USE noncollin_module, ONLY : npol
    USE exx_base,         ONLY : nkqs, index_sym, index_xk, xkq_collect
    USE control_kcw,      ONLY : evc0, num_wann, iuwfc_wann
    USE buffers,          ONLY : get_buffer
    USE io_files,         ONLY : nwordwfc

    IMPLICIT NONE

    INTEGER :: lrwfc, npw, ik
    TYPE(bec_type), ALLOCATABLE :: becpsi_list(:)

    lrwfc = nbnd * npwx * npol

    IF (.NOT. ALLOCATED(becpsi_list)) THEN
      ALLOCATE(becpsi_list(nks))
      DO ik = 1, nks
        CALL allocate_bec_type(nkb, nbnd, becpsi_list(ik))
      END DO
    END IF

    DO ik = 1, nks
      CALL get_buffer(evc0, nwordwfc, iuwfc, ik)
      npw = ngk(ik)
      CALL compute_becpsi(npw, igk_k(:, ik), xk(:, ik), evc0, becpsi_list(ik))
      CALL store_becxx0(ik, becpsi_list(ik))
    END DO

    CALL rotate_becxx(nkqs, index_sym, index_xk, xkq_collect)

  END SUBROUTINE becpsi_init


  ! ===========================================================================
  !  Output: Coulomb matrix element files
  ! ===========================================================================

  SUBROUTINE write_coulomb(Vintegral, total_integral, num_bands)
    !! Writes the PW-only and total (PW + PAW) Coulomb matrix elements to files.

    USE control_kcw,      ONLY : spin_component, irvect_shifted, num_wann, nqstot
    USE noncollin_module, ONLY : nspin_mag

    IMPLICIT NONE

    INTEGER,     INTENT(IN) :: num_bands
    COMPLEX(DP), INTENT(IN) :: Vintegral(:,:,:,:,:), total_integral(:,:,:,:,:)

    INTEGER             :: iun_coulomb, i_bnd, j_bnd, a_bnd, b_bnd, is
    CHARACTER(LEN=1024) :: filename

    num_wann = num_bands

    ! --- PW-only integrals ---
    filename    = 'Vcoulomb.txt'
    iun_coulomb = 237
    OPEN(iun_coulomb, FILE=filename)

    DO b_bnd = 1, num_bands
      DO a_bnd = 1, num_bands
        DO j_bnd = 1, num_bands
          DO i_bnd = 1, num_bands
            DO is = 1, nspin_mag
              WRITE(iun_coulomb, '(4I5, 3X, 2ES24.16)') &
                  i_bnd, j_bnd, a_bnd, b_bnd, &
                  REAL(Vintegral(is, i_bnd, j_bnd, a_bnd, b_bnd)), &
                  AIMAG(Vintegral(is, i_bnd, j_bnd, a_bnd, b_bnd))
            END DO
          END DO
        END DO
      END DO
    END DO
    CLOSE(iun_coulomb)

    ! --- Total integrals (PW + PAW) ---
    filename    = 'Vcoulomb_PAW.txt'
    iun_coulomb = 238
    OPEN(iun_coulomb, FILE=filename)

    WRITE(iun_coulomb, '(A, I5)') &
        '# Coulomb matrix elements U_ijab, num_bands = ', num_bands
    WRITE(iun_coulomb, '(A5, A5, A5, A5, 3X, A24, A24)') &
        '#   i', 'j', 'a', 'b', 'Re(h_ij)', 'Im(h_ij)'

    DO b_bnd = 1, num_bands
      DO a_bnd = 1, num_bands
        DO j_bnd = 1, num_bands
          DO i_bnd = 1, num_bands
            DO is = 1, nspin_mag
              WRITE(iun_coulomb, '(4I5, 3X, 2ES24.16)') &
                  i_bnd, j_bnd, a_bnd, b_bnd, &
                  REAL(total_integral(is, i_bnd, j_bnd, a_bnd, b_bnd)), &
                  AIMAG(total_integral(is, i_bnd, j_bnd, a_bnd, b_bnd))
            END DO
          END DO
        END DO
      END DO
    END DO
    CLOSE(iun_coulomb)

  END SUBROUTINE write_coulomb


  ! ===========================================================================
  !  PAW / US-PP projector allocation
  ! ===========================================================================

  SUBROUTINE allocate_bec_var(num_bands)
    !! Allocates becpsi, becphi, rho_bec, and initialises real-space
    !! augmentation tables.

    USE becmod,      ONLY : allocate_bec_type
    USE uspp,        ONLY : nkb
    USE io_global,   ONLY : stdout
    USE wvfct,       ONLY : nbnd
    USE fft_base,    ONLY : dfftp
    USE realus,      ONLY : tabp, qpointlist
    USE control_kcw, ONLY : read_unitary_matrix

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: num_bands

    IF (read_unitary_matrix) THEN
      ALLOCATE(rho_bec(num_bands, num_bands, nkb, nkb))
      rho_bec = CMPLX(0.D0, 0.D0, kind=DP)
    END IF

    WRITE(stdout, '(5X, A, I4)') 'Using PAW or USPP: Allocating becpsi for nkb =', nkb
    CALL allocate_bec_type(nkb, nbnd, becpsi)
    CALL allocate_bec_type(nkb, nbnd, becphi)

    CALL qpointlist(dfftp, tabp)

  END SUBROUTINE allocate_bec_var


  ! ===========================================================================
  !  Utility: spin index mapping
  ! ===========================================================================

  FUNCTION spin_index(is) RESULT(idx)
    !! Maps physical spin index to storage index:
    !!   same as spin_component -> 1,  opposite -> 2
    USE control_kcw, ONLY : spin_component
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: is
    INTEGER :: idx

    IF (is == spin_component) THEN
      idx = 1
    ELSE
      idx = 2
    END IF

  END FUNCTION spin_index

END MODULE two_body_int
