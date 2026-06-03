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

  COMPLEX(DP), ALLOCATABLE :: rho_ks(:,:,:,:)
  !! Orbital density rho_q(r) in KS gauge, real space

  COMPLEX(DP), ALLOCATABLE :: rho_bec(:,:,:,:)
  !! <psi_i,k|beta_l><beta_m|psi_j,k+q> in Wannier gauge, summed over k

  COMPLEX(DP), ALLOCATABLE :: rho_bec_opt(:,:,:,:)
  !! Same as rho_bec, in the disentangled (optimal) gauge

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
  !  Wannier density construction
  ! ===========================================================================

  SUBROUTINE build_rhowann(iq, num_bands)
    !! Builds the periodic part of the Wannier density in real space for a given q:
    !!   rho_ia_q(r) = sum_k u*_{k,i}(r) u_{k+q,a}(r)
    !! (Eq. 14, Ref. 1)

    USE units_lr,    ONLY : iuwfc
    USE control_kcw, ONLY : nqstot, tmp_dir_save, num_wann, nrho, nkstot_eff, &
                            num_wann_occ, unimatrx, evc0, iuwfc_wann,         &
                            iuwfc_wann_allk, kcw_iverbosity, iurho_wann, x_q,  &
                            irvect_shifted, read_unitary_matrix, occ_mat, isq,  &
                            unimatrx_opt, spin_component
    USE control_flags, ONLY : io_level
    USE coulomb,     ONLY : setup_coulomb
    USE buffers,     ONLY : get_buffer, open_buffer, close_buffer
    USE io_files,    ONLY : tmp_dir, prefix
    USE io_global,   ONLY : stdout
    USE fft_base,    ONLY : dffts
    USE klist,       ONLY : nkstot, xk, nelec, nelup, neldw
    USE cell_base,   ONLY : at
    USE wvfct,       ONLY : npwx, nbnd

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: iq
    INTEGER, INTENT(IN) :: num_bands

    REAL(DP) :: xq(3)
    INTEGER  :: igk_k_all(npwx, nkstot), ngk_all(nkstot)

    !! To check if it is correct
    num_wann = nbnd

    ! Broadcast all WFs across pools (needed for pool parallelisation)
    CALL bcast_wfc(igk_k_all, ngk_all)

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

    ! Compute rho_q(r) using two band indices
    CALL rho_of_q_2ind(ngk_all, igk_k_all, num_bands)

  END SUBROUTINE build_rhowann


  SUBROUTINE rho_of_q_2ind(ngk_all, igk_k_all, num_bands)
    !! Computes the periodic part of the Wannier density rho_q(r):
    !!   rho_q(r) = sum_k u*_{k,n}(r) u_{k+q,m}(r)
    !! k+q is mapped to k' + G with k' in the 1BZ, so u_{k+q} = u_{k'} exp(-iGr).
    !! Adapted from KCW/src/rho_of_q.f90.

    USE fft_base,         ONLY : dffts, dfftp
    USE realus,           ONLY : tabp, qpointlist
    USE fft_wave,         ONLY : invfft_wave
    USE fft_interfaces,   ONLY : invfft, fft_interpolate
    USE klist,            ONLY : nkstot, xk, igk_k, ngk, nks
    USE mp,               ONLY : mp_sum
    USE control_kcw,      ONLY : evc0, x_q, nkstot_eff, iuwfc_wann, iuwfc_wann_allk, &
                                  spin_component, num_wann, kcw_iverbosity, map_ikq,   &
                                  shift_1bz, nrho, read_unitary_matrix
    USE buffers,          ONLY : get_buffer
    USE wvfct,            ONLY : npwx, nbnd
    USE noncollin_module, ONLY : npol, nspin_mag
    USE cell_base,        ONLY : at, omega
    USE paw_variables,    ONLY : okpaw
    USE uspp,             ONLY : okvan
    USE mp_pools,         ONLY : inter_pool_comm
    USE lsda_mod,         ONLY : lsda, current_spin, isk, nspin
    USE io_global,        ONLY : stdout
    USE io_files,         ONLY : nwordwfc
    USE units_lr,         ONLY : iuwfc
    USE gvecs,            ONLY : doublegrid

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: num_bands
    INTEGER, INTENT(IN) :: igk_k_all(:,:), ngk_all(:)

    INTEGER :: ik, ikq, npw_k, npw_kq
    INTEGER :: nband, mband, lrwfc, dim_ks, ip

    COMPLEX(DP) :: evc0_kq(npwx * npol, nbnd)
    REAL(DP)    :: g_vect(3)

    COMPLEX(DP) :: evc_k_g(npwx * npol),  phase(dffts%nnr)
    COMPLEX(DP) :: evc_kq_g(npwx * npol), evc_kq_r(dffts%nnr, npol)
    COMPLEX(DP) :: rho_ks_nm(dffts%nnr, nrho)
    ! Per-mband real-space u_k(r), precomputed once per k to avoid redundant FFTs
    COMPLEX(DP), ALLOCATABLE :: evc_k_r_all(:,:,:)

    INTEGER, EXTERNAL :: global_kpoint_index
    INTEGER :: global_ik, ik_eff

    CALL start_clock('rho_of_q')

    IF (kcw_iverbosity > 1) &
        WRITE(stdout, '(/, 5X, "INFO: Computing density with 2 indexes")')

    IF (ALLOCATED(rhowann))     rhowann     = ZERO
    IF (ALLOCATED(rho_bec))     rho_bec     = ZERO
    IF (ALLOCATED(rho_bec_opt)) rho_bec_opt = ZERO
    IF (ALLOCATED(rho_ks))      rho_ks      = ZERO

    ALLOCATE(evc_k_r_all(dffts%nnr, npol, nbnd_eff))

    DO ik = 1, nks
      IF (lsda) current_spin = isk(ik)
      IF (lsda .AND. current_spin /= spin_component) CYCLE

      WRITE(stdout, '(/, 5X, "INFO: Processing k-point ", I5) ') ik 
      WRITE(stdout, '(5X, "INFO: spin component = ", I3)') spin_component

      global_ik = global_kpoint_index(nkstot, ik)
      ik_eff    = global_ik - (spin_component - 1) * nkstot_eff

      lrwfc = num_wann * npwx * npol
      CALL get_buffer(evc0, nwordwfc, iuwfc, ik)
      npw_k = ngk(ik)

      IF (okvan .OR. okpaw) THEN
        CALL compute_becpsi(npw_k, igk_k(:, ik), xk(:, ik), evc0, becphi)
      END IF

      ikq       = map_ikq(ik_eff)
      g_vect(:) = shift_1bz(:, ik_eff)

      phase(:) = 0.D0
      CALL calculate_phase(g_vect, phase)

      lrwfc = num_wann * npwx * npol
      CALL get_buffer(evc0_kq, lrwfc, iuwfc_wann_allk, ikq)
      npw_kq = ngk_all(ikq)

      IF (okvan .OR. okpaw) THEN
        CALL compute_becpsi(npw_kq, igk_k_all(:, ikq), xk(:, ikq), evc0_kq, becpsi)
      END IF

      dim_ks = nbnd_eff

      CALL start_clock ('rho_of_q_FFTs')
      ! Precompute u_k(r) for every mband once: it depends only on mband
      DO mband = 1, dim_ks
        evc_k_g(:) = evc0(:, mband+(iband_start-1))
        evc_k_r_all(:,:,mband) = ZERO
        CALL invfft_wave(npwx, npw_k, igk_k(:, ik), evc_k_g, evc_k_r_all(:,:,mband))
      END DO

      CALL stop_clock('rho_of_q_FFTs')

      CALL start_clock('rho_of_q_2ind_FFTs')
      DO nband = 1, dim_ks
        !! iband_start is the index of the first band, default is 1
        evc_kq_g(:)   = evc0_kq(:, nband+(iband_start-1))
        evc_kq_r(:,:) = ZERO

        CALL invfft_wave(npwx, npw_kq, igk_k_all(:, ikq), evc_kq_g, evc_kq_r)

        DO mband = 1, dim_ks
          ! rho_q(r) = sum_k conj(u_k) * u_{k+q} * phase / omega
          DO ip = 1, npol
            rho_ks_nm(:, 1) = CONJG(evc_k_r_all(:, ip, mband)) * evc_kq_r(:, ip) * phase(:) / omega
          END DO

          IF (doublegrid) THEN
            CALL fft_interpolate(dffts, rho_ks_nm(:, 1), dfftp, rho_ks(:, mband, nband, 1))
          ELSE
            rho_ks(:, mband, nband, 1) = rho_ks_nm(:, 1)
          END IF

          IF (okvan .OR. okpaw) THEN
            CALL addus_r(rho_ks(:, mband, nband, 1), becphi%k(:, mband+(iband_start-1)), becpsi%k(:, nband+(iband_start-1)))
          END IF
        END DO  ! mband
      END DO  ! nband
      CALL stop_clock('rho_of_q_2ind_FFTs')
      num_wann = num_bands

      CALL start_clock('rho_of_q_rotation')
      IF (read_unitary_matrix) THEN
        CALL rotate_rho_ks(ik_eff, ikq)
      ELSE
        rhowann(:, :, :, 1) = rhowann(:, :, :, 1) + rho_ks(:, :, :, 1) / nkstot_eff
      END IF
      CALL stop_clock('rho_of_q_rotation')

      CALL print_clock('rho_of_q_rotation')
      CALL print_clock('rho_of_q_2ind_FFTs')
      CALL print_clock('rho_of_q_FFTs')

    END DO  ! ik

    DEALLOCATE(evc_k_r_all)

    ! Sum over pools
    CALL mp_sum(rhowann, inter_pool_comm)
    IF (ALLOCATED(rho_bec)) CALL mp_sum(rho_bec, inter_pool_comm)

    CALL stop_clock('rho_of_q')
    CALL print_clock('rho_of_q')
    

  END SUBROUTINE rho_of_q_2ind


  ! ===========================================================================
  !  KS-to-Wannier gauge rotation
  ! ===========================================================================

  SUBROUTINE rotate_rho_ks(ik_eff, ikq)
    !! Rotates the KS orbital density from the KS gauge to the Wannier gauge
    !! using the unitary matrices U read from Wannier90.

    USE io_global,        ONLY : stdout, ionode
    USE wvfct,            ONLY : npw, nbnd, npwx, current_k
    USE lsda_mod,         ONLY : lsda, isk, nspin, current_spin
    USE noncollin_module, ONLY : npol, nspin_mag
    USE klist,            ONLY : ngk, xk, igk_k, nkstot, nks
    USE uspp,             ONLY : nkb, vkb
    USE fft_base,         ONLY : dfftp
    USE buffers,          ONLY : get_buffer, save_buffer
    USE control_kcw,      ONLY : read_unitary_matrix, spin_component, unimatrx, &
                                  nkstot_eff, unimatrx_opt, num_wann,            &
                                  has_disentangle, kcw_iverbosity
    USE paw_variables,    ONLY : okpaw

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: ik_eff, ikq

    INTEGER :: dim_ks, ir, nband, mband, iband, jband
    INTEGER :: j, nnr, lda_blk
    LOGICAL :: uni_opt
    LOGICAL, PARAMETER :: verify_rotate = .FALSE.
    COMPLEX(DP) :: alpha
    COMPLEX(DP), PARAMETER :: one_c = (1.0_DP, 0.0_DP), zero_c = (0.0_DP, 0.0_DP)
    ! Fused rotations CL = Uo(ik).U(ik), CR = Uo(ikq).U(ikq) (computed once);
    ! tcol holds one rotated column over the grid (memory-light: nnr*dim_ks).
    COMPLEX(DP), ALLOCATABLE :: CL(:,:), CR(:,:), CLc(:,:), tcol(:,:)

    uni_opt = .TRUE.
    dim_ks  = nbnd_eff
    IF (.NOT. has_disentangle) dim_ks = num_wann

    rho_bec_opt = ZERO

    IF (okpaw) THEN
      DO nband = 1, dim_ks
        DO mband = 1, dim_ks
          DO jband = 1, num_wann
            DO iband = 1, num_wann
              CALL rotate_rho_bec(mband, nband, iband, jband, ik_eff, ikq, uni_opt)
            END DO
          END DO
        END DO
      END DO
    END IF

    ! --- Density rotation: KS -> Wannier gauge (fused unitaries + BLAS) ---
    ! The original per-grid-point transform is
    !   rhowann(ir) += (Uo(ik) U(ik))^H . (rho_ks(ir)/Nk) . (Uo(ikq) U(ikq))
    ! Fuse the two unitaries once into CL, CR, then sweep all grid points with
    ! BLAS instead of nnr tiny MATMULs:
    !   per j:  tcol(ir,m) = (1/Nk) sum_n rho_ks(ir,m,n) CR(n,j)   [ZGEMV]
    !           rhowann(:,:,j) += tcol . conjg(CL)                 [ZGEMM]
    nnr     = dfftp%nnr
    lda_blk = SIZE(rho_ks, 1) * SIZE(rho_ks, 2)
    alpha   = CMPLX(1.0_DP / REAL(nkstot_eff, DP), 0.0_DP, KIND=DP)

    ALLOCATE(CL(dim_ks, num_wann), CR(dim_ks, num_wann), CLc(dim_ks, num_wann))
    ALLOCATE(tcol(nnr, dim_ks))

    CL  = MATMUL(unimatrx_opt(1:dim_ks, 1:num_wann, ik_eff), &
                 unimatrx(1:num_wann, 1:num_wann, ik_eff))
    CR  = MATMUL(unimatrx_opt(1:dim_ks, 1:num_wann, ikq), &
                 unimatrx(1:num_wann, 1:num_wann, ikq))
    CLc = CONJG(CL)

    IF (verify_rotate) THEN
      ! Debug-only: recompute via the original per-grid-point transform and
      ! report the largest deviation. Dead code when verify_rotate = .FALSE.
      BLOCK
        COMPLEX(DP), ALLOCATABLE :: w1(:,:), ro(:,:), w2(:,:), rho_chk(:,:,:)
        REAL(DP) :: maxdiff
        ALLOCATE(w1(dim_ks, num_wann), ro(num_wann, num_wann), w2(num_wann, num_wann))
        ALLOCATE(rho_chk(nnr, num_wann, num_wann))
        DO j = 1, num_wann
          CALL ZGEMV('N', nnr*dim_ks, dim_ks, alpha, rho_ks(1,1,1,1), lda_blk, &
                     CR(1,j), 1, zero_c, tcol, 1)
          CALL ZGEMM('N', 'N', nnr, num_wann, dim_ks, one_c, tcol, nnr, &
                     CLc, dim_ks, zero_c, rho_chk(1,1,j), nnr)
        END DO
        maxdiff = 0.0_DP
        DO ir = 1, nnr
          w1 = MATMUL(rho_ks(ir,1:dim_ks,1:dim_ks,1) / nkstot_eff, &
                      unimatrx_opt(1:dim_ks,1:num_wann,ikq))
          ro = MATMUL(CONJG(TRANSPOSE(unimatrx_opt(1:dim_ks,1:num_wann,ik_eff))), w1)
          w1(1:num_wann,1:num_wann) = MATMUL(ro, unimatrx(1:num_wann,1:num_wann,ikq))
          w2 = MATMUL(CONJG(TRANSPOSE(unimatrx(1:num_wann,1:num_wann,ik_eff))), &
                      w1(1:num_wann,1:num_wann))
          maxdiff = MAX(maxdiff, MAXVAL(ABS(rho_chk(ir,:,:) - w2)))
        END DO
        WRITE(stdout,'(5X,A,ES12.3)') &
            'INFO: verify rotate_rho_ks, max|new-ref| = ', maxdiff
        rhowann(:,1:num_wann,1:num_wann,1) = rhowann(:,1:num_wann,1:num_wann,1) + rho_chk
        DEALLOCATE(w1, ro, w2, rho_chk)
      END BLOCK
    ELSE
      DO j = 1, num_wann
        CALL ZGEMV('N', nnr*dim_ks, dim_ks, alpha, rho_ks(1,1,1,1), lda_blk, &
                   CR(1,j), 1, zero_c, tcol, 1)
        CALL ZGEMM('N', 'N', nnr, num_wann, dim_ks, one_c, tcol, nnr, &
                   CLc, dim_ks, one_c, rhowann(1,1,j,1), nnr)
      END DO
    END IF

    DEALLOCATE(CL, CR, CLc, tcol)

    ! --- PAW bec: second rotation (optimal -> final) ---
    IF (okpaw) THEN
      uni_opt = .FALSE.
      DO nband = 1, num_wann
        DO mband = 1, num_wann
          DO jband = 1, num_wann
            DO iband = 1, num_wann
              CALL rotate_rho_bec(nband, mband, iband, jband, ik_eff, ikq, uni_opt)
            END DO
          END DO
        END DO
      END DO
    END IF

  END SUBROUTINE rotate_rho_ks


  SUBROUTINE rotate_rho_bec(mband, nband, iband, jband, ik_eff, ikq, uni_opt)
    !! Rotates the projector overlaps (becpsi/becphi) to the Wannier gauge.

    USE wvfct,            ONLY : npw, nbnd, npwx, current_k
    USE lsda_mod,         ONLY : lsda, isk, nspin, current_spin
    USE noncollin_module, ONLY : npol, nspin_mag
    USE klist,            ONLY : ngk, xk, igk_k, nkstot, nks
    USE uspp,             ONLY : okvan, nkb, ijtoh, ofsbeta
    USE uspp_param,       ONLY : upf, nh
    USE buffers,          ONLY : get_buffer
    USE control_kcw,      ONLY : read_unitary_matrix, spin_component, unimatrx, &
                                  unimatrx_opt, num_wann, kcw_iverbosity, nkstot_eff
    USE paw_variables,    ONLY : okpaw
    USE ions_base,        ONLY : nat, ityp

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nband, mband, iband, jband
    INTEGER, INTENT(IN) :: ik_eff, ikq
    LOGICAL, INTENT(IN) :: uni_opt

    INTEGER     :: ikb, jkb, jh, ih, ia, nt
    COMPLEX(DP) :: u_aux, cu_aux

    IF (uni_opt) THEN
      u_aux  = unimatrx_opt(nband, jband, ikq)
      cu_aux = CONJG(unimatrx_opt(mband, iband, ik_eff))
    ELSE
      u_aux  = unimatrx(nband, jband, ikq)
      cu_aux = CONJG(unimatrx(mband, iband, ik_eff))
    END IF

    DO ia = 1, nat
      nt = ityp(ia)
      IF (.NOT. upf(nt)%tpawp) CYCLE

      DO ih = 1, nh(nt)
        ikb = ofsbeta(ia) + ih
        DO jh = 1, nh(nt)
          jkb = ofsbeta(ia) + jh
          IF (uni_opt) THEN
            rho_bec_opt(iband, jband, jkb, ikb) = &
                rho_bec_opt(iband, jband, jkb, ikb) &
                + cu_aux * CONJG(becphi%k(jkb, mband+(iband_start-1))) * becpsi%k(ikb, nband+(iband_start-1)) * u_aux
          ELSE
            rho_bec(iband, jband, jkb, ikb) = &
                rho_bec(iband, jband, jkb, ikb) &
                + cu_aux * rho_bec_opt(mband, nband, jkb, ikb) * u_aux
          END IF
        END DO
      END DO
    END DO

  END SUBROUTINE rotate_rho_bec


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
      ALLOCATE(rho_bec_opt(num_bands, num_bands, nkb, nkb))
      rho_bec_opt = CMPLX(0.D0, 0.D0, kind=DP)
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
