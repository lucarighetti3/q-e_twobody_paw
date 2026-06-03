!
! Copyright (C) 2001-2021 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!

MODULE two_body_int_2ind
  !! Reduced-index two-body Coulomb integral evaluation.
  !!
  !!     V_ijij = (ii|jj) = \int\int rho_ii(r) v(r,r') rho_jj(r') dr dr'
  !!

  !!
  !! Wannier gauge (read_unitary_matrix = .TRUE.): the diagonal Wannier density
  !! is NOT a function of the diagonal KS densities alone, so the full KS
  !! density block rho_nm IS built (transiently, per k) and rotated EXACTLY with
  !! the same two-stage transform as two_body_int::rotate_rho_ks; only the
  !! diagonal of the rotated result is retained in rho_wann.  The PAW projector
  !! overlaps are rotated the same exact way (rotate_rho_bec_2ind) keeping only
  !! rho_bec_d(i) = rho_bec(i,i).  

  USE kinds,             ONLY : DP
  USE noncollin_module,  ONLY : npol
  USE becmod,            ONLY : bec_type

  IMPLICIT NONE

  COMPLEX(KIND=DP), PARAMETER :: ZERO = (0.D0, 0.D0)

  COMPLEX(DP), ALLOCATABLE :: rho_wann(:,:,:)
  !! Diagonal Wannier density rho_ii(r); dimension (dfftp%nnr, num_bands, nrho).

  COMPLEX(DP), ALLOCATABLE :: rho_bec_d(:,:,:)
  !! Diagonal projector overlaps for the PAW one-center term, single band
  !! index; dimension (num_bands, nkb, nkb).  rho_bec_d(i,:,:) = rho_bec(i,i,:,:).

  COMPLEX(DP), ALLOCATABLE :: rho_bec_opt(:,:,:,:)
  !! Optimal-gauge intermediate for the exact rho_bec rotation; full band-pair
  !! (num_wann, num_wann, nkb, nkb) but transient (no grid factor).

  COMPLEX(DP), ALLOCATABLE :: rhog_i_all(:,:)
  !! Cached reciprocal-space diagonal densities rhog_ii (ngm, num_bands).
  !! rho_ii does not depend on j, so caching the FFT once per q turns the
  !! O(N^2) density FFTs of the integration loop into O(N).

CONTAINS

  ! ===========================================================================
  !  Diagonal storage management
  ! ===========================================================================

  SUBROUTINE allocate_rho_2ind(num_bands)
    !! Allocate the diagonal Wannier-density array used by the 2-index path.

    USE fft_base,    ONLY : dfftp
    USE gvect,       ONLY : ngm
    USE control_kcw, ONLY : nrho

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: num_bands

    IF (.NOT. ALLOCATED(rho_wann))   ALLOCATE(rho_wann(dfftp%nnr, num_bands, nrho))
    IF (.NOT. ALLOCATED(rhog_i_all)) ALLOCATE(rhog_i_all(ngm, num_bands))
    rho_wann   = ZERO
    rhog_i_all = ZERO

  END SUBROUTINE allocate_rho_2ind


  SUBROUTINE deallocate_rho_2ind()
    !! Release the persistent diagonal arrays.
    IMPLICIT NONE
    IF (ALLOCATED(rho_wann))    DEALLOCATE(rho_wann)
    IF (ALLOCATED(rhog_i_all))  DEALLOCATE(rhog_i_all)
    IF (ALLOCATED(rho_bec_d))   DEALLOCATE(rho_bec_d)
    IF (ALLOCATED(rho_bec_opt)) DEALLOCATE(rho_bec_opt)
  END SUBROUTINE deallocate_rho_2ind


  SUBROUTINE allocate_bec_2ind(num_bands)
    !! Allocate becpsi/becphi, the diagonal rho_bec_d, and the real-space
    !! augmentation tables. Diagonal-storage counterpart of
    !! two_body_int::allocate_bec_var (which allocates the O(N^2) rho_bec).

    USE becmod,       ONLY : allocate_bec_type
    USE uspp,         ONLY : nkb
    USE io_global,    ONLY : stdout
    USE wvfct,        ONLY : nbnd
    USE fft_base,     ONLY : dfftp
    USE realus,       ONLY : tabp, qpointlist
    USE control_kcw,  ONLY : read_unitary_matrix
    USE two_body_int, ONLY : becpsi, becphi

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: num_bands

    IF (read_unitary_matrix) THEN
      ALLOCATE(rho_bec_d(num_bands, nkb, nkb))
      rho_bec_d = ZERO
    END IF

    WRITE(stdout, '(5X, A, I4)') 'Using PAW or USPP (2-index): Allocating becpsi for nkb =', nkb
    CALL allocate_bec_type(nkb, nbnd, becpsi)
    CALL allocate_bec_type(nkb, nbnd, becphi)

    CALL qpointlist(dfftp, tabp)

  END SUBROUTINE allocate_bec_2ind


  ! ===========================================================================
  !  PW integral pieces evaluated on the diagonal densities
  ! ===========================================================================

  SUBROUTINE calc_potential_j(iq, j_wann)
    !! Compute the bare potential in reciprocal space for the diagonal density
    !! rho_jj. Mirror of two_body_int::calc_potential_jb at (b=j, j=j), reading
    !! rho_wann and reusing the grid-sized work buffers of two_body_int.

    USE two_body_int, ONLY : rhog_bj_wann, delta_vg, delta_vg_, vh_rhog, &
                             delta_vr, delta_vr_, rhor

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: iq, j_wann
    INTEGER :: ip

    rhog_bj_wann = ZERO
    delta_vg     = ZERO
    delta_vg_    = ZERO
    vh_rhog      = ZERO
    delta_vr     = ZERO
    delta_vr_    = ZERO
    rhor         = ZERO

    ip = 1  ! nrho = 1
    rhor(:, ip) = rho_wann(:, j_wann, ip)
    CALL bare_pot(rhor, rhog_bj_wann, vh_rhog, delta_vr, delta_vg, iq, delta_vr_, delta_vg_)

  END SUBROUTINE calc_potential_j


  SUBROUTINE precompute_rhog_i(num_bands)
    !! FFT every diagonal Wannier density rho_ii to reciprocal space once per q,
    !! caching the results in rhog_i_all. Since rho_ii does not depend on j,
    !! this replaces the O(N^2) density FFTs of the integration loop with O(N).
    !! Per-band counterpart of two_body_int::calc_rhog_ia at (i=i, a=i).

    USE two_body_int,   ONLY : aux
    USE fft_base,       ONLY : dfftp
    USE fft_interfaces, ONLY : fwfft

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: num_bands
    INTEGER :: i_wann

    DO i_wann = 1, num_bands
      aux    = ZERO
      aux(:) = rho_wann(:, i_wann, 1)
      CALL fwfft('Rho', aux, dfftp)
      rhog_i_all(:, i_wann) = aux(dfftp%nl(:))
    END DO

  END SUBROUTINE precompute_rhog_i


  SUBROUTINE integrate_pw_i(i_wann, num_bands, pw_integral)
    !! Plane-wave integral for the diagonal density rho_ii using the cached
    !! rhog_i_all: feeds the cached column to the shared rhog_ia_wann buffer and
    !! reuses two_body_int::integrate_pw (no duplicated dot-product logic).

    USE two_body_int, ONLY : rhog_ia_wann, integrate_pw

    IMPLICIT NONE

    INTEGER,     INTENT(IN)  :: i_wann, num_bands
    COMPLEX(DP), INTENT(OUT) :: pw_integral(:)

    rhog_ia_wann(:, 1) = rhog_i_all(:, i_wann)
    CALL integrate_pw(num_bands, pw_integral)

  END SUBROUTINE integrate_pw_i


  ! ===========================================================================
  !  PAW one-center integral on the diagonal (V^1_ijij)
  ! ===========================================================================

  SUBROUTINE one_center_int_2ind(iq, i_wann, j_wann, num_bands, one_center_integral)
    !! PAW one-center correction for the diagonal element V^1_ijij.
    !! Diagonal-storage counterpart of two_body_int::one_center_int evaluated
    !! at (a=i, b=j): in the rotated gauge it reads the single-band-index
    !! rho_bec_d(i) = rho_bec(i,i); otherwise it uses becphi/becpsi directly.

    USE ions_base,        ONLY : nat, ityp
    USE uspp_param,       ONLY : nh, upf
    USE uspp,             ONLY : ofsbeta
    USE paw_exx,          ONLY : ke
    USE noncollin_module, ONLY : nspin_mag
    USE control_kcw,      ONLY : nqstot, read_unitary_matrix
    USE two_body_int,     ONLY : becpsi, becphi

    IMPLICIT NONE

    INTEGER,     INTENT(IN)  :: iq
    INTEGER,     INTENT(IN)  :: i_wann, j_wann
    INTEGER,     INTENT(IN)  :: num_bands
    COMPLEX(DP), INTENT(OUT) :: one_center_integral(:)

    INTEGER  :: nt, ia, is
    INTEGER  :: lh, mh, ch, dh
    INTEGER  :: l_kb, m_kb, c_kb, d_kb, lmcd0
    REAL(DP) :: weight_q, prefactor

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
              DO is = 1, nspin_mag
                IF (read_unitary_matrix) THEN
                  one_center_integral(is) = one_center_integral(is)         &
                      + prefactor * ke(nt)%k(lh, mh, ch, dh)               &
                      * rho_bec_d(i_wann, l_kb, m_kb)                      &
                      * rho_bec_d(j_wann, c_kb, d_kb)
                ELSE
                  one_center_integral(is) = one_center_integral(is)         &
                      + prefactor * ke(nt)%k(lh, mh, ch, dh)               &
                      * CONJG(becphi%k(l_kb, i_wann)) * becpsi%k(m_kb, i_wann) &
                      * CONJG(becphi%k(c_kb, j_wann)) * becpsi%k(d_kb, j_wann)
                END IF
              END DO  ! is
            END DO  ! lh
          END DO  ! mh
        END DO  ! ch
      END DO  ! dh
    END DO  ! ia

  END SUBROUTINE one_center_int_2ind


  ! ===========================================================================
  !  Diagonal Wannier density construction
  ! ===========================================================================

  SUBROUTINE build_rhowann_2ind(iq, num_bands)
    !! Builds the diagonal Wannier densities rho_ii(r) into rho_wann for a
    !! given q.

    USE control_kcw,  ONLY : num_wann
    USE coulomb,      ONLY : setup_coulomb
    USE klist,        ONLY : nkstot, xk
    USE io_global,    ONLY : stdout
    USE wvfct,        ONLY : npwx, nbnd

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: iq
    INTEGER, INTENT(IN) :: num_bands

    REAL(DP) :: xq(3)
    INTEGER  :: igk_k_all(npwx, nkstot), ngk_all(nkstot)

    num_wann = nbnd

    ! Broadcast all WFs across pools (needed for pool parallelisation)
    CALL bcast_wfc(igk_k_all, ngk_all)

    CALL setup_coulomb()

    xq(:) = xk(:, iq)

    WRITE(stdout, '(/, 8X, 78("="))')
    WRITE(stdout, '(   8X, "iq = ", I5)') iq
    WRITE(stdout, '(   8X, "The (diagonal) Wannier density at  q = ", 3F12.7, "  [Cart ]")') xq(:)
    WRITE(stdout, '(   8X, 78("="), /)')

    IF (.NOT. ALLOCATED(rho_wann)) THEN
      print *, "rho_wann is not allocated!"
      RETURN
    END IF

    ! Build the map k+q -> k' (result stored in map_ikq, shift_1bz)
    CALL compute_map_ikq_single(iq)

    ! Compute rho_ii(r)
    CALL rho_of_q_1ind(ngk_all, igk_k_all, num_bands)

  END SUBROUTINE build_rhowann_2ind


  SUBROUTINE rho_of_q_1ind(ngk_all, igk_k_all, num_bands)
    !! Computes the diagonal Wannier density rho_ii(r).
    !!
    !! KS gauge: a single band loop forms rho_nn and accumulates it directly
    !! (the full rho_nm block is never built).
    !!
    !! Wannier gauge: the full KS density block rho_ks_blk(:,m,n) is built for
    !! the current k (transient) and rotated EXACTLY to the Wannier gauge by
    !! rotate_rho_ks_2ind, which keeps only the diagonal (rho_wann) and, for
    !! PAW, the diagonal rho_bec_d.  Same arithmetic as the four-index code.

    USE two_body_int,     ONLY : becpsi, becphi, iband_start, nbnd_eff, &
                                  addus_r, compute_becpsi
    USE fft_base,         ONLY : dffts, dfftp
    USE fft_wave,         ONLY : invfft_wave
    USE fft_interfaces,   ONLY : fft_interpolate
    USE klist,            ONLY : nkstot, xk, igk_k, ngk, nks
    USE mp,               ONLY : mp_sum
    USE control_kcw,      ONLY : nkstot_eff, iuwfc_wann_allk, spin_component,   &
                                  num_wann, kcw_iverbosity, map_ikq, shift_1bz,  &
                                  nrho, evc0, read_unitary_matrix
    USE buffers,          ONLY : get_buffer
    USE wvfct,            ONLY : npwx, nbnd
    USE noncollin_module, ONLY : npol
    USE cell_base,        ONLY : omega
    USE paw_variables,    ONLY : okpaw
    USE uspp,             ONLY : okvan, nkb
    USE mp_pools,         ONLY : inter_pool_comm
    USE lsda_mod,         ONLY : lsda, current_spin, isk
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
    COMPLEX(DP) :: rho_s(dffts%nnr), rho_d(dfftp%nnr)

    ! Transient work arrays for the exact Wannier-gauge rotation
    COMPLEX(DP), ALLOCATABLE :: evc_k_r_all(:,:,:)
    COMPLEX(DP), ALLOCATABLE :: rho_ks_blk(:,:,:,:)

    INTEGER, EXTERNAL :: global_kpoint_index
    INTEGER :: global_ik, ik_eff

    CALL start_clock('rho_of_q')

    IF (kcw_iverbosity > 1) THEN
      IF (read_unitary_matrix) THEN
        WRITE(stdout, '(/, 5X, "INFO: Computing diagonal density (1 index, exact rotation)")')
      ELSE
        WRITE(stdout, '(/, 5X, "INFO: Computing diagonal density (1 index, KS gauge)")')
      END IF
    END IF

    IF (ALLOCATED(rho_wann))  rho_wann  = ZERO
    IF (ALLOCATED(rho_bec_d)) rho_bec_d = ZERO

    dim_ks = nbnd_eff

    IF (read_unitary_matrix) THEN
      ALLOCATE(evc_k_r_all(dffts%nnr, npol, dim_ks))
      ALLOCATE(rho_ks_blk(dfftp%nnr, dim_ks, dim_ks, nrho))
      IF (okpaw .AND. .NOT. ALLOCATED(rho_bec_opt)) &
          ALLOCATE(rho_bec_opt(num_bands, num_bands, nkb, nkb))
    END IF

    DO ik = 1, nks
      IF (lsda) current_spin = isk(ik)
      IF (lsda .AND. current_spin /= spin_component) CYCLE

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

      IF (.NOT. read_unitary_matrix) THEN
        ! ===================================================================
        ! KS gauge: single band loop, accumulate the diagonal density (exact)
        ! ===================================================================
        DO nband = 1, dim_ks
          !! iband_start is the index of the first band, default is 1
          evc_k_g(:)    = evc0(:, nband+(iband_start-1))
          rho_s(:)      = ZERO
          evc_kq_r(:,:) = ZERO
          CALL invfft_wave(npwx, npw_k, igk_k(:, ik), evc_k_g, evc_kq_r)
          rho_s(:) = CONJG(evc_kq_r(:, 1))   ! conj(u_k) (npol = 1)

          evc_kq_g(:)   = evc0_kq(:, nband+(iband_start-1))
          evc_kq_r(:,:) = ZERO
          CALL invfft_wave(npwx, npw_kq, igk_k_all(:, ikq), evc_kq_g, evc_kq_r)

          ! rho_nn(r) = conj(u_{k,n}) u_{k+q,n} phase / omega  (smooth grid)
          DO ip = 1, npol
            rho_s(:) = rho_s(:) * evc_kq_r(:, ip) * phase(:) / omega
          END DO

          ! Interpolate to dense grid BEFORE augmentation (addus_r indexes the
          ! dense augmentation boxes), as in rho_of_q_2ind.
          IF (doublegrid) THEN
            CALL fft_interpolate(dffts, rho_s, dfftp, rho_d)
          ELSE
            rho_d(:) = rho_s(:)
          END IF

          IF (okvan .OR. okpaw) THEN
            CALL addus_r(rho_d, becphi%k(:, nband+(iband_start-1)), &
                         becpsi%k(:, nband+(iband_start-1)))
          END IF

          rho_wann(:, nband, 1) = rho_wann(:, nband, 1) + rho_d(:) / nkstot_eff
        END DO  ! nband

        num_wann = num_bands

      ELSE
        ! ===================================================================
        ! Wannier gauge: build the full KS block, rotate exactly, keep diag
        ! ===================================================================
        rho_ks_blk = ZERO

        CALL start_clock('invfft_k_all')
        ! Precompute u_k(r) for every mband once (depends only on mband)
        DO mband = 1, dim_ks
          evc_k_g(:)             = evc0(:, mband+(iband_start-1))
          evc_k_r_all(:,:,mband) = ZERO
          CALL invfft_wave(npwx, npw_k, igk_k(:, ik), evc_k_g, evc_k_r_all(:,:,mband))
        END DO

        CALL stop_clock('invfft_k_all')

        CALL start_clock('invfft_kq_all')
        DO nband = 1, dim_ks
          evc_kq_g(:)   = evc0_kq(:, nband+(iband_start-1))
          evc_kq_r(:,:) = ZERO
          CALL invfft_wave(npwx, npw_kq, igk_k_all(:, ikq), evc_kq_g, evc_kq_r)

          DO mband = 1, dim_ks
            ! rho_nm(r) = conj(u_{k,m}) u_{k+q,n} phase / omega
            rho_s(:) = ZERO
            DO ip = 1, npol
              rho_s(:) = CONJG(evc_k_r_all(:, ip, mband)) * evc_kq_r(:, ip) * phase(:) / omega
            END DO

            IF (doublegrid) THEN
              CALL fft_interpolate(dffts, rho_s, dfftp, rho_ks_blk(:, mband, nband, 1))
            ELSE
              rho_ks_blk(:, mband, nband, 1) = rho_s(:)
            END IF

            IF (okvan .OR. okpaw) THEN
              CALL addus_r(rho_ks_blk(:, mband, nband, 1), becphi%k(:, mband+(iband_start-1)), &
                           becpsi%k(:, nband+(iband_start-1)))
            END IF
          END DO  ! mband
        END DO  ! nband
        CALL stop_clock('invfft_kq_all')

        num_wann = num_bands

        CALL start_clock('rotate_rho_ks')
        ! Exact KS -> Wannier rotation, diagonal output
        CALL rotate_rho_ks_2ind(ik_eff, ikq, rho_ks_blk, dim_ks, num_bands)

        CALL stop_clock('rotate_rho_ks')
      END IF
    END DO  ! ik

    CALL print_clock('invfft_k_all')
    CALL print_clock('invfft_kq_all')
    CALL print_clock('rotate_rho_ks')
    
    IF (ALLOCATED(evc_k_r_all)) DEALLOCATE(evc_k_r_all)
    IF (ALLOCATED(rho_ks_blk))  DEALLOCATE(rho_ks_blk)
    IF (ALLOCATED(rho_bec_opt)) DEALLOCATE(rho_bec_opt)

    ! Sum over pools
    CALL mp_sum(rho_wann, inter_pool_comm)
    IF (ALLOCATED(rho_bec_d)) CALL mp_sum(rho_bec_d, inter_pool_comm)

    CALL stop_clock('rho_of_q')
    CALL print_clock('rho_of_q')

  END SUBROUTINE rho_of_q_1ind


  ! ===========================================================================
  !  KS-to-Wannier gauge rotation (exact, diagonal output)
  ! ===========================================================================

  SUBROUTINE rotate_rho_ks_2ind(ik_eff, ikq, rho_ks_blk, dim_ks, num_bands)
    !! Rotates the full KS density block to the Wannier gauge with the exact
    !! two-stage transform of two_body_int::rotate_rho_ks (optimal gauge then
    !! final gauge), keeping ONLY the diagonal:
    !!     rho_wann(ir,i) += [ U^dag (rho_ks/Nk) U ]_{ii}
    !! For PAW it delegates the (also exact) projector rotation to
    !! rotate_rho_bec_2ind, keeping only rho_bec_d(i) = rho_bec(i,i).

    USE fft_base,      ONLY : dfftp
    USE control_kcw,   ONLY : unimatrx, unimatrx_opt, num_wann, nkstot_eff, &
                              has_disentangle
    USE two_body_int,  ONLY : nbnd_eff
    USE paw_variables, ONLY : okpaw
    USE io_global,     ONLY : stdout

    IMPLICIT NONE

    INTEGER,     INTENT(IN)            :: ik_eff, ikq, dim_ks, num_bands
    COMPLEX(DP), INTENT(IN), CONTIGUOUS :: rho_ks_blk(:,:,:,:)

    INTEGER :: ir, iband, nband, mband, jband, dks
    INTEGER :: i, nnr, lda_blk
    LOGICAL :: uni_opt
    LOGICAL, PARAMETER :: verify_rotate = .FALSE.
    COMPLEX(DP) :: alpha
    COMPLEX(DP), PARAMETER :: one_c = (1.0_DP, 0.0_DP), zero_c = (0.0_DP, 0.0_DP)
    COMPLEX(DP), ALLOCATABLE :: CL(:,:), CR(:,:), CLc(:,:), tcol(:,:)

    dks = nbnd_eff
    IF (.NOT. has_disentangle) dks = num_wann

    nnr     = SIZE(rho_ks_blk, 1)
    lda_blk = SIZE(rho_ks_blk, 1) * SIZE(rho_ks_blk, 2)
    alpha   = CMPLX(1.0_DP / REAL(nkstot_eff, DP), 0.0_DP, KIND=DP)

    ALLOCATE(CL(dks, num_wann), CR(dks, num_wann), CLc(dks, num_wann))
    ALLOCATE(tcol(nnr, dks))
    CL  = MATMUL(unimatrx_opt(1:dks, 1:num_wann, ik_eff), &
                 unimatrx(1:num_wann, 1:num_wann, ik_eff))
    CR  = MATMUL(unimatrx_opt(1:dks, 1:num_wann, ikq), &
                 unimatrx(1:num_wann, 1:num_wann, ikq))
    CLc = CONJG(CL)

    ! --- PAW bec: first rotation (KS -> optimal gauge) ---
    IF (okpaw) THEN
      rho_bec_opt = ZERO
      uni_opt = .TRUE.
      DO nband = 1, dks
        DO mband = 1, dks
          DO jband = 1, num_wann
            DO iband = 1, num_wann
              CALL rotate_rho_bec_2ind(mband, nband, iband, jband, ik_eff, ikq, uni_opt)
            END DO
          END DO
        END DO
      END DO
    END IF

    ! --- Density rotation: KS -> Wannier gauge, diagonal kept (fused + BLAS) ---
    ! Only the diagonal i of (Uo(ik)U(ik))^H (rho_ks/Nk) (Uo(ikq)U(ikq)) is kept:
    !   per i:  tcol(ir,m) = (1/Nk) sum_n rho_ks_blk(ir,m,n) CR(n,i)   [ZGEMV]
    !           rho_wann(ir,i) += sum_m tcol(ir,m) conjg(CL(m,i))      [ZGEMV]
    IF (verify_rotate) THEN
      ! Debug-only: recompute via the original per-grid-point transform and
      ! report the largest deviation. Dead code when verify_rotate = .FALSE.
      BLOCK
        COMPLEX(DP), ALLOCATABLE :: w1(:,:), ro(:,:), w2(:,:), rd(:,:)
        REAL(DP) :: maxdiff
        ALLOCATE(w1(dks, num_wann), ro(num_wann, num_wann), w2(num_wann, num_wann))
        ALLOCATE(rd(nnr, num_wann))
        DO i = 1, num_wann
          CALL ZGEMV('N', nnr*dks, dks, alpha, rho_ks_blk(1,1,1,1), lda_blk, &
                     CR(1,i), 1, zero_c, tcol, 1)
          CALL ZGEMV('N', nnr, dks, one_c, tcol, nnr, CLc(1,i), 1, zero_c, rd(1,i), 1)
        END DO
        maxdiff = 0.0_DP
        DO ir = 1, nnr
          w1 = MATMUL(rho_ks_blk(ir,1:dks,1:dks,1) / nkstot_eff, &
                      unimatrx_opt(1:dks,1:num_wann,ikq))
          ro = MATMUL(CONJG(TRANSPOSE(unimatrx_opt(1:dks,1:num_wann,ik_eff))), w1)
          w1(1:num_wann,1:num_wann) = MATMUL(ro, unimatrx(1:num_wann,1:num_wann,ikq))
          w2 = MATMUL(CONJG(TRANSPOSE(unimatrx(1:num_wann,1:num_wann,ik_eff))), &
                      w1(1:num_wann,1:num_wann))
          DO iband = 1, num_wann
            maxdiff = MAX(maxdiff, ABS(rd(ir,iband) - w2(iband,iband)))
          END DO
        END DO
        WRITE(stdout,'(5X,A,ES12.3)') &
            'INFO: verify rotate_rho_ks_2ind, max|new-ref| = ', maxdiff
        rho_wann(:,1:num_wann,1) = rho_wann(:,1:num_wann,1) + rd
        DEALLOCATE(w1, ro, w2, rd)
      END BLOCK
    ELSE
      DO i = 1, num_wann
        CALL ZGEMV('N', nnr*dks, dks, alpha, rho_ks_blk(1,1,1,1), lda_blk, &
                   CR(1,i), 1, zero_c, tcol, 1)
        CALL ZGEMV('N', nnr, dks, one_c, tcol, nnr, CLc(1,i), 1, one_c, rho_wann(1,i,1), 1)
      END DO
    END IF

    ! --- PAW bec: second rotation (optimal -> final), diagonal kept ---
    IF (okpaw) THEN
      uni_opt = .FALSE.
      DO nband = 1, num_wann
        DO mband = 1, num_wann
          DO iband = 1, num_wann
            CALL rotate_rho_bec_2ind(nband, mband, iband, iband, ik_eff, ikq, uni_opt)
          END DO
        END DO
      END DO
    END IF

    DEALLOCATE(CL, CR, CLc, tcol)

  END SUBROUTINE rotate_rho_ks_2ind


  SUBROUTINE rotate_rho_bec_2ind(mband, nband, iband, jband, ik_eff, ikq, uni_opt)
    !! Rotates the projector overlaps to the Wannier gauge.  Identical
    !! arithmetic to two_body_int::rotate_rho_bec, except that the final-gauge
    !! result is stored in the single-band-index rho_bec_d(iband) (the caller
    !! passes jband = iband so only the diagonal i is accumulated).

    USE uspp,         ONLY : ofsbeta
    USE uspp_param,   ONLY : upf, nh
    USE ions_base,    ONLY : nat, ityp
    USE control_kcw,  ONLY : unimatrx, unimatrx_opt
    USE two_body_int, ONLY : becpsi, becphi, iband_start

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: mband, nband, iband, jband
    INTEGER, INTENT(IN) :: ik_eff, ikq
    LOGICAL, INTENT(IN) :: uni_opt

    INTEGER     :: ia, nt, ih, jh, ikb, jkb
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
                + cu_aux * CONJG(becphi%k(jkb, mband+(iband_start-1))) &
                         * becpsi%k(ikb, nband+(iband_start-1)) * u_aux
          ELSE
            rho_bec_d(iband, jkb, ikb) = &
                rho_bec_d(iband, jkb, ikb) &
                + cu_aux * rho_bec_opt(mband, nband, jkb, ikb) * u_aux
          END IF
        END DO
      END DO
    END DO

  END SUBROUTINE rotate_rho_bec_2ind


  ! ===========================================================================
  !  Output: reduced (two-index) Coulomb matrix element files
  ! ===========================================================================

  SUBROUTINE write_coulomb_2ind(Vintegral, total_integral, num_bands)
    !! Writes the PW-only and total (PW + PAW) V_ijij matrix elements.
    !! The file format matches write_coulomb (4 integer indices + complex value);
    !! each computed element is written as the (i, j, i, j) quadruple so the
    !! output is a subset of the full four-index file and stays parsable by the
    !! same reader.

    USE control_kcw,      ONLY : num_wann
    USE noncollin_module, ONLY : nspin_mag

    IMPLICIT NONE

    INTEGER,     INTENT(IN) :: num_bands
    COMPLEX(DP), INTENT(IN) :: Vintegral(:,:,:), total_integral(:,:,:)

    INTEGER             :: iun_coulomb, i_bnd, j_bnd, is
    CHARACTER(LEN=1024) :: filename

    num_wann = num_bands

    ! --- PW-only integrals ---
    filename    = 'Vcoulomb.txt'
    iun_coulomb = 237
    OPEN(iun_coulomb, FILE=filename)

    DO j_bnd = 1, num_bands
      DO i_bnd = 1, num_bands
        DO is = 1, nspin_mag
          WRITE(iun_coulomb, '(4I5, 3X, 2ES24.16)') &
              i_bnd, j_bnd, i_bnd, j_bnd, &
              REAL(Vintegral(is, i_bnd, j_bnd)), &
              AIMAG(Vintegral(is, i_bnd, j_bnd))
        END DO
      END DO
    END DO
    CLOSE(iun_coulomb)

    ! --- Total integrals (PW + PAW) ---
    filename    = 'Vcoulomb_PAW.txt'
    iun_coulomb = 238
    OPEN(iun_coulomb, FILE=filename)

    WRITE(iun_coulomb, '(A, I5)') &
        '# Coulomb matrix elements U_ijij, num_bands = ', num_bands
    WRITE(iun_coulomb, '(A5, A5, A5, A5, 3X, A24, A24)') &
        '#   i', 'j', 'a', 'b', 'Re(h_ij)', 'Im(h_ij)'

    DO j_bnd = 1, num_bands
      DO i_bnd = 1, num_bands
        DO is = 1, nspin_mag
          WRITE(iun_coulomb, '(4I5, 3X, 2ES24.16)') &
              i_bnd, j_bnd, i_bnd, j_bnd, &
              REAL(total_integral(is, i_bnd, j_bnd)), &
              AIMAG(total_integral(is, i_bnd, j_bnd))
        END DO
      END DO
    END DO
    CLOSE(iun_coulomb)

  END SUBROUTINE write_coulomb_2ind

END MODULE two_body_int_2ind
