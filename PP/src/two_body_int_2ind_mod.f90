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
  !  Diagonal Wannier density construction (Wannier gauge, pre-rotated basis)
  ! ===========================================================================

  SUBROUTINE rho_of_q_1ind(iq, num_bands)
    !! Builds the diagonal Wannier densities rho_ii(r) for a given q, directly in
    !! the Wannier gauge from the pre-rotated wfc / projector overlaps:
    !!   rho_ii^q(r) = sum_k conj(w_i,k(r)) w_i,k+q(r) exp(-iG.r) / omega
    !! For US/PAW it assembles the diagonal overlap product, summed over k,
    !!   rho_bec_d(i,jkb,ikb) = sum_k conj(<beta_jkb|w_i,k>) <beta_ikb|w_i,k+q>.
    !! Merge of the former build_rhowann_2ind + rho_of_q_1ind; the density-level
    !! rotation is no longer needed (basis rotated once in build_wann_basis).

    USE two_body_int,     ONLY : becpsi, becphi, addus_r, igk_k_all_w, ngk_all_w, &
                                  iubec_wann_allk
    USE coulomb,          ONLY : setup_coulomb
    USE fft_base,         ONLY : dffts, dfftp
    USE fft_wave,         ONLY : invfft_wave
    USE fft_interfaces,   ONLY : fft_interpolate
    USE klist,            ONLY : nkstot, xk, igk_k, ngk, nks
    USE mp,               ONLY : mp_sum
    USE mp_pools,         ONLY : inter_pool_comm
    USE control_kcw,      ONLY : nkstot_eff, iuwfc_wann, iuwfc_wann_allk,         &
                                  spin_component, num_wann, kcw_iverbosity,        &
                                  map_ikq, shift_1bz, evc0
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
    INTEGER  :: i, ip, lrwfc, lrbec
    INTEGER  :: ia, nt, ih, jh, ikb, jkb
    LOGICAL  :: have_bec
    REAL(DP) :: xq(3), g_vect(3)

    COMPLEX(DP) :: evc0_kq(npwx*npol, num_bands)
    COMPLEX(DP) :: evc_k_g(npwx*npol), evc_kq_g(npwx*npol), phase(dffts%nnr)
    COMPLEX(DP) :: evc_k_r(dffts%nnr, npol), evc_kq_r(dffts%nnr, npol)
    COMPLEX(DP) :: rho_s(dffts%nnr), rho_d(dfftp%nnr)
    COMPLEX(DP), ALLOCATABLE :: becphi_w(:,:), becpsi_w(:,:)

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
    WRITE(stdout, '(   8X, "The (diagonal) Wannier density at  q = ", 3F12.7, "  [Cart ]")') xq(:)
    WRITE(stdout, '(   8X, 78("="), /)')

    IF (.NOT. ALLOCATED(rho_wann)) THEN
      print *, "rho_wann is not allocated!"
      RETURN
    END IF

    ! Build the map k+q -> k' (result stored in map_ikq, shift_1bz)
    CALL compute_map_ikq_single(iq)

    IF (kcw_iverbosity > 1) &
        WRITE(stdout, '(/, 5X, "INFO: Computing diagonal density (1 index, Wannier gauge)")')

    rho_wann = ZERO
    IF (ALLOCATED(rho_bec_d)) rho_bec_d = ZERO

    IF (have_bec) ALLOCATE(becphi_w(nkb, num_wann), becpsi_w(nkb, num_wann))

    DO ik = 1, nks
      IF (lsda) current_spin = isk(ik)
      IF (lsda .AND. current_spin /= spin_component) CYCLE

      global_ik = global_kpoint_index(nkstot, ik)
      ik_eff    = global_ik - (spin_component - 1) * nkstot_eff

      ! Rotated Wannier wfc at k (per-pool) and k+q (all-k)
      CALL get_buffer(evc0, lrwfc, iuwfc_wann, ik)
      npw_k = ngk(ik)

      ikq       = map_ikq(ik_eff)
      g_vect(:) = shift_1bz(:, ik_eff)
      phase(:)  = ZERO
      CALL calculate_phase(g_vect, phase)

      CALL get_buffer(evc0_kq, lrwfc, iuwfc_wann_allk, ikq)
      npw_kq = ngk_all_w(ikq)

      ! Rotated projector overlaps: becphi_w at k, becpsi_w at k+q
      IF (have_bec) THEN
        CALL get_buffer(becphi_w, lrbec, iubec_wann_allk, ik_eff)
        CALL get_buffer(becpsi_w, lrbec, iubec_wann_allk, ikq)
        ! Expose last-k overlaps for the non-rotation one_center_int_2ind path
        becphi%k(:, 1:num_wann) = becphi_w(:, :)
        becpsi%k(:, 1:num_wann) = becpsi_w(:, :)
      END IF

      DO i = 1, num_wann
        ! rho_ii(r) = conj(w_i,k) w_i,k+q phase / omega  (diagonal only)
        evc_k_g(:)   = evc0(:, i)
        evc_k_r(:,:) = ZERO
        CALL invfft_wave(npwx, npw_k, igk_k(:, ik), evc_k_g, evc_k_r)

        evc_kq_g(:)   = evc0_kq(:, i)
        evc_kq_r(:,:) = ZERO
        CALL invfft_wave(npwx, npw_kq, igk_k_all_w(:, ikq), evc_kq_g, evc_kq_r)

        rho_s(:) = ZERO
        DO ip = 1, npol
          rho_s(:) = CONJG(evc_k_r(:, ip)) * evc_kq_r(:, ip) * phase(:) / omega
        END DO

        IF (doublegrid) THEN
          CALL fft_interpolate(dffts, rho_s, dfftp, rho_d)
        ELSE
          rho_d(:) = rho_s(:)
        END IF

        IF (have_bec) CALL addus_r(rho_d, becphi_w(:, i), becpsi_w(:, i))

        rho_wann(:, i, 1) = rho_wann(:, i, 1) + rho_d(:) / nkstot_eff
      END DO  ! i

      ! Diagonal PAW projector-overlap product (summed over k)
      IF (have_bec .AND. okpaw .AND. ALLOCATED(rho_bec_d)) THEN
        DO ia = 1, nat
          nt = ityp(ia)
          IF (.NOT. upf(nt)%tpawp) CYCLE
          DO ih = 1, nh(nt)
            ikb = ofsbeta(ia) + ih
            DO jh = 1, nh(nt)
              jkb = ofsbeta(ia) + jh
              DO i = 1, num_wann
                rho_bec_d(i, jkb, ikb) = rho_bec_d(i, jkb, ikb) &
                    + CONJG(becphi_w(jkb, i)) * becpsi_w(ikb, i)
              END DO
            END DO
          END DO
        END DO
      END IF
    END DO  ! ik

    IF (ALLOCATED(becphi_w)) DEALLOCATE(becphi_w, becpsi_w)

    CALL mp_sum(rho_wann, inter_pool_comm)
    IF (ALLOCATED(rho_bec_d)) CALL mp_sum(rho_bec_d, inter_pool_comm)

    CALL stop_clock('rho_of_q')

  END SUBROUTINE rho_of_q_1ind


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
