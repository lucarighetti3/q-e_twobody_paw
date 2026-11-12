!
! Copyright (C) 2001-2021 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!

MODULE two_body_int
  !! Two-body Coulomb integrals in a Wannier-function basis.
  !!
  !! For every q the code evaluates, for the pairs p = (i,a) of a pair list,
  !! the periodic part of the Wannier pair density directly in G space,
  !!
  !!   rho_p^q(G) = FT[ sum_k conj(w_i,k(r)) w_a,k+q(r) / omega / N_k  +  augmentation ](G),
  !!
  !! never storing it on the real-space grid, and then contracts the densities
  !! with matrix products over the pair index:
  !!
  !!   plane waves : V(i,j,a,b) = w_q omega sum_G conj( v(q+G) rho_bj(G) ) rho_ia(G)
  !!   PAW 1-centre: V(i,j,a,b) = w_q/2  sum_atoms sum_lmcd K_lmcd R_ia(l,m) conj( R_bj(d,c) )
  !!
  !! with v(q+G) the (regularised) Coulomb kernel, rho_bec the k-summed
  !! projector overlaps <w_i,k|beta_l><beta_m|w_a,k+q> and R = rho_bec / N_k.
  !! In both terms the second pair enters as the conjugate of the (b,j) density
  !! at +q, i.e. as the (j,b) density at -q. For q /= 0 the augmentation
  !! function of the atom at R_I carries the phase exp(-iq.(r-T)) (T = lattice
  !! vector of the image), exp(-i(q+G).R_I) Q_ij(q+G) in G space.
  !!
  !! The pair list is either all (i,a) (four-index integrals) or the diagonal
  !! (i,i) (two-index integrals V_ijij). The pair list can be split into
  !! `pair_blocks` blocks to bound the memory: the G-space densities of at most
  !! two blocks are held at once, at the price of recomputing them
  !! pair_blocks*(pair_blocks+1)/2 times instead of once.

  USE kinds,             ONLY : DP
  USE becmod,            ONLY : bec_type

  IMPLICIT NONE

  COMPLEX(DP), PARAMETER :: ZERO = (0.D0, 0.D0)
  COMPLEX(DP), PARAMETER :: ONE  = (1.D0, 0.D0)

  ! ---------------------------------------------------------------------------
  ! Pair list
  ! ---------------------------------------------------------------------------

  INTEGER :: npair = 0
  !! Number of pairs (i,a) in the list
  INTEGER, ALLOCATABLE :: pair_i(:), pair_a(:)
  !! Band indices of pair p: rho_p = conj(w_i) w_a
  INTEGER, ALLOCATABLE :: pair_index(:,:)
  !! Inverse map (i,a) -> p (0 if the pair is not in the list)
  INTEGER :: pair_blocks = 1
  !! Number of blocks the pair list is split into (input, memory knob)
  INTEGER :: nblk_max = 0
  !! Largest block size

  ! ---------------------------------------------------------------------------
  ! Module-level arrays: G-space densities, projector overlaps, kernel
  ! ---------------------------------------------------------------------------

  COMPLEX(DP), ALLOCATABLE :: rhog_blk(:,:), rhog_blk2(:,:)
  !! Pair densities rho_p^q(G) of the current block(s), dimension (ngm, nblk_max)

  COMPLEX(DP), ALLOCATABLE :: rho_bec(:,:,:,:)
  !! rho_bec(i,a,jkb,ikb) = sum_k conj(<beta_jkb|w_i,k>) <beta_ikb|w_a,k+q>

  REAL(DP), ALLOCATABLE :: fac_q(:)
  !! Coulomb kernel v(q+G) for the current q (Gygi-Baldereschi if l_vcut)

  LOGICAL :: lgamma_q = .TRUE.
  !! .TRUE. if the current q is zero (Martyna-Tuckerman applies only there)

  TYPE(bec_type) :: becpsi, becphi
  !! Projector overlap work space (becphi is also used by one_body_int)

  INTEGER :: iband_start
  !! Index of the first band in case exclude_bands in Wannier90 is used
  INTEGER :: nbnd_eff
  !! Number of bands in case exclude_bands in Wannier90 is used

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
  !  Pair list
  ! ===========================================================================

  SUBROUTINE setup_pairs(num_bands, two_index)
    !! Builds the pair list: all (i,a) with p = i + (a-1)*num_bands for the
    !! four-index integrals, or the diagonal (i,i) with p = i for the
    !! two-index integrals. Also fixes the block decomposition.

    USE io_global, ONLY : stdout

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: num_bands
    LOGICAL, INTENT(IN) :: two_index

    INTEGER :: i, a, p

    IF (ALLOCATED(pair_i))     DEALLOCATE(pair_i)
    IF (ALLOCATED(pair_a))     DEALLOCATE(pair_a)
    IF (ALLOCATED(pair_index)) DEALLOCATE(pair_index)

    ALLOCATE(pair_index(num_bands, num_bands))
    pair_index = 0

    IF (two_index) THEN
      npair = num_bands
      ALLOCATE(pair_i(npair), pair_a(npair))
      DO i = 1, num_bands
        pair_i(i) = i
        pair_a(i) = i
        pair_index(i, i) = i
      END DO
    ELSE
      npair = num_bands * num_bands
      ALLOCATE(pair_i(npair), pair_a(npair))
      p = 0
      DO a = 1, num_bands
        DO i = 1, num_bands
          p = p + 1
          pair_i(p) = i
          pair_a(p) = a
          pair_index(i, a) = p
        END DO
      END DO
    END IF

    ! Block decomposition: contiguous blocks of at most nblk_max pairs
    pair_blocks = MAX(1, MIN(pair_blocks, npair))
    nblk_max    = (npair + pair_blocks - 1) / pair_blocks
    pair_blocks = (npair + nblk_max - 1) / nblk_max

    WRITE(stdout, '(/, 5X, "INFO: pair list: ", I8, " pairs in ", I4, " block(s) of at most ", I8)') &
        npair, pair_blocks, nblk_max

  END SUBROUTINE setup_pairs


  SUBROUTINE block_range(ib, p1, p2)
    !! First and last pair of block ib.
    IMPLICIT NONE
    INTEGER, INTENT(IN)  :: ib
    INTEGER, INTENT(OUT) :: p1, p2
    p1 = (ib - 1) * nblk_max + 1
    p2 = MIN(ib * nblk_max, npair)
  END SUBROUTINE block_range


  ! ===========================================================================
  !  Allocation
  ! ===========================================================================

  SUBROUTINE allocate_pw_vars()
    !! Allocate the G-space density block(s) and the kernel.

    USE gvect,     ONLY : ngm
    USE mp,        ONLY : mp_max
    USE mp_bands,  ONLY : intra_bgrp_comm
    USE io_global, ONLY : stdout

    IMPLICIT NONE

    INTEGER  :: nblk_store, ngm_max
    REAL(DP) :: mb

    nblk_store = 1
    IF (pair_blocks > 1) nblk_store = 2

    IF (.NOT. ALLOCATED(fac_q))    ALLOCATE(fac_q(ngm))
    IF (.NOT. ALLOCATED(rhog_blk)) ALLOCATE(rhog_blk(ngm, nblk_max))
    fac_q    = 0.0_DP
    rhog_blk = ZERO
    IF (nblk_store == 2) THEN
      IF (.NOT. ALLOCATED(rhog_blk2)) ALLOCATE(rhog_blk2(ngm, nblk_max))
      rhog_blk2 = ZERO
    END IF

    ngm_max = ngm
    CALL mp_max(ngm_max, intra_bgrp_comm)
    mb = DBLE(ngm_max) * DBLE(nblk_max) * DBLE(nblk_store) * 16.0_DP / 1024.0_DP**2
    WRITE(stdout, '(5X, "INFO: G-space pair densities: ", I2, " block(s) x ", I8, &
                   &" pairs x ", I10, " G-vectors = ", F10.1, " MB per rank (max)")') &
        nblk_store, nblk_max, ngm_max, mb

  END SUBROUTINE allocate_pw_vars


  SUBROUTINE deallocate_pw_vars()
    IMPLICIT NONE
    IF (ALLOCATED(fac_q))      DEALLOCATE(fac_q)
    IF (ALLOCATED(rhog_blk))   DEALLOCATE(rhog_blk)
    IF (ALLOCATED(rhog_blk2))  DEALLOCATE(rhog_blk2)
    IF (ALLOCATED(rho_bec))    DEALLOCATE(rho_bec)
    IF (ALLOCATED(pair_i))     DEALLOCATE(pair_i)
    IF (ALLOCATED(pair_a))     DEALLOCATE(pair_a)
    IF (ALLOCATED(pair_index)) DEALLOCATE(pair_index)
  END SUBROUTINE deallocate_pw_vars


  SUBROUTINE allocate_bec_var(num_bands)
    !! Allocates becpsi, becphi, rho_bec, and initialises the real-space
    !! augmentation tables (US/PAW).

    USE becmod,      ONLY : allocate_bec_type
    USE uspp,        ONLY : nkb
    USE io_global,   ONLY : stdout
    USE wvfct,       ONLY : nbnd
    USE fft_base,    ONLY : dfftp
    USE realus,      ONLY : tabp, qpointlist

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: num_bands

    ALLOCATE(rho_bec(num_bands, num_bands, nkb, nkb))
    rho_bec = ZERO

    WRITE(stdout, '(5X, A, I4)') 'Using PAW or USPP: Allocating becpsi for nkb =', nkb
    CALL allocate_bec_type(nkb, nbnd, becpsi)
    CALL allocate_bec_type(nkb, nbnd, becphi)

    CALL qpointlist(dfftp, tabp)

  END SUBROUTINE allocate_bec_var


  ! ===========================================================================
  !  Per-q set-up: k+q map and Coulomb kernel
  ! ===========================================================================

  SUBROUTINE prepare_q(iq)
    !! Sets up, for the q-point iq, the k+q -> k' map and the Coulomb kernel
    !! v(q+G) (with the Gygi-Baldereschi treatment of q+G=0 if l_vcut).

    USE coulomb,     ONLY : setup_coulomb, g2_convolution
    USE gvect,       ONLY : ngm, g
    USE klist,       ONLY : xk
    USE control_kcw, ONLY : x_q
    USE io_global,   ONLY : stdout

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: iq

    REAL(DP) :: xq(3), xk0(3), xkq(3)

    CALL setup_coulomb()

    xq(:) = xk(:, iq)
    WRITE(stdout, '(/, 8X, 78("="))')
    WRITE(stdout, '(   8X, "iq = ", I5)') iq
    WRITE(stdout, '(   8X, "The Wannier density at  q = ", 3F12.7, "  [Cart ]")') xq(:)
    WRITE(stdout, '(   8X, 78("="), /)')

    ! Build the map k+q -> k' (result stored in map_ikq, shift_1bz)
    CALL compute_map_ikq_single(iq)

    ! Coulomb kernel at this q, same call as in bare_pot (KCW)
    xk0(:) = 0.D0
    xkq(:) = -x_q(:, iq)
    CALL g2_convolution(ngm, g, xk0, xkq, fac_q)

    lgamma_q = (x_q(1, iq) == 0.D0 .AND. x_q(2, iq) == 0.D0 .AND. x_q(3, iq) == 0.D0)

  END SUBROUTINE prepare_q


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
    COMPLEX(DP), ALLOCATABLE :: evc_wann(:,:)
    COMPLEX(DP), ALLOCATABLE :: Ctot(:,:), evc0_aux(:,:,:), bec_aux(:,:,:)

    INTEGER, EXTERNAL :: global_kpoint_index

    num_wann = num_bands
    have_bec = (okvan .OR. okpaw) .AND. nkb > 0
    dim_ks   = nbnd_eff
    IF (.NOT. has_disentangle) dim_ks = num_wann

    lrwfc = num_wann * npwx * npol
    lrbec = nkb * num_wann

    ALLOCATE(evc_wann(npwx*npol, num_bands))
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

    DEALLOCATE(Ctot, evc0_aux, evc_wann)
    IF (ALLOCATED(bec_aux)) DEALLOCATE(bec_aux)

    WRITE(stdout, '(/, 5X, "INFO: Wannier-gauge wfc and <beta|w> buffers BUILT")')

  END SUBROUTINE build_wann_basis


  ! ===========================================================================
  !  Pair densities in G space (Wannier gauge, from pre-rotated wfc/overlaps)
  ! ===========================================================================

  SUBROUTINE rho_of_q(iq, num_bands, p1, p2, rhog, with_bec)
    !! Builds, for the pairs p1..p2 of the pair list and the q-point iq, the
    !! Fourier components rho_p^q(G) on the dense G sphere of
    !!   rho_ia^q(r) = sum_k conj(w_i,k(r)) w_a,k+q(r) exp(-iG0.r) / omega / N_k
    !! (k+q = k' + G0 with k' in the 1BZ) plus, for US/PAW, the augmentation
    !! charge. The smooth-grid product is Fourier transformed and summed over
    !! k in G space; the augmentation is added once per pair on the dense
    !! real-space grid with the k-summed projector overlaps
    !!   rho_bec(i,a,jkb,ikb) = sum_k conj(<beta_jkb|w_i,k>) <beta_ikb|w_a,k+q>,
    !! which are (re)built here when with_bec is .TRUE. (first block of a q).
    !! rho^q is the cell-periodic part of the pair density, so the augmentation
    !! function of each atom carries exp(-iq.(r-T)) (see addus_r_bec).
    !! Same operations as the former real-space construction, the k sum and
    !! the Fourier transform being linear, but nothing is kept on the grid.

    USE fft_base,         ONLY : dffts, dfftp
    USE fft_wave,         ONLY : invfft_wave
    USE fft_interfaces,   ONLY : fwfft, invfft
    USE gvect,            ONLY : ngm
    USE klist,            ONLY : nkstot, igk_k, ngk, nks
    USE mp,               ONLY : mp_sum
    USE mp_pools,         ONLY : inter_pool_comm
    USE control_kcw,      ONLY : evc0, nkstot_eff, iuwfc_wann, iuwfc_wann_allk,  &
                                  spin_component, num_wann, kcw_iverbosity,       &
                                  map_ikq, shift_1bz, x_q
    USE buffers,          ONLY : get_buffer
    USE wvfct,            ONLY : npwx
    USE noncollin_module, ONLY : npol
    USE cell_base,        ONLY : omega
    USE paw_variables,    ONLY : okpaw
    USE uspp,             ONLY : okvan, nkb
    USE lsda_mod,         ONLY : lsda, current_spin, isk
    USE io_global,        ONLY : stdout

    IMPLICIT NONE

    INTEGER,     INTENT(IN)  :: iq, num_bands, p1, p2
    COMPLEX(DP), INTENT(OUT) :: rhog(ngm, *)
    LOGICAL,     INTENT(IN)  :: with_bec

    INTEGER  :: ik, ikq, npw_k, npw_kq, global_ik, ik_eff
    INTEGER  :: i, a, p, ip, np, lrwfc, lrbec, ikb, jkb, ngs
    LOGICAL  :: have_bec
    REAL(DP) :: g_vect(3)

    COMPLEX(DP), ALLOCATABLE :: evc0_kq(:,:), phase(:), aux_s(:), aux_d(:)
    COMPLEX(DP), ALLOCATABLE :: evc_k_r(:,:,:), evc_kq_r(:,:,:)
    COMPLEX(DP), ALLOCATABLE :: becphi_w(:,:), becpsi_w(:,:), rb(:,:)

    INTEGER, EXTERNAL :: global_kpoint_index

    CALL start_clock('rho_of_q')

    num_wann = num_bands
    have_bec = (okvan .OR. okpaw) .AND. nkb > 0
    lrwfc    = num_wann * npwx * npol
    lrbec    = nkb * num_wann
    np       = p2 - p1 + 1
    ngs      = dffts%ngm   ! G vectors of the smooth sphere = the first ngs of the dense list

    IF (kcw_iverbosity > 1) &
        WRITE(stdout, '(5X, "INFO: Computing pair densities in G space, pairs ", I8, " -", I8)') p1, p2

    ALLOCATE(evc0_kq(npwx*npol, num_wann), phase(dffts%nnr), aux_s(dffts%nnr))
    ALLOCATE(evc_k_r(dffts%nnr, npol, num_wann), evc_kq_r(dffts%nnr, npol, num_wann))
    IF (have_bec) ALLOCATE(becphi_w(nkb, num_wann), becpsi_w(nkb, num_wann))

    rhog(:, 1:np) = ZERO
    IF (with_bec .AND. have_bec) rho_bec = ZERO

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
        IF (with_bec) THEN
          DO ikb = 1, nkb
            DO jkb = 1, nkb
              DO a = 1, num_wann
                DO i = 1, num_wann
                  rho_bec(i, a, jkb, ikb) = rho_bec(i, a, jkb, ikb) &
                      + CONJG(becphi_w(jkb, i)) * becpsi_w(ikb, a)
                END DO
              END DO
            END DO
          END DO
        END IF
      END IF

      ! w_i,k(r) and w_a,k+q(r) on the smooth grid
      DO i = 1, num_wann
        CALL invfft_wave(npwx, npw_k,  igk_k(:, ik),         evc0(:, i),    evc_k_r(:, :, i))
        CALL invfft_wave(npwx, npw_kq, igk_k_all_w(:, ikq),  evc0_kq(:, i), evc_kq_r(:, :, i))
      END DO

      ! Pair densities: product on the smooth grid, to G space, k sum
      DO p = p1, p2
        i = pair_i(p)
        a = pair_a(p)
        aux_s(:) = ZERO
        DO ip = 1, npol
          aux_s(:) = aux_s(:) + CONJG(evc_k_r(:, ip, i)) * evc_kq_r(:, ip, a) * phase(:) / omega
        END DO
        CALL fwfft('Rho', aux_s, dffts)
        rhog(1:ngs, p - p1 + 1) = rhog(1:ngs, p - p1 + 1) + aux_s(dffts%nl(1:ngs)) / nkstot_eff
      END DO
    END DO  ! ik

    DEALLOCATE(evc0_kq, phase, aux_s, evc_k_r, evc_kq_r)
    IF (ALLOCATED(becphi_w)) DEALLOCATE(becphi_w, becpsi_w)

    ! Sum over pools
    CALL mp_sum(rhog(:, 1:np), inter_pool_comm)
    IF (with_bec .AND. have_bec) CALL mp_sum(rho_bec, inter_pool_comm)

    ! US/PAW: augmentation charge on the dense real-space grid, then back to G
    IF (have_bec) THEN
      ALLOCATE(aux_d(dfftp%nnr), rb(nkb, nkb))
      DO p = p1, p2
        i = pair_i(p)
        a = pair_a(p)
        aux_d(:) = ZERO
        aux_d(dfftp%nl(1:ngs)) = rhog(1:ngs, p - p1 + 1)
        CALL invfft('Rho', aux_d, dfftp)
        rb(:, :) = rho_bec(i, a, :, :) / nkstot_eff
        CALL addus_r_bec(aux_d, rb, x_q(:, iq))
        CALL fwfft('Rho', aux_d, dfftp)
        rhog(:, p - p1 + 1) = aux_d(dfftp%nl(:))
      END DO
      DEALLOCATE(aux_d, rb)
    END IF

    CALL stop_clock('rho_of_q')

  END SUBROUTINE rho_of_q


  ! ===========================================================================
  !  US-PP augmentation charge in real space (k-summed projector overlaps)
  ! ===========================================================================

  SUBROUTINE addus_r_bec(rho, rb, xq)
    !! Adds the US augmentation charge of the pair density at the q-point xq,
    !!   sum_I sum_ij exp(-iq.(r-T)) Q_ij(r-R_I-T) rb(ikb,jkb)
    !! with  rb(ikb,jkb) = sum_k conj(<beta_ikb|w_i,k>) <beta_jkb|w_a,k+q> / N_k,
    !! to rho(r) on the dense grid (T = lattice vector of the periodic image of
    !! atom I that the grid point belongs to). Adapted from addusdens_r in
    !! realus.f90; Q_ij is symmetric in i <-> j.
    !! The phase comes from the Bloch sums of the projectors: the overlap with
    !! the projector of the image atom at R_I+T is exp(ik.T) <beta|psi_k>, so
    !! the augmentation of conj(psi_k) psi_k+q is sum_T exp(iq.T) Q(r-R_I-T),
    !! and rho^q is its cell-periodic part, i.e. times exp(-iq.r). In G space
    !! this is exp(-i(q+G).R_I) Q_ij(q+G) / omega. No phase at q = 0.

    USE ions_base,  ONLY : nat, ityp, tau
    USE cell_base,  ONLY : alat
    USE constants,  ONLY : tpi
    USE uspp,       ONLY : ijtoh, ofsbeta
    USE uspp_param, ONLY : upf, nh
    USE realus,     ONLY : tabp

    IMPLICIT NONE

    COMPLEX(DP), INTENT(INOUT) :: rho(:)
    COMPLEX(DP), INTENT(IN)    :: rb(:,:)
    REAL(DP),    INTENT(IN)    :: xq(3)
    !! q in cartesian coordinates, units of 2pi/alat

    INTEGER     :: ia, nt, ir, irb, ih, jh, mbia, ikb, jkb, ijh
    REAL(DP)    :: arg
    LOGICAL     :: lphase
    COMPLEX(DP) :: c
    COMPLEX(DP), ALLOCATABLE :: eiqr(:)

    CALL start_clock('addusdens')

    lphase = ANY(xq(:) /= 0.0_DP)

    DO ia = 1, nat
      mbia = tabp(ia)%maxbox
      IF (mbia == 0) CYCLE
      nt = ityp(ia)
      IF (.NOT. upf(nt)%tvanp) CYCLE

      ! exp(-iq.(r-T)), with r-T = xyz + tau: xyz is the position of the box
      ! point relative to the (image of the) atom, in Bohr; tau in alat
      IF (lphase) THEN
        ALLOCATE(eiqr(mbia))
        DO ir = 1, mbia
          arg = tpi * (  xq(1) * (tabp(ia)%xyz(1, ir) / alat + tau(1, ia))  &
                       + xq(2) * (tabp(ia)%xyz(2, ir) / alat + tau(2, ia))  &
                       + xq(3) * (tabp(ia)%xyz(3, ir) / alat + tau(3, ia)) )
          eiqr(ir) = CMPLX(COS(arg), -SIN(arg), KIND=DP)
        END DO
      END IF

      DO ih = 1, nh(nt)
        ikb = ofsbeta(ia) + ih
        DO jh = ih, nh(nt)
          jkb = ofsbeta(ia) + jh
          IF (jh == ih) THEN
            c = rb(ikb, jkb)
          ELSE
            c = rb(ikb, jkb) + rb(jkb, ikb)
          END IF
          ijh = ijtoh(ih, jh, nt)
          IF (lphase) THEN
            DO ir = 1, mbia
              irb = tabp(ia)%box(ir)
              rho(irb) = rho(irb) + tabp(ia)%qr(ir, ijh) * eiqr(ir) * c
            END DO
          ELSE
            DO ir = 1, mbia
              irb = tabp(ia)%box(ir)
              rho(irb) = rho(irb) + tabp(ia)%qr(ir, ijh) * c
            END DO
          END IF
        END DO
      END DO

      IF (lphase) DEALLOCATE(eiqr)
    END DO

    CALL stop_clock('addusdens')

  END SUBROUTINE addus_r_bec


  ! ===========================================================================
  !  Plane-wave integral: M(p',p) = sum_G conj( v(q+G) rho_p'(G) ) rho_p(G)
  ! ===========================================================================

  SUBROUTINE pw_block(rhog_row, nrow, rhog_col, ncol, M)
    !! Contracts two blocks of G-space pair densities with the Coulomb kernel,
    !!   M(p',p) = sum_G conj( v(q+G) rho_p'(G) ) rho_p(G),   p' in rows, p in cols,
    !! as a single matrix product (ZGEMM) over the G vectors of this rank.
    !! v(q+G) rho_p'(G) is the Hartree potential of the pair density as built by
    !! bare_pot (KCW) with lrpa=.TRUE., including the Martyna-Tuckerman
    !! correction if assume_isolated='mt'. The sum over ranks (G distribution)
    !! is NOT done here: the caller sums the accumulated result once.

    USE gvect,             ONLY : ngm
    USE cell_base,         ONLY : omega
    USE martyna_tuckerman, ONLY : wg_corr_h, do_comp_mt

    IMPLICIT NONE

    INTEGER,     INTENT(IN)  :: nrow, ncol
    COMPLEX(DP), INTENT(IN)  :: rhog_row(ngm, nrow), rhog_col(ngm, ncol)
    COMPLEX(DP), INTENT(OUT) :: M(nrow, ncol)

    INTEGER, PARAMETER :: nchunk_max = 16
    INTEGER  :: nchunk, c1, c2, nc, c
    REAL(DP) :: eh_corr
    COMPLEX(DP), ALLOCATABLE :: pot(:,:), vaux(:)

    CALL start_clock('pw_block')

    nchunk = MIN(nrow, nchunk_max)
    ALLOCATE(pot(ngm, nchunk))
    IF (do_comp_mt .AND. lgamma_q) ALLOCATE(vaux(ngm))

    DO c1 = 1, nrow, nchunk
      c2 = MIN(c1 + nchunk - 1, nrow)
      nc = c2 - c1 + 1
      DO c = 1, nc
        pot(:, c) = rhog_row(:, c1 + c - 1) * fac_q(:)
        IF (do_comp_mt .AND. lgamma_q) THEN
          CALL wg_corr_h(omega, ngm, rhog_row(:, c1 + c - 1), vaux, eh_corr)
          pot(:, c) = pot(:, c) + vaux(:)
        END IF
      END DO
      CALL ZGEMM('C', 'N', nc, ncol, ngm, ONE, pot, ngm, rhog_col, ngm, ZERO, M(c1, 1), nrow)
    END DO

    DEALLOCATE(pot)
    IF (ALLOCATED(vaux)) DEALLOCATE(vaux)

    CALL stop_clock('pw_block')

  END SUBROUTINE pw_block


  ! ===========================================================================
  !  PAW one-center integral for all pairs:  V1(p,p') += pref * [R K R2^T](p,p')
  ! ===========================================================================

  SUBROUTINE one_center_all(prefactor, V1)
    !! PAW one-center correction V^1 - \tilde{V}^1 (Eq. 32 and 42, Ref. 1)
    !! for all pairs of the list at once, contribution of the current q:
    !!   V1(p,p') += prefactor * sum_atoms sum_{lm,cd} R(p,lm) K_lmcd R2(p',cd)
    !! with p = (i,a), p' = (j,b) and
    !!   R (p ,lm) = rho_bec(i,a,l,m) / N_k
    !!             = 1/N_k sum_k conj(<beta_l|w_i,k>) <beta_m|w_a,k+q>
    !!   R2(p',cd) = conj( rho_bec(b,j,d,c) ) / N_k
    !!             = 1/N_k sum_k conj(<beta_c|w_j,k+q>) <beta_d|w_b,k>,
    !! evaluated per PAW atom as two matrix products (R K) R2^T.
    !! V(i,j,a,b) = V1( p=(i,a), p'=(j,b) ), prefactor = w_q / 2.
    !!
    !! The on-site density matrix of the pair (i,a) on the image atom in cell T
    !! is 1/N_k sum_q exp(iq.T) R^q(p,lm); the sum over the N_k image atoms of
    !! the product of two of them leaves 1/N_k sum_q R^q(ia) R^{-q}(jb), and
    !! R^{-q}(jb) is the R2 above: the second pair enters at -q, like the
    !! conjugated density of the pair (b,j) in the plane-wave term. With one
    !! k-point R2(p',cd) = rho_bec(j,b,c,d) and N_k = 1.

    USE ions_base,   ONLY : nat, ityp
    USE uspp_param,  ONLY : nh, upf
    USE uspp,        ONLY : ofsbeta
    USE paw_exx,     ONLY : ke
    USE control_kcw, ONLY : nkstot_eff

    IMPLICIT NONE

    REAL(DP),    INTENT(IN)    :: prefactor
    COMPLEX(DP), INTENT(INOUT) :: V1(npair, npair)

    INTEGER :: ia, nt, nhh, ofs, lh, mh, lm, p
    COMPLEX(DP), ALLOCATABLE :: R(:,:), R2(:,:), Kc(:,:), T(:,:)

    CALL start_clock('one_center')

    DO ia = 1, nat
      nt = ityp(ia)
      IF (.NOT. upf(nt)%tpawp) CYCLE

      nhh = nh(nt) * nh(nt)
      ofs = ofsbeta(ia)
      ALLOCATE(R(npair, nhh), R2(npair, nhh), Kc(nhh, nhh), T(npair, nhh))

      ! R(p, lm) with lm = lh + (mh-1)*nh, same ordering as RESHAPE of K;
      ! R2(p, lm) from the pair with the two bands (and projectors) exchanged
      DO mh = 1, nh(nt)
        DO lh = 1, nh(nt)
          lm = lh + (mh - 1) * nh(nt)
          DO p = 1, npair
            R(p, lm)  = rho_bec(pair_i(p), pair_a(p), ofs + lh, ofs + mh) / nkstot_eff
            R2(p, lm) = CONJG(rho_bec(pair_a(p), pair_i(p), ofs + mh, ofs + lh)) / nkstot_eff
          END DO
        END DO
      END DO

      ! K_lmcd as a (nh^2, nh^2) matrix: Kc(lm, cd) = ke%k(lh, mh, ch, dh)
      Kc = CMPLX(RESHAPE(ke(nt)%k, (/ nhh, nhh /)), 0.0_DP, KIND=DP)

      ! T = R K ;  V1 += prefactor * T R2^T
      CALL ZGEMM('N', 'N', npair, nhh, nhh, ONE, R, npair, Kc, nhh, ZERO, T, npair)
      CALL ZGEMM('N', 'T', npair, npair, nhh, CMPLX(prefactor, 0.0_DP, KIND=DP), &
                 T, npair, R2, npair, ONE, V1, npair)

      DEALLOCATE(R, R2, Kc, T)
    END DO

    CALL stop_clock('one_center')

  END SUBROUTINE one_center_all


  ! ===========================================================================
  !  Projector overlap computation (used by one_body_int)
  ! ===========================================================================

  SUBROUTINE compute_becpsi(npw, igk, xq, psi, bec_psi)
    !! Computes <beta_I | psi_j> for all projectors and bands at a single k-point.

    USE becmod,    ONLY : bec_type, calbec
    USE uspp,      ONLY : vkb
    USE uspp_init, ONLY : init_us_2
    USE wvfct,     ONLY : nbnd

    IMPLICIT NONE

    INTEGER,        INTENT(IN)    :: npw, igk(:)
    REAL(DP),       INTENT(IN)    :: xq(:)
    COMPLEX(DP),    INTENT(IN)    :: psi(:,:)
    TYPE(bec_type), INTENT(INOUT) :: bec_psi

    CALL init_us_2(npw, igk, xq, vkb)
    CALL calbec(npw, vkb, psi, bec_psi, nbnd)

  END SUBROUTINE compute_becpsi


  ! ===========================================================================
  !  Output: Coulomb matrix element files
  ! ===========================================================================

  SUBROUTINE write_coulomb(Vintegral, total_integral, num_bands)
    !! Writes the PW-only and total (PW + PAW) Coulomb matrix elements to files.

    USE control_kcw,      ONLY : num_wann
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


  SUBROUTINE write_coulomb_2ind(Vintegral, total_integral, num_bands)
    !! Writes the PW-only and total (PW + PAW) V_ijij matrix elements.
    !! Same format as write_coulomb with two indices.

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
          WRITE(iun_coulomb, '(2I5, 3X, 2ES24.16)') &
              i_bnd, j_bnd, &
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
    WRITE(iun_coulomb, '(A5, A5, 3X, A24, A24)') &
        '#   i', 'j', 'Re(h_ij)', 'Im(h_ij)'

    DO j_bnd = 1, num_bands
      DO i_bnd = 1, num_bands
        DO is = 1, nspin_mag
          WRITE(iun_coulomb, '(2I5, 3X, 2ES24.16)') &
              i_bnd, j_bnd, &
              REAL(total_integral(is, i_bnd, j_bnd)), &
              AIMAG(total_integral(is, i_bnd, j_bnd))
        END DO
      END DO
    END DO
    CLOSE(iun_coulomb)

  END SUBROUTINE write_coulomb_2ind

END MODULE two_body_int
