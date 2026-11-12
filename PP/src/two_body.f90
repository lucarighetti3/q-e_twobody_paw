!
! Copyright (C) 2001-2013 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!

PROGRAM two_body
  !! Computes two-body Coulomb matrix elements U_ijab in the Wannier function basis.
  !! The integral is split into a plane-wave part and an optional PAW one-center correction.
  !!
  !! Both parts are evaluated over a list of pairs p = (i,a) (all pairs, or the
  !! diagonal (i,i) when two_index = .TRUE.): the pair densities rho_p^q(G) are
  !! built once per q directly in G space (two_body_int::rho_of_q) and contracted
  !! with matrix products (pw_block, one_center_all). The pair list can be split
  !! into pair_blocks blocks to bound the memory (see two_body_int).

  USE kinds,              ONLY : DP
  USE io_global,          ONLY : stdout, ionode
  USE becmod,             ONLY : deallocate_bec_type
  USE control_kcw,        ONLY : nkstot_eff, nrho, nqstot, iuwfc_wann, iuwfc_wann_allk
  USE units_lr,           ONLY : iuwfc
  USE uspp,               ONLY : okvan
  USE wvfct,              ONLY : nbnd
  USE paw_variables,      ONLY : okpaw
  USE buffers,            ONLY : close_buffer
  USE environment,        ONLY : environment_start, environment_end
  USE mp_global,          ONLY : mp_startup
  USE mp_images,          ONLY : my_image_id, nimage, inter_image_comm
  USE mp_bands,           ONLY : intra_bgrp_comm
  USE mp,                 ONLY : mp_sum
  USE cell_base,          ONLY : omega
  USE noncollin_module,   ONLY : nspin_mag
  USE paw_exx,            ONLY : PAW_init_fock_kernel
  USE two_body_int,       ONLY : build_wann_basis, write_coulomb, write_coulomb_2ind,   &
                                  allocate_bec_var, allocate_pw_vars, deallocate_pw_vars, &
                                  becpsi, becphi, iband_start, nbnd_eff, iubec_wann_allk, &
                                  setup_pairs, block_range, prepare_q, rho_of_q,         &
                                  pw_block, one_center_all, npair, pair_index,           &
                                  pair_blocks, rhog_blk, rhog_blk2
  USE one_body_int,       ONLY : compute_one_body_matrix, write_one_body

  IMPLICIT NONE

  INTEGER :: i_bnd, j_bnd, a_bnd, b_bnd, is
  INTEGER :: iq, nqs, num_bands
  INTEGER :: ib, jb, p1, p2, q1, q2, n1, n2, pia, pjb, pbj
  LOGICAL :: one_body, two_index
  REAL(DP) :: weight_q

  COMPLEX(DP), ALLOCATABLE :: Vpw(:,:)
  !! Plane-wave part over pairs: Vpw(p',p) = sum_q w_q omega sum_G conj(v rho_p') rho_p
  COMPLEX(DP), ALLOCATABLE :: V1(:,:)
  !! PAW one-center part over pairs: V1(p,p') = sum_q w_q/2 [R K R^T](p,p')
  COMPLEX(DP), ALLOCATABLE :: Mblk(:,:)
  COMPLEX(DP), ALLOCATABLE :: total_integral(:,:,:,:,:), Vintegral(:,:,:,:,:)
  COMPLEX(DP), ALLOCATABLE :: total_integral_ij(:,:,:), Vintegral_ij(:,:,:)

#if defined(__MPI)
  CALL mp_startup(start_images=.TRUE.)   ! set up image layer (-ni) for the q-loop
#endif
  CALL environment_start('TWO_BODY_INT')

  ! ---------------------------------------------------------------------------
  ! 2. Read input and set up PW / KCW variables
  ! ---------------------------------------------------------------------------
  CALL setup_two_body(num_bands, one_body, two_index)

  nrho     = 1
  nbnd_eff = nbnd - (iband_start - 1)

  ! ---------------------------------------------------------------------------
  ! 3. Pair list and work arrays
  ! ---------------------------------------------------------------------------
  CALL setup_pairs(num_bands, two_index)

  IF (okpaw .OR. okvan) CALL allocate_bec_var(num_bands)

  IF (okpaw) THEN
    ! Compute the all-electron Fock kernel K_ijlk (Eq. 33, Ref. 1)
    CALL PAW_init_fock_kernel()
  END IF

  ALLOCATE(Vpw(npair, npair), V1(npair, npair))
  Vpw = CMPLX(0.D0, 0.D0, kind=DP)
  V1  = CMPLX(0.D0, 0.D0, kind=DP)

  nqstot = nkstot_eff
  nqs    = nqstot

  ! ---------------------------------------------------------------------------
  ! 4. Build the Wannier-gauge basis ONCE (rotate wfc + <beta|psi> per k).
  !    Rotated wfc go to iuwfc_wann / iuwfc_wann_allk, rotated overlaps to
  !    iubec_wann_allk; the q-loop then never rotates again.
  ! ---------------------------------------------------------------------------
  CALL build_wann_basis(num_bands)

  ! ---------------------------------------------------------------------------
  ! 5. One-body matrix elements in the Wannier basis
  ! ---------------------------------------------------------------------------
  IF (one_body) THEN
    CALL compute_one_body_matrix(num_bands)
    CALL write_one_body(num_bands)
  END IF

  ! G-space pair densities: allocated only now, so that they do not add to the
  ! memory peak of the one-body part (newq builds Q_ij(G) for all projector
  ! pairs on the dense grid, ~4 GB/rank for Fe PAW at 1000 Ry in a 45 Bohr cell)
  CALL allocate_pw_vars()

  ! ---------------------------------------------------------------------------
  ! 6. Main loop over q-points
  !    The q-loop is distributed across images (-ni): each image handles a
  !    subset of q-points and accumulates its partial integrals.
  !    For each q: pair densities rho_p^q(G) block by block; the plane-wave
  !    matrix M(p',p) = sum_G conj(v rho_p') rho_p is Hermitian, so only the
  !    blocks (jb <= ib) are computed and the others filled by conjugation.
  ! ---------------------------------------------------------------------------
  DO iq = 1, nqs
    IF (MOD(iq - 1, nimage) /= my_image_id) CYCLE  ! q point assigned not in contigous blocks

    CALL prepare_q(iq)
    weight_q = 1.D0 / nqstot

    IF (two_index) THEN
      WRITE(stdout, '(5X, A, I4)') 'Computing 2-index integral (V_ijij) for q =', iq
    ELSE
      WRITE(stdout, '(5X, A, I4)') 'Computing 4-index integral for q =', iq
    END IF

    DO ib = 1, pair_blocks
      CALL block_range(ib, p1, p2)
      n1 = p2 - p1 + 1

      ! Densities of block ib (the projector overlaps rho_bec are built with
      ! the first block of every q and reused by the following ones)
      CALL rho_of_q(iq, num_bands, p1, p2, rhog_blk, ib == 1)

      ! Diagonal block
      ALLOCATE(Mblk(n1, n1))
      CALL pw_block(rhog_blk, n1, rhog_blk, n1, Mblk)
      Vpw(p1:p2, p1:p2) = Vpw(p1:p2, p1:p2) + weight_q * omega * Mblk
      DEALLOCATE(Mblk)

      ! Off-diagonal blocks (jb < ib): recompute the densities of block jb
      DO jb = 1, ib - 1
        CALL block_range(jb, q1, q2)
        n2 = q2 - q1 + 1
        CALL rho_of_q(iq, num_bands, q1, q2, rhog_blk2, .FALSE.)
        ALLOCATE(Mblk(n2, n1))
        CALL pw_block(rhog_blk2, n2, rhog_blk, n1, Mblk)
        Vpw(q1:q2, p1:p2) = Vpw(q1:q2, p1:p2) + weight_q * omega * Mblk
        Vpw(p1:p2, q1:q2) = Vpw(p1:p2, q1:q2) + weight_q * omega * CONJG(TRANSPOSE(Mblk))
        DEALLOCATE(Mblk)
      END DO
    END DO  ! ib

    ! PAW one-center correction: V^1_ijab - \tilde{V}^1_ijab, all pairs at once
    IF (okpaw) CALL one_center_all(0.5_DP * weight_q, V1)

  END DO  ! iq

  ! Sum over the G-vector distribution (one reduction for all elements) and
  ! combine the per-image partial sums over the q-points
  CALL mp_sum(Vpw, intra_bgrp_comm)
  CALL mp_sum(Vpw, inter_image_comm)
  CALL mp_sum(V1,  inter_image_comm)

  ! ---------------------------------------------------------------------------
  ! 7. Scatter the pair matrices into the band-index arrays:
  !    V(i,j,a,b) = Vpw( p'=(b,j), p=(i,a) ) + V1( p=(i,a), p'=(j,b) )
  !    The bare Coulomb kernel is spin independent: the same value is stored
  !    for every spin component (nspin_mag lines per element in the output).
  ! ---------------------------------------------------------------------------
  IF (two_index) THEN
    ALLOCATE(total_integral_ij(2, num_bands, num_bands))
    ALLOCATE(Vintegral_ij(2, num_bands, num_bands))
    total_integral_ij = CMPLX(0.D0, 0.D0, kind=DP)
    Vintegral_ij      = CMPLX(0.D0, 0.D0, kind=DP)
    DO j_bnd = 1, num_bands
      DO i_bnd = 1, num_bands
        DO is = 1, nspin_mag
          Vintegral_ij(is, i_bnd, j_bnd)     = Vpw(j_bnd, i_bnd)
          total_integral_ij(is, i_bnd, j_bnd) = Vpw(j_bnd, i_bnd) + V1(i_bnd, j_bnd)
        END DO
      END DO
    END DO
  ELSE
    ALLOCATE(total_integral(2, num_bands, num_bands, num_bands, num_bands))
    ALLOCATE(Vintegral(2, num_bands, num_bands, num_bands, num_bands))
    total_integral = CMPLX(0.D0, 0.D0, kind=DP)
    Vintegral      = CMPLX(0.D0, 0.D0, kind=DP)
    DO b_bnd = 1, num_bands
      DO a_bnd = 1, num_bands
        DO j_bnd = 1, num_bands
          pbj = pair_index(b_bnd, j_bnd)
          pjb = pair_index(j_bnd, b_bnd)
          DO i_bnd = 1, num_bands
            pia = pair_index(i_bnd, a_bnd)
            DO is = 1, nspin_mag
              Vintegral(is, i_bnd, j_bnd, a_bnd, b_bnd)      = Vpw(pbj, pia)
              total_integral(is, i_bnd, j_bnd, a_bnd, b_bnd) = Vpw(pbj, pia) + V1(pia, pjb)
            END DO
          END DO
        END DO
      END DO
    END DO
  END IF

  ! ---------------------------------------------------------------------------
  ! 8. Write output and clean up
  ! ---------------------------------------------------------------------------
  IF (ionode) THEN
    IF (two_index) THEN
      CALL write_coulomb_2ind(Vintegral_ij, total_integral_ij, num_bands)
    ELSE
      CALL write_coulomb(Vintegral, total_integral, num_bands)
    END IF
  END IF

  IF (okpaw .OR. okvan) THEN
    CALL deallocate_bec_type(becpsi)
    CALL deallocate_bec_type(becphi)
  END IF
  CALL deallocate_pw_vars()
  DEALLOCATE(Vpw, V1)

  WRITE(stdout, '(/, 5X, "INFO: Closing buffers")')
  ! iuwfc ('wfc') is pw.x's shared file: only image 0 deletes it, the others
  ! just close their handle, to avoid a delete race across images.
  IF (my_image_id == 0) THEN
    CALL close_buffer(iuwfc, 'delete')
  ELSE
    CALL close_buffer(iuwfc, 'keep')
  END IF
  ! The Wannier buffers use per-image file names, so deletion never races.
  CALL close_buffer(iuwfc_wann_allk, 'delete')
  CALL close_buffer(iuwfc_wann, 'delete')
  IF (okpaw .OR. okvan) CALL close_buffer(iubec_wann_allk, 'delete')

  CALL print_clock(' ')   ! dump ALL accumulated clocks with call counts
  CALL environment_end('TWO_BODY_INT')
  CALL stop_pp

END PROGRAM two_body


! ===========================================================================
!  setup_two_body  --  Read input namelists and initialise PW / KCW state
! ===========================================================================

SUBROUTINE setup_two_body(num_bands, one_body, two_index)
  !! Reads the two_body_int and wannier namelists from standard input,
  !! opens wavefunction buffers, and prepares the q-point list.

  USE kinds,                ONLY : DP
  USE io_global,            ONLY : stdout, ionode, ionode_id
  USE io_files,             ONLY : prefix, tmp_dir
  USE mp_global,            ONLY : intra_image_comm
  USE mp_images,            ONLY : my_image_id, nimage
  USE mp_pools,             ONLY : intra_pool_comm
  USE mp,                   ONLY : mp_bcast
  USE control_lr,           ONLY : lrpa
  USE input_parameters,     ONLY : assume_isolated
  USE units_lr,             ONLY : iuwfc
  USE uspp,                 ONLY : okvan, nkb
  USE paw_variables,        ONLY : okpaw
  USE exx_base,             ONLY : exx_mp_init, exx_grid_init
  USE mp_exx,               ONLY : mp_start_exx
  USE control_kcw
  USE control_flags,        ONLY : io_level
  USE martyna_tuckerman,    ONLY : do_comp_mt
  USE buffers,              ONLY : open_buffer
  USE klist,                ONLY : nelec, nelup, neldw, nkstot, xk
  USE lsda_mod,             ONLY : nspin, isk, lsda
  USE wvfct,                ONLY : nbnd, npwx
  USE noncollin_module,     ONLY : npol
  USE command_line_options, ONLY : nband_, ntg_
  USE two_body_int,         ONLY : iband_start, iubec_wann_allk, pair_blocks

  IMPLICIT NONE

  INTEGER, INTENT(OUT) :: num_bands
  LOGICAL, INTENT(OUT) :: one_body
  LOGICAL, INTENT(OUT) :: two_index

  CHARACTER(LEN=256), EXTERNAL :: trimcheck
  CHARACTER(LEN=256) :: outdir
  CHARACTER(LEN=16)  :: img_ext
  INTEGER  :: ios, iq, ik, lrwfc, nqs
  LOGICAL  :: exst, exst_mem, do_comp_mt_kcw

  ! -------------------------------------------------------------------------
  ! Namelist definitions
  ! -------------------------------------------------------------------------
  !! &two_body variables:
  !!   outdir              directory where input / output / temporary files reside
  !!   prefix              prefix of files produced by pw.x
  !!   num_bands           number of bands (Wannier functions) to consider
  !!   read_unitary_matrix if .TRUE., read U matrix relating KS to localised orbitals
  !!   kcw_iverbosity      verbosity level (0 = minimal, 2 = maximal)
  !!   l_vcut              use Gygi-Baldereschi scheme for q->0 divergence
  !!   assume_isolated     treatment of long-range Coulomb for isolated systems
  !!   spin_component      spin channel (same convention as Wannier90)
  !!   mp1, mp2, mp3       Monkhorst-Pack grid (must match PW and W90)
  !!   lrpa                must be .TRUE.: bare Coulomb kernel (the Hxc kernel of
  !!                       KCW is not available in two_body.x)
  !!   get_coulomb         if .TRUE., compute HXC kernel matrix elements
  !!   irr_bz              exploit symmetries for screening / Koopmans Hamiltonian
  !!   use_wct             with irr_bz, check symmetry upon translation with R /= 0
  !!   io_sp               read/write Wannier densities in single precision
  !!   io_real_space       read/write Wannier densities in real space
  !!   one_body            if .TRUE., also compute one-body matrix elements
  !!   two_index           if .TRUE., compute only the reduced two-index
  !!                       integral V_ijij (Hartree) instead of the full
  !!                       four-index V_ijab
  !!   pair_blocks         split the pair list into this many blocks to reduce
  !!                       the memory for the G-space pair densities (at most
  !!                       two blocks are kept; the densities are recomputed
  !!                       pair_blocks*(pair_blocks+1)/2 times instead of once)
  NAMELIST / two_body / outdir, prefix, num_bands, read_unitary_matrix,      &
                            kcw_iverbosity, l_vcut, assume_isolated, spin_component, &
                            mp1, mp2, mp3, lrpa, io_sp, io_real_space, irr_bz,      &
                            use_wct, get_coulomb, one_body, two_index, pair_blocks

  !! &wannier variables:
  !!   seedname            Wannier90 seedname
  !!   num_wann_occ        number of occupied Wannier functions
  !!   num_wann_emp        number of empty Wannier functions
  !!   have_empty          .TRUE. to include empty states
  !!   has_disentangle     .TRUE. if disentanglement was used
  !!   l_unique_manifold   .TRUE. if a single wannierisation (occ+emp); use with caution
  !!   check_ks            .TRUE. to verify KS eigenvalues in Wannier representation
  NAMELIST / wannier / num_wann_occ, num_wann_emp, iband_start, have_empty, has_disentangle, &
                       seedname, check_ks, l_unique_manifold

  ! -------------------------------------------------------------------------
  ! Set defaults
  ! -------------------------------------------------------------------------
  CALL get_environment_variable('ESPRESSO_TMPDIR', outdir)
  IF (TRIM(outdir) == ' ') outdir = './'

  prefix              = 'pwscf'
  lrpa                = .TRUE.
  homo_only           = .FALSE.
  read_unitary_matrix = .FALSE.
  kcw_iverbosity      = 1
  spin_component      = 1
  mp1                 = -1
  mp2                 = -1
  mp3                 = -1
  get_coulomb         = .FALSE.
  l_vcut              = .FALSE.
  assume_isolated     = 'none'
  io_sp               = .FALSE.
  io_real_space       = .FALSE.
  irr_bz              = .FALSE.
  use_wct             = .FALSE.
  have_empty          = .FALSE.
  has_disentangle     = .FALSE.
  seedname            = 'wann'
  num_wann_occ        = 0
  num_wann_emp        = 0
  check_ks            = .FALSE.
  l_unique_manifold   = .TRUE.
  one_body            = .TRUE.
  two_index           = .FALSE.
  iband_start         = 1
  pair_blocks         = 1
  ! -------------------------------------------------------------------------
  ! Read namelists (ionode only, then broadcast)
  ! -------------------------------------------------------------------------
  IF (ionode) THEN
    CALL input_from_file()
    READ(5, two_body, iostat=ios)
    tmp_dir = trimcheck(outdir)
  END IF

  CALL mp_bcast(ios, ionode_id, intra_image_comm)
  IF (ios /= 0) CALL errore('setup_two_body', 'reading two_body namelist', ABS(ios))

  IF (ionode) READ(5, WANNIER, IOSTAT=ios)
  CALL mp_bcast(ios, ionode_id, intra_image_comm)
  IF (ios /= 0) CALL errore('setup_two_body', 'reading WANNIER namelist', ABS(ios))

  ! -------------------------------------------------------------------------
  ! Broadcast all namelist variables
  ! -------------------------------------------------------------------------
  CALL mp_bcast(tmp_dir,             ionode_id, intra_image_comm)
  CALL mp_bcast(prefix,              ionode_id, intra_image_comm)
  CALL mp_bcast(outdir,              ionode_id, intra_image_comm)
  CALL mp_bcast(num_bands,           ionode_id, intra_image_comm)
  CALL mp_bcast(read_unitary_matrix, ionode_id, intra_image_comm)
  CALL mp_bcast(kcw_iverbosity,      ionode_id, intra_image_comm)
  CALL mp_bcast(l_vcut,              ionode_id, intra_image_comm)
  CALL mp_bcast(assume_isolated,     ionode_id, intra_image_comm)
  CALL mp_bcast(spin_component,      ionode_id, intra_image_comm)
  CALL mp_bcast(mp1,                 ionode_id, intra_image_comm)
  CALL mp_bcast(mp2,                 ionode_id, intra_image_comm)
  CALL mp_bcast(mp3,                 ionode_id, intra_image_comm)
  CALL mp_bcast(lrpa,                ionode_id, intra_image_comm)
  CALL mp_bcast(io_sp,               ionode_id, intra_image_comm)
  CALL mp_bcast(io_real_space,       ionode_id, intra_image_comm)
  CALL mp_bcast(irr_bz,              ionode_id, intra_image_comm)
  CALL mp_bcast(use_wct,             ionode_id, intra_image_comm)
  CALL mp_bcast(get_coulomb,         ionode_id, intra_image_comm)
  CALL mp_bcast(seedname,            ionode_id, intra_image_comm)
  CALL mp_bcast(num_wann_occ,        ionode_id, intra_image_comm)
  CALL mp_bcast(num_wann_emp,        ionode_id, intra_image_comm)
  CALL mp_bcast(have_empty,          ionode_id, intra_image_comm)
  CALL mp_bcast(has_disentangle,     ionode_id, intra_image_comm)
  CALL mp_bcast(l_unique_manifold,   ionode_id, intra_image_comm)
  CALL mp_bcast(check_ks,            ionode_id, intra_image_comm)
  CALL mp_bcast(one_body,            ionode_id, intra_image_comm)
  CALL mp_bcast(two_index,           ionode_id, intra_image_comm)
  CALL mp_bcast(iband_start,         ionode_id, intra_image_comm)
  CALL mp_bcast(pair_blocks,         ionode_id, intra_image_comm)

  ! The Hxc kernel (lrpa=.FALSE.) needs the xc kernel dmuxc, which is set up
  ! only by kcw.x: two_body.x computes the bare Coulomb integrals.
  IF (.NOT. lrpa) CALL errore('setup_two_body', &
      'lrpa=.FALSE. (Hxc kernel) is not available in two_body.x: use lrpa=.TRUE.', 1)

  ! -------------------------------------------------------------------------
  ! Read PW data and open wavefunction buffers
  ! -------------------------------------------------------------------------
  CALL read_file()

  iuwfc    = 20
  lrwfc    = nbnd * npwx * npol
  io_level = 1
  CALL open_buffer(iuwfc, 'wfc', lrwfc, io_level, exst_mem, exst, tmp_dir)
  IF (.NOT. exst .AND. .NOT. exst_mem) &
      CALL errore('kcw_setup', 'file ' // TRIM(prefix) // '.wfc not found', 1)
  IF (kcw_iverbosity > 1) &
      WRITE(stdout, '(/, 5X, "INFO: Buffer for KS wfcs, OPENED")')

  ! -------------------------------------------------------------------------
  ! Handle assume_isolated setting
  ! -------------------------------------------------------------------------
  IF (TRIM(assume_isolated) == 'mt'  .OR. &
      TRIM(assume_isolated) == 'm-t' .OR. &
      TRIM(assume_isolated) == 'martyna-tuckerman') THEN
    do_comp_mt_kcw = .TRUE.
  ELSE IF (TRIM(assume_isolated) == 'none') THEN
    do_comp_mt_kcw = .FALSE.
  ELSE
    CALL errore('kcw_readin', '"assume_isolated" not recognized', 1)
  END IF

  IF (do_comp_mt .NEQV. do_comp_mt_kcw) THEN
    WRITE(stdout, '(/, 5X, "WARNING: assume_isolated from input differs from value read from file")')
    WRITE(stdout, '(   5X, "WARNING: Going to overwrite value from file")')
    do_comp_mt = do_comp_mt_kcw
  END IF

  IF (l_vcut .AND. do_comp_mt) THEN
    CALL infomsg('kcw_readin', 'WARNING: "l_vcut" set to FALSE since do_comp_mt=.TRUE.')
    l_vcut = .FALSE.
  END IF

  ! -------------------------------------------------------------------------
  ! Set up Wannier rotation matrices (or identity for KS states)
  ! -------------------------------------------------------------------------
  IF (read_unitary_matrix) THEN
    CALL read_wannier()
    IF (kcw_iverbosity > 1) &
        WRITE(stdout, '(/, 5X, "INFO: Unitary matrix, READ from file")')
  ELSE
    ! Use KS states directly: unitary rotation is the identity
    num_wann = nbnd
    IF (nbnd /= num_bands) &
        CALL errore('two_body_setup', 'num_bands should be equal to nbnd in nscf', 1)

    num_wann_occ = NINT(nelec) / 2  ! spin-unpolarised default
    IF (nspin == 2) THEN
      num_wann_occ = NINT(nelup)
      IF (spin_component == 2) num_wann_occ = NINT(neldw)
    END IF
  END IF

  ! -------------------------------------------------------------------------
  ! Open Wannier wavefunction buffers
  ! -------------------------------------------------------------------------
  num_wann = nbnd

  ! With image (-ni) parallelisation, each image must use private scratch files
  ! for the buffers it creates: the on-disk buffer name only carries the
  ! intra-image rank (nd_nmbr = me_image+1), so images would otherwise collide
  ! on the same files in the shared tmp_dir. The 'wfc' buffer (iuwfc) reads
  ! pw.x's shared files and is left untouched.
  IF (nimage > 1) THEN
    WRITE(img_ext, '("_i", I0)') my_image_id
  ELSE
    img_ext = ''
  END IF

  iuwfc_wann = 21
  io_level   = 1
  lrwfc      = num_wann * npwx * npol
  CALL open_buffer(iuwfc_wann, 'wfc_wann'//TRIM(img_ext), lrwfc, io_level, exst)
  IF (kcw_iverbosity > 1) &
      WRITE(stdout, '(/, 5X, "INFO: Buffer for WFs, OPENED")')

  ! Buffer containing ALL k-points (not just this pool); memory-intensive
  iuwfc_wann_allk = 210
  io_level        = 1
  lrwfc           = num_wann * npwx * npol
  CALL open_buffer(iuwfc_wann_allk, 'wfc_wann_allk'//TRIM(img_ext), lrwfc, io_level, exst)
  IF (kcw_iverbosity > 1) &
      WRITE(stdout, '(/, 5X, "INFO: Buffer for WFs ALL-k, OPENED")')

  ! Buffer for the all-k rotated projector overlaps <beta|w_i,k> (US/PAW only)
  IF (okvan .OR. okpaw) THEN
    iubec_wann_allk = 211
    io_level        = 1
    lrwfc           = nkb * num_wann
    CALL open_buffer(iubec_wann_allk, 'bec_wann_allk'//TRIM(img_ext), lrwfc, io_level, exst)
    IF (kcw_iverbosity > 1) &
        WRITE(stdout, '(/, 5X, "INFO: Buffer for <beta|w> ALL-k, OPENED")')
  END IF

  ! -------------------------------------------------------------------------
  ! Initialise auxiliary arrays
  ! -------------------------------------------------------------------------
  ALLOCATE(occ_mat(num_wann, num_wann, nkstot))
  occ_mat = 0.0_DP  ! needed by KCW internals, not used here

  ALLOCATE(evc0(npwx * npol, num_wann))

  IF (nspin == 4) THEN
    CALL errore('output_two_body', &
        'non-collinear not implemented for Coulomb matrix elements.', 1)
  ELSE
    nkstot_eff = nkstot / nspin
  END IF

  nqs         = nkstot_eff
  tmp_dir_kcw = TRIM(tmp_dir) // 'kcw' // '/'

  ! -------------------------------------------------------------------------
  ! Build q-point list from the k-point mesh
  ! -------------------------------------------------------------------------
  ALLOCATE(x_q(3, nqs), isq(nqs))

  iq = 1
  IF (ionode) THEN
    DO ik = 1, nkstot
      IF (lsda .AND. isk(ik) /= spin_component) CYCLE
      x_q(:, iq) = xk(:, ik)
      isq(iq)    = isk(ik)
      iq = iq + 1
    END DO
  END IF

  CALL mp_bcast(x_q, ionode_id, intra_image_comm)
  CALL mp_bcast(isq, ionode_id, intra_image_comm)

  ! -------------------------------------------------------------------------
  ! Initialise EXX grid (needed for US/PAW overlap at k+q)
  ! -------------------------------------------------------------------------
  IF (okvan .OR. okpaw) THEN
    CALL mp_start_exx(nband_, ntg_, intra_pool_comm)
    CALL exx_grid_init()
    CALL exx_mp_init()
  END IF

END SUBROUTINE setup_two_body
