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
  USE mp,                 ONLY : mp_sum
  USE fft_base,           ONLY : dfftp
  USE paw_exx,            ONLY : PAW_init_fock_kernel
  USE two_body_int,       ONLY : one_center_int, build_wann_basis, rho_of_q, rhowann, write_coulomb, &
                                  allocate_bec_var, becpsi, becphi, rho_bec, iband_start,     &
                                  allocate_pw_vars, calc_potential_jb,       &
                                  calc_rhog_ia, integrate_pw, nbnd_eff, iubec_wann_allk
  USE two_body_int_2ind,  ONLY : rho_of_q_1ind, write_coulomb_2ind,          &
                                  allocate_rho_2ind, allocate_bec_2ind,       &
                                  deallocate_rho_2ind, calc_potential_j,      &
                                  precompute_rhog_i, integrate_pw_i, one_center_int_2ind
  USE one_body_int,       ONLY : compute_one_body_matrix, write_one_body

  IMPLICIT NONE

  INTEGER :: i_bnd, j_bnd, a_bnd, b_bnd
  INTEGER :: i_ind, j_ind, a_ind, b_ind
  INTEGER :: iq, nqs, num_bands, i
  LOGICAL :: one_body, two_index

  COMPLEX(DP) :: one_center_integral(2), pw_integral(2)
  INTEGER,     ALLOCATABLE :: band_indexes(:)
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

  ! Build a trivial band-index list (TODO: allow specification in the input file)
  ALLOCATE(band_indexes(num_bands))
  DO i = 1, num_bands
    band_indexes(i) = i
  END DO

  ! ---------------------------------------------------------------------------
  ! 3. Allocate Wannier density arrays (non-collinear not yet implemented)
  ! ---------------------------------------------------------------------------
  nrho = 1
  nbnd_eff = nbnd - (iband_start - 1)

  ! The reduced (two-index) path stores only the diagonal densities
  IF (two_index) THEN
    CALL allocate_rho_2ind(num_bands)
  ELSE
    ALLOCATE(rhowann(dfftp%nnr, num_bands, num_bands, nrho))
    rhowann = CMPLX(0.D0, 0.D0, kind=DP)
  END IF

  ! ---------------------------------------------------------------------------
  ! 4. Allocate PAW / US-PP projector overlap arrays
  ! ---------------------------------------------------------------------------
  IF (okpaw .OR. okvan) THEN
    IF (two_index) THEN
      CALL allocate_bec_2ind(num_bands)
    ELSE
      CALL allocate_bec_var(num_bands)
    END IF
  END IF

  CALL allocate_pw_vars()

  IF (okpaw) THEN
    ! Compute the all-electron Fock kernel K_ijlk (Eq. 33, Ref. 1)
    CALL PAW_init_fock_kernel()
  END IF

  IF (two_index) THEN
    ALLOCATE(total_integral_ij(2, num_bands, num_bands))
    ALLOCATE(Vintegral_ij(2, num_bands, num_bands))
    total_integral_ij = CMPLX(0.D0, 0.D0, kind=DP)
    Vintegral_ij      = CMPLX(0.D0, 0.D0, kind=DP)
  ELSE
    ALLOCATE(total_integral(2, num_bands, num_bands, num_bands, num_bands))
    ALLOCATE(Vintegral(2, num_bands, num_bands, num_bands, num_bands))
    total_integral = CMPLX(0.D0, 0.D0, kind=DP)
    Vintegral      = CMPLX(0.D0, 0.D0, kind=DP)
  END IF
  one_center_integral = CMPLX(0.D0, 0.D0, kind=DP)

  nqstot = nkstot_eff
  nqs    = nqstot

  ! ---------------------------------------------------------------------------
  ! 5. Build the Wannier-gauge basis ONCE (rotate wfc + <beta|psi> per k).
  !    Rotated wfc go to iuwfc_wann / iuwfc_wann_allk, rotated overlaps to
  !    iubec_wann_allk; the q-loop then never rotates again.
  ! ---------------------------------------------------------------------------
  CALL build_wann_basis(num_bands)

  ! ---------------------------------------------------------------------------
  ! 6. One-body matrix elements in the Wannier basis
  ! ---------------------------------------------------------------------------
  IF (one_body) THEN
    CALL compute_one_body_matrix(num_bands)
    CALL write_one_body(num_bands)
  END IF

  ! ---------------------------------------------------------------------------
  ! 7. Main loop over q-points
  !    The q-loop is distributed across images (-ni): each image handles a
  !    subset of q-points and accumulates its partial integrals;
  ! ---------------------------------------------------------------------------
  DO iq = 1, nqs
    IF (MOD(iq - 1, nimage) /= my_image_id) CYCLE  ! q point assigned not in contigous blocks
    CALL kcw_allocate_q()

    IF (two_index) THEN
      ! ----------------------------------------------------------------------
      ! Reduced two-index path: compute only V_ijij = (ii|jj).
      ! ----------------------------------------------------------------------
      CALL rho_of_q_1ind(iq, num_bands)

      CALL precompute_rhog_i(num_bands)

      WRITE(stdout, '(5X, A, I4)') 'Computing 2-index integral (V_ijij) for q =', iq

      ! Loop order j,i: potential precomputed per j (from rho_jj),
      DO j_ind = 1, num_bands
        j_bnd = band_indexes(j_ind)

        ! Precompute potential for the diagonal density rho_jj
        CALL start_clock('calc_potential_j')
        CALL calc_potential_j(iq, j_bnd)
        CALL stop_clock('calc_potential_j')
        CALL print_clock('calc_potential_j')
        
        CALL start_clock('i_loop')
        DO i_ind = 1, num_bands
          i_bnd = band_indexes(i_ind)

          ! PAW one-center correction for the diagonal element (i,j,i,j)
          IF (okpaw) THEN
            CALL one_center_int_2ind(iq, i_bnd, j_bnd, &
                                     num_bands, one_center_integral)
          END IF

          ! Plane-wave integral: dot the precomputed rhog_ii with the potential
          CALL integrate_pw_i(i_bnd, num_bands, pw_integral)

          ! Accumulate PW-only and total (PW + one-center) integrals
          Vintegral_ij(:, i_bnd, j_bnd) = &
              Vintegral_ij(:, i_bnd, j_bnd) + pw_integral(:)
          total_integral_ij(:, i_bnd, j_bnd) = &
              total_integral_ij(:, i_bnd, j_bnd) &
              + pw_integral(:) + one_center_integral(:)
        END DO  ! i
        CALL stop_clock('i_loop')
        CALL print_clock('i_loop')
      END DO  ! j

    ELSE
      ! ----------------------------------------------------------------------
      ! Full four-index path: compute V_ijab.
      ! ----------------------------------------------------------------------
      CALL rho_of_q(iq, num_bands)

      WRITE(stdout, '(5X, A, I4)') 'Computing 4-index integral for q =', iq

      ! Loop order b,j,a,i: the potential is precomputed per (j,b) pair,
      DO b_ind = 1, num_bands
        b_bnd = band_indexes(b_ind)
        DO j_ind = 1, num_bands
          j_bnd = band_indexes(j_ind)

          ! Precompute potential for pair (j,b)
          CALL calc_potential_jb(iq, j_bnd, b_bnd)

          DO a_ind = 1, num_bands
            a_bnd = band_indexes(a_ind)
            DO i_ind = 1, num_bands
              i_bnd = band_indexes(i_ind)

              ! PAW one-center correction: V^1_ijab - \tilde{V}^1_ijab
              IF (okpaw) THEN
                CALL one_center_int(iq, i_bnd, j_bnd, a_bnd, b_bnd, &
                                    num_bands, one_center_integral)
              END IF

              ! Plane-wave integral: FFT density for (i,a) then dot with potential
              CALL calc_rhog_ia(i_bnd, a_bnd)
              CALL integrate_pw(num_bands, pw_integral)

              ! Accumulate PW-only and total (PW + one-center) integrals
              Vintegral(:, i_bnd, j_bnd, a_bnd, b_bnd) = &
                  Vintegral(:, i_bnd, j_bnd, a_bnd, b_bnd) + pw_integral(:)
              total_integral(:, i_bnd, j_bnd, a_bnd, b_bnd) = &
                  total_integral(:, i_bnd, j_bnd, a_bnd, b_bnd) &
                  + pw_integral(:) + one_center_integral(:)
            END DO  ! i
          END DO  ! a
        END DO  ! j
      END DO  ! b
    END IF

    CALL kcw_deallocate_q()
  END DO  ! iq

  ! Combine the per-image partial sums over the q-points
  IF (two_index) THEN
    CALL mp_sum(Vintegral_ij,      inter_image_comm)
    CALL mp_sum(total_integral_ij, inter_image_comm)
  ELSE
    CALL mp_sum(Vintegral,      inter_image_comm)
    CALL mp_sum(total_integral, inter_image_comm)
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
  IF (two_index) THEN
    CALL deallocate_rho_2ind()
  ELSE
    IF (ALLOCATED(rhowann))   DEALLOCATE(rhowann)
  END IF
  IF (ALLOCATED(rho_bec))     DEALLOCATE(rho_bec)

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
  USE two_body_int,         ONLY : iband_start, iubec_wann_allk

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
  !!   lrpa                if .TRUE., RPA-level response (no xc)
  !!   get_coulomb         if .TRUE., compute HXC kernel matrix elements
  !!   irr_bz              exploit symmetries for screening / Koopmans Hamiltonian
  !!   use_wct             with irr_bz, check symmetry upon translation with R /= 0
  !!   io_sp               read/write Wannier densities in single precision
  !!   io_real_space       read/write Wannier densities in real space
  !!   one_body            if .TRUE., also compute one-body matrix elements
  !!   two_index           if .TRUE., compute only the reduced two-index
  !!                       integral V_ijij (Hartree) instead of the full
  !!                       four-index V_ijab
  NAMELIST / two_body / outdir, prefix, num_bands, read_unitary_matrix,      &
                            kcw_iverbosity, l_vcut, assume_isolated, spin_component, &
                            mp1, mp2, mp3, lrpa, io_sp, io_real_space, irr_bz,      &
                            use_wct, get_coulomb, one_body, two_index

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
  lrpa                = .FALSE.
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
  CALL errore('kcw_readin', 'reading WANNIER namelist', ABS(ios))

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
